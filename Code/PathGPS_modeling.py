#%%
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import os

#%%
# Step 1: Load and preprocess the data from parquet files
data = pd.read_parquet('final_data.parquet')

#%%
# Step 1.2: Normalize and clean the data
# Normalize SE values so that each SE column has mean 1
se_cols = [col for col in data.columns if col.startswith('SE_')]
data_normalized = data.copy()
for col in se_cols:
    mean_se = data_normalized[col].mean()
    if mean_se > 0:
        data_normalized[col] /= mean_se
        # Adjust BETA values accordingly
        beta_col = col.replace('SE_', 'BETA_')
        if beta_col in data_normalized.columns:
            data_normalized[beta_col] /= mean_se

# %%
# Step 2: Identify signal and noise SNPs

# Find all traits for which we have p-values
p_cols = [col for col in data_normalized.columns if col.startswith('P_')]

# Step 2a: Find signal SNPs (any p < 5e-3 across traits), (set as an adjustable threshold in the package)
is_signal = (data_normalized[p_cols] < 5e-3).any(axis=1)
signal_snps_df = data_normalized[is_signal].copy()

# Step 2b: Find noise SNPs (all non-missing p > 5e-2 across traits), (set as an adjustable threshold in the package)
is_noise = ((data_normalized[p_cols] > 5e-2) | data_normalized[p_cols].isna()).all(axis=1)
noise_snps_df = data_normalized[is_noise].copy()

# %%
# Compute trait-trait adjusted covariance matrix for genetic effects
# use BETA columns for each trait
beta_cols = [col for col in data_normalized.columns if col.startswith('BETA_')]

# low-rank matrix completion 
from fancyimpute import IterativeSVD

# Parameters
# Prepare signal and noise matrices (SNPs x traits)
signal_betas = signal_snps_df[beta_cols].to_numpy()
noise_betas = noise_snps_df[beta_cols].to_numpy()

# print shapes for debugging
print(f'Signal SNPs shape: {signal_betas.shape}')

n_snps, n_traits = signal_betas.shape
r = min(n_snps, n_traits) - 1   # < Number of traits, this step assumes data is at most r rank, so using the number of traits is a reasonable choice

imputer = IterativeSVD(rank=r) # the randomness is now controlled internally by the imputer

signal_betas_filled = imputer.fit_transform(signal_betas)  # returns a (num_SNPs, num_traits) matrix with no NaNs
noise_betas_filled = imputer.fit_transform(noise_betas)  # returns a (num_SNPs, num_traits) matrix with no NaNs

#%%
# Step 3a: Compute covariance matrices (traits x traits)
S_signal = np.matmul(signal_betas_filled.T, signal_betas_filled)
S_noise = np.matmul(noise_betas_filled.T, noise_betas_filled)

# Step 3b: Scale noise matrix by p/p0 (number of signal/noise SNPs)
p = signal_betas_filled.shape[0]
p0 = noise_betas_filled.shape[0]

S_genetic = S_signal - (p / p0) * S_noise

# Convert S_genetic to DataFrame for easy handling
covar_df = pd.DataFrame(S_genetic, index=beta_cols, columns=beta_cols)

# %%
# Step 4: Eigendecomposition + Projection
# 1. Eigendecomposition: find top r eigenvectors of S_genetic
eigvals, eigvecs = np.linalg.eigh(S_genetic)  # eigvecs: (num_traits, num_traits)

# Sort eigenvalues/vectors in descending order
idx = np.argsort(eigvals)[::-1]

# Eigendecomposition
eigvals = eigvals[::-1]
eigvecs = eigvecs[:, ::-1]

# Elbow plot (scree plot)
plt.figure(figsize=(7,5))
plt.plot(range(1, len(eigvals)+1), eigvals, marker='o')
plt.title('Trait Covariance Eigenvalues (Scree Plot)')
plt.xlabel('Component')
plt.ylabel('Eigenvalue')
plt.show()

#%%
# Get top rank eigenvectors
# rank is the number of pathways we want to extract
rank = 5
eigvecs_top = eigvecs[:, idx[:rank]]  # (num_traits, r)

#%%
# Subsample without replacement bootstrap
import numpy as np
from factor_analyzer.rotator import Rotator

# Parameters
num_bootstrap = 500
subsample_frac = 0.8
threshold_trait = 0.1
threshold_snp = 1.5

# Sizes
num_traits = signal_betas_filled.shape[1]
num_snps = signal_betas_filled.shape[0]
subsample_size = int(num_snps * subsample_frac)
noise_subsample_size = int(noise_betas_filled.shape[0] * subsample_frac)

# Init co-appearance matrices
coappear_traits = np.zeros((num_traits, num_traits), dtype=float)
coappear_snps = np.zeros((num_snps, num_snps), dtype=float)
coappear_snp_trait = np.zeros((num_snps, num_traits), dtype=float)

# Name lists
trait_names = [col.replace('BETA_', '') for col in beta_cols]
snp_ids = list(signal_snps_df['SNP'])

#%%
# Bootstrap loop
for b in range(num_bootstrap):
    # 1. Subsample SNPs and noise SNPs (without replacement)
    resample_idx = np.random.choice(num_snps, size=subsample_size, replace=False)
    betas_resample = signal_betas_filled[resample_idx, :]

    noise_resample_idx = np.random.choice(noise_betas_filled.shape[0], size=noise_subsample_size, replace=False)
    betas_noise_resample = noise_betas_filled[noise_resample_idx, :]

    # 2. Compute PathGPS adjusted covariance
    S_signal = np.matmul(betas_resample.T, betas_resample)
    S_noise = np.matmul(betas_noise_resample.T, betas_noise_resample)
    p = betas_resample.shape[0]
    p0 = betas_noise_resample.shape[0]
    S_genetic = S_signal - (p / p0) * S_noise

    # 3. Eigendecomposition
    eigvals, eigvecs = np.linalg.eigh(S_genetic)
    idx = np.argsort(eigvals)[::-1]
    eigvecs_top = eigvecs[:, idx[:5]]  # traits × r

    # 4. Varimax rotation
    rotator = Rotator(method='varimax')
    V_tilde = eigvecs_top
    V_hat = rotator.fit_transform(V_tilde)

    # 5. Sparsify
    V_hat_sparse = np.where(np.abs(V_hat) < threshold_trait, 0, V_hat)

    # 6. SNP projections onto rotated trait loadings
    # U_tilde = signal_betas_filled @ V_tilde
    U_tilde = np.matmul(betas_resample, V_tilde)  # (num_SNPs, r)
    # After rotation: U_hat = U_tilde @ (R^{-1})^T, V_hat = V_tilde @ R

    # Solve for R using least squares
    R, _, _, _ = np.linalg.lstsq(V_tilde, V_hat, rcond=None)  # shape (r, r)

    # Compute inverse transpose of R
    R_inv_T = np.linalg.inv(R).T  # (r, r)

    # Compute U_hat according to PathGPS
    U_hat = U_tilde @ R_inv_T  # (num_snps, r)
    # U_hat = np.matmul(betas_resample, V_hat)   # snps x r
    U_hat_sparse = np.where(np.abs(U_hat) < threshold_snp, 0, U_hat)

    # 7. Update co-appearance matrices
    for k in range(5):
        # Traits in pathway k (already full index)
        trait_inds = np.where(V_hat_sparse[:, k] != 0)[0]

        # SNPs in pathway k (map back to full index)
        snp_inds_local = np.where(U_hat_sparse[:, k] != 0)[0]
        snp_inds_global = resample_idx[snp_inds_local]

        # Trait–Trait co-appearance
        for i in trait_inds:
            for j in trait_inds:
                coappear_traits[i, j] += 1

        # SNP–SNP co-appearance
        for i in snp_inds_global:
            for j in snp_inds_global:
                coappear_snps[i, j] += 1

        # SNP–Trait co-membership
        for i in snp_inds_global:
            for j in trait_inds:
                coappear_snp_trait[i, j] += 1

    # Save example from first run
    if b == 0:
        bootstrap_sample = {
            "trait_inds_k": [np.where(V_hat_sparse[:, k] != 0)[0] for k in range(5)],
            "snp_inds_k": [resample_idx[np.where(U_hat_sparse[:, k] != 0)[0]] for k in range(5)],
        }

    if (b + 1) % 10 == 0 or b == 0:
        print(f"Bootstrap {b+1}/{num_bootstrap} completed.")



#%%
# Normalize co-appearance frequencies
coappear_traits /= num_bootstrap

# Convert to DataFrames for nice labeling
coappear_traits_df = pd.DataFrame(coappear_traits, index=trait_names, columns=trait_names)
# Normalize: convert diagonal to 1 (divide by sqrt(diagonal product))
coappear_traits_norm = coappear_traits_df / np.sqrt(np.outer(np.diag(coappear_traits_df), np.diag(coappear_traits_df)))

# Save coappear_traits_df to csv
# coappear_traits_df.to_csv('coappear_traits.csv')

#%%
import seaborn as sns
import matplotlib.pyplot as plt

#%%
sns.clustermap(
    coappear_traits_norm,
    method='single', metric='euclidean', 
    cmap="viridis", annot=True, fmt=".2f",
    linewidths=0.5, figsize=(12,10)
)
plt.suptitle("Clustered Trait Co-appearance Frequency", y=1.02)
plt.show()

#%%
# load the compared dfs from results_comparison.xlsx, sheet name: 'Table_1', 'Table_2', 'Table_3', first column is index
compared_table_1 = pd.read_excel('../results_comparison.xlsx', sheet_name='Table_1', index_col=0)
compared_table_2 = pd.read_excel('../results_comparison.xlsx', sheet_name='Table_2', index_col=0)
compared_table_3 = pd.read_excel('../results_comparison.xlsx', sheet_name='Table_3', index_col=0)


#%%
import matplotlib.pyplot as plt
import seaborn as sns

# Reorder traits
ordered_traits = ['adhd', 'ea', 'scz', 'bip', 'mdd', 'asd']
compared_table_1 = compared_table_1.loc[ordered_traits, ordered_traits]

# Create figure and axes
plt.figure(figsize=(8, 6))
ax = sns.heatmap(
    compared_table_1, 
    cmap="viridis", annot=True, fmt=".2f", 
    linewidths=0.5, square=True, cbar_kws={"shrink": 0.6}
)

# Compact title
plt.title("Compared Table 1", fontsize=12, pad=8)
# Tight layout for compactness
plt.tight_layout()
plt.show()

#%%
# Reorder traits
ordered_traits = ['adhd', 'ptsd', 'scz', 'bip', 'mdd', 'anx', 'asd', 'ocd', 'alz']
compared_table_2 = compared_table_2.loc[ordered_traits, ordered_traits]
plt.figure(figsize=(8, 6))
ax = sns.heatmap(
    compared_table_2, 
    cmap="viridis", annot=True, fmt=".2f", 
    linewidths=0.5, square=True, cbar_kws={"shrink": 0.6}
)

plt.title("Compared Table 2", fontsize=12, pad=8)
plt.tight_layout()
plt.show()

#%%
# Reorder traits
ordered_traits = ['adhd', 'ptsd', 'scz', 'bip', 'an', 'mdd', 'panic', 'asd', 'ocd']
compared_table_3 = compared_table_3.loc[ordered_traits, ordered_traits]
plt.figure(figsize=(8, 6))
ax = sns.heatmap(
    compared_table_3, 
    cmap="viridis", annot=True, fmt=".2f", 
    linewidths=0.5, square=True, cbar_kws={"shrink": 0.6}
)

plt.title("Compared Table 3", fontsize=12, pad=8)
plt.tight_layout()
plt.show()

#%%
import numpy as np
import itertools

def compute_contrast(C, groups):
    """
    Compute contrast T = mean(within) - mean(across)
    C: n x n symmetric co-appearance matrix
    groups: list of group index lists
    """
    within_vals = []
    across_vals = []

    # Within-cluster pairs
    for g in groups:
        for i, j in itertools.combinations(g, 2):
            within_vals.append(C[i, j])

    # Across-cluster pairs
    for g1, g2 in itertools.combinations(groups, 2):
        for i in g1:
            for j in g2:
                across_vals.append(C[i, j])

    mean_within = np.mean(within_vals)
    mean_across = np.mean(across_vals)
    return mean_within - mean_across

# ---------------------
# Global permutation test
# ---------------------
def permutation_test_global(C, groups, B=1000, seed=0):
    """
    C: n x n co-appearance matrix
    groups: list of lists of indices (observed groups)
    B: number of permutations
    """
    np.random.seed(seed)
    n = C.shape[0]
    group_sizes = [len(g) for g in groups]
    all_indices = np.arange(n)

    # Observed T
    T_obs = compute_contrast(C, groups)

    # Permutation null distribution
    T_perm = []
    for _ in range(B):
        permuted = np.random.permutation(n)
        perm_groups = []
        start = 0
        for size in group_sizes:
            perm_groups.append(list(permuted[start:start+size]))
            start += size
        T_perm.append(compute_contrast(C, perm_groups))

    T_perm = np.array(T_perm)
    p_val = (1 + np.sum(T_perm >= T_obs)) / (1 + B)
    return T_obs, T_perm, p_val

# ---------------------
# Individual permutation test (one group vs rest)
# ---------------------
def permutation_test_individual(C, groups, B=1000, seed=0):
    """
    C: n x n matrix
    groups: list of index lists (observed groups)
    B: number of permutations
    Returns dict with per-cluster p-values
    """
    np.random.seed(seed)
    n = C.shape[0]
    all_indices = np.arange(n)
    results = {}

    for k, group in enumerate(groups):
        group_k = group
        group_rest = list(set(all_indices) - set(group_k))
        group_sizes = [len(group_k), len(group_rest)]

        # Observed T for this split
        T_obs = compute_contrast(C, [group_k, group_rest])

        # Null distribution
        T_perm = []
        for _ in range(B):
            permuted = np.random.permutation(n)
            perm_group_k = permuted[:group_sizes[0]]
            perm_group_rest = permuted[group_sizes[0]:]
            T_perm.append(compute_contrast(C, [perm_group_k, perm_group_rest]))

        T_perm = np.array(T_perm)
        p_val = (1 + np.sum(T_perm >= T_obs)) / (1 + B)
        results[f"group_{k}"] = {"T_obs": T_obs, "p_val": p_val, "T_perm": T_perm}

    return results


#%%
# Your co-appearance matrix
C = coappear_traits_norm.values  # Or .to_numpy() if DataFrame

# 4 trait groups:
group_1 = ['adhd2022', 'ea2022', 'neuro2018', 'ptsd2024', 'scz2022', 'bip2024', 'an2017', 'ocs2024']
group_2 = ['mdd2025', 'panic2019', 'asd2019', 'ocd2024']
group_3 = ['adrd2022', 'als2021']
group_4 = ['alz2019']

trait_labels = list(coappear_traits_norm.columns)
name_to_index = {name: i for i, name in enumerate(trait_labels)}
group_indices = [[name_to_index[name] for name in g] for g in [group_1, group_2, group_3, group_4]]
group_sizes = [len(g) for g in group_indices]

# Run permutation test
T_obs, T_perm, p_val = permutation_test_global(C, group_indices, B=1000)
print(f"Global test: T_obs = {T_obs:.4f}, p-value = {p_val:.4f}")

# Individual tests
individual_results = permutation_test_individual(C, group_indices, B=5000)
for group, res in individual_results.items():
    print(f"Individual test {group}: T_obs = {res['T_obs']:.4f}, p-value = {res['p_val']:.4f}")

#%%
C = compared_table_1.values  

group_1 = ['adhd', 'ea', 'scz', 'bip']
group_2 = ['mdd', 'asd']

trait_labels = list(compared_table_1.columns)
name_to_index = {name: i for i, name in enumerate(trait_labels)}
group_indices = [[name_to_index[name] for name in g] for g in [group_1, group_2]]
group_sizes = [len(g) for g in group_indices]

# Run permutation test
T_obs, T_perm, p_val = permutation_test_global(C, group_indices, B=1000)
print(f"Global test: T_obs = {T_obs:.4f}, p-value = {p_val:.4f}")

# Individual tests
individual_results = permutation_test_individual(C, group_indices, B=5000)
for group, res in individual_results.items():
    print(f"Individual test {group}: T_obs = {res['T_obs']:.4f}, p-value = {res['p_val']:.4f}")

#%%
C = compared_table_2.values
group_1 = ['adhd', 'ptsd', 'scz', 'bip']
group_2 = ['mdd', 'anx', 'asd', 'ocd']
group_3 = ['alz']

trait_labels = list(compared_table_2.columns)
name_to_index = {name: i for i, name in enumerate(trait_labels)}
group_indices = [[name_to_index[name] for name in g] for g in [group_1, group_2, group_3]]
group_sizes = [len(g) for g in group_indices]

# Run permutation test
T_obs, T_perm, p_val = permutation_test_global(C, group_indices, B=1000)
print(f"Global test: T_obs = {T_obs:.4f}, p-value = {p_val:.4f}")

# Individual tests
individual_results = permutation_test_individual(C, group_indices, B=5000)
for group, res in individual_results.items():
    print(f"Individual test {group}: T_obs = {res['T_obs']:.4f}, p-value = {res['p_val']:.4f}")

#%%
C = compared_table_3.values
group_1 = ['adhd', 'ptsd', 'scz', 'bip', 'an']
group_2 = ['mdd', 'panic', 'asd', 'ocd']
trait_labels = list(compared_table_3.columns)
name_to_index = {name: i for i, name in enumerate(trait_labels)}
group_indices = [[name_to_index[name] for name in g] for g in [group_1, group_2]]
group_sizes = [len(g) for g in group_indices]

# Run permutation test
T_obs, T_perm, p_val = permutation_test_global(C, group_indices, B=1000)
print(f"Global test: T_obs = {T_obs:.4f}, p-value = {p_val:.4f}")

# Individual tests
individual_results = permutation_test_individual(C, group_indices, B=5000)
for group, res in individual_results.items():
    print(f"Individual test {group}: T_obs = {res['T_obs']:.4f}, p-value = {res['p_val']:.4f}")

#%%
import umap.umap_ as umap

traits = list(coappear_traits_norm.index)

#%%
# UMAP using metric='euclidean'
trait_umap_euclidean = umap.UMAP(
    n_neighbors=3,
    min_dist=0.01,
    spread=5.0,
    n_components=2,
    metric='euclidean',
    random_state=42
).fit_transform(coappear_traits_norm)
plt.figure(figsize=(16,16))
plt.scatter(trait_umap_euclidean[:,0], trait_umap_euclidean[:,1], s=80)
for i, trait in enumerate(traits):
    plt.text(trait_umap_euclidean[i,0], trait_umap_euclidean[i,1], trait, fontsize=12, ha='right')
plt.title("UMAP of Trait Clustering (Bagged PathGPS) -- Metric: euclidean")
plt.xlabel("UMAP1")
plt.ylabel("UMAP2")
plt.tight_layout()
plt.show()

#%%
# UMAP using metric='correlation'
trait_umap_correlation = umap.UMAP(
    n_neighbors=3,
    min_dist=0.01,
    spread=5.0,
    n_components=2,
    metric='correlation',
    random_state=42
).fit_transform(coappear_traits_norm)
plt.figure(figsize=(16,16))
plt.scatter(trait_umap_correlation[:,0], trait_umap_correlation[:,1], s=80)
for i, trait in enumerate(traits):
    plt.text(trait_umap_correlation[i,0], trait_umap_correlation[i,1], trait, fontsize=12, ha='right')
plt.title("UMAP of Trait Clustering (Bagged PathGPS) -- Metric: correlation")
plt.xlabel("UMAP1")
plt.ylabel("UMAP2")
plt.tight_layout()
plt.show()


#%%
coappear_snps /= num_bootstrap
coappear_snps_df = pd.DataFrame(coappear_snps, index=snp_ids, columns=snp_ids)
coappear_snps_norm = coappear_snps_df / np.sqrt(np.outer(np.diag(coappear_snps_df), np.diag(coappear_snps_df)))

# Save coappear_snps_df to csv
# coappear_snps_df.to_csv('coappear_snps.csv')
#%%
# Normalize co-appearance frequencies
coappear_snp_trait /= num_bootstrap

# Convert to DataFrames for nice labeling
coappear_snp_trait_df = pd.DataFrame(coappear_snp_trait, index=snp_ids, columns=trait_names)

# for 0.0 values, replace with small value 1e-6 to avoid division by zero
coappear_snp_trait_df = coappear_snp_trait_df.replace(0, 1e-6)

# Save coappear_snp_trait_df to csv
# coappear_snp_trait_df.to_csv('coappear_snp_trait.csv')

#%%
import pandas as pd
from sklearn.cluster import SpectralCoclustering
from IPython.display import display, HTML

ks = [4, 5, 6]
# top_preview = 10   # how many items to show in preview print for each cluster

results_summary = {}  # store some quick summary if you need later

for K in ks:
    print(f"\n\n=== Spectral Co-clustering: n_clusters = {K} ===")
    model = SpectralCoclustering(n_clusters=K, random_state=0)
    model.fit(coappear_snp_trait_df)

    # labels
    snp_cluster_labels = pd.Series(model.row_labels_, index=coappear_snp_trait_df.index, name='snp_cluster')
    trait_cluster_labels = pd.Series(model.column_labels_, index=coappear_snp_trait_df.columns, name='trait_cluster')

    # Build cluster -> list mappings
    snps_by_cluster = {k: list(snp_cluster_labels[snp_cluster_labels == k].index) for k in range(K)}
    traits_by_cluster = {k: list(trait_cluster_labels[trait_cluster_labels == k].index) for k in range(K)}

    # Compact DataFrame: one row per cluster, with list fields (comma-separated string for CSV friendliness)
    rows = []
    for k in range(K):
        snp_list = snps_by_cluster[k]
        trait_list = traits_by_cluster[k]
        rows.append({
            'cluster': k,
            'n_snps': len(snp_list),
            'n_traits': len(trait_list),
            'snps': ", ".join(snp_list) if len(snp_list) <= 500 else ", ".join(snp_list[:500]) + f", ...(+{len(snp_list)-500})",
            'traits': ", ".join(trait_list)
        })
    cluster_table = pd.DataFrame(rows).set_index('cluster')

    # Also a "long" table for snps and traits separately (useful for Excel sheet)
    snp_long = pd.DataFrame({
        'snp': coappear_snp_trait_df.index,
        'cluster': model.row_labels_
    }).sort_values(['cluster', 'snp']).reset_index(drop=True)

    trait_long = pd.DataFrame({
        'trait': coappear_snp_trait_df.columns,
        'cluster': model.column_labels_
    }).sort_values(['cluster', 'trait']).reset_index(drop=True)

    # Save outputs:
    csv_base = f"clusters_k{K}"

    # Also write Excel workbook with 2 sheets:
    with pd.ExcelWriter(f"{csv_base}.xlsx") as writer:
        cluster_table.to_excel(writer, sheet_name='cluster_summary')
        snp_long.to_excel(writer, sheet_name='snps_by_cluster', index=False)
        trait_long.to_excel(writer, sheet_name='traits_by_cluster', index=False)

    # Print a human-friendly preview in the notebook:
    print(f"Saved files: {csv_base}_summary.csv, {csv_base}_snps_by_cluster.csv, {csv_base}_traits_by_cluster.csv, {csv_base}.xlsx")
    print(f"\nCluster summary (K={K}):")
    display(cluster_table[['n_snps','n_traits']])   # small summary

    # Print the top_preview SNPs and all traits per cluster for human inspection
    for k in range(K):
        snps_preview = snps_by_cluster[k]
        traits_preview = traits_by_cluster[k]   # typically small enough to show
        print(f"\nCluster {k}: n_snps = {len(snps_by_cluster[k])}, n_traits = {len(traits_by_cluster[k])}")
        print("  Traits:", ", ".join(traits_preview))
        print("  SNPs: {}".format(snps_preview if snps_preview else "<none>"))

    # Save small objects to results_summary for later programmatic use
    results_summary[K] = {
        'model': model,
        'cluster_table': cluster_table,
        'snp_long': snp_long,
        'trait_long': trait_long,
        'snps_by_cluster': snps_by_cluster,
        'traits_by_cluster': traits_by_cluster
    }

print("\nDone.")

#%%
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns
from sklearn.cluster import SpectralCoclustering
from sklearn.metrics import adjusted_rand_score
from scipy.cluster.hierarchy import linkage, leaves_list

# ========= Parameters =========
Ks = [4, 5, 6]
n_runs = 20
noise_scale = 0.0
out_prefix = "stability"
coappear = coappear_snp_trait_df.values.copy()
snp_ids = list(coappear_snp_trait_df.index)
trait_names = list(coappear_snp_trait_df.columns)
n_snps = len(snp_ids)
n_traits = len(trait_names)

# ========= Functions =========
def run_coclustering(X, K, seed):
    model = SpectralCoclustering(n_clusters=K, random_state=seed)
    model.fit(X)
    return model.row_labels_, model.column_labels_

def mean_pairwise_ari(label_runs):
    return np.mean([
        adjusted_rand_score(label_runs[i], label_runs[j])
        for i in range(len(label_runs)) for j in range(i+1, len(label_runs))
    ])

def compute_consensus_matrix(label_runs, n_items):
    C = np.zeros((n_items, n_items))
    for labels in label_runs:
        for label in np.unique(labels):
            idx = np.where(labels == label)[0]
            if len(idx) > 1:
                C[np.ix_(idx, idx)] += 1
    return C / len(label_runs)

def plot_consensus(C, labels, filename, title):
    Z = linkage(1 - C, method='average')
    order = leaves_list(Z)
    C_ord = C[np.ix_(order, order)]
    plt.figure(figsize=(6, 5))
    sns.heatmap(C_ord, cmap='vlag', vmin=0, vmax=1, xticklabels=False, yticklabels=False)
    plt.title(title)
    plt.tight_layout()
    plt.savefig(filename, dpi=150)
    plt.close()

def compute_group_consistency(label_runs, ref_idx=0):
    arr = np.vstack(label_runs)
    n_runs, n_items = arr.shape
    ref = arr[ref_idx]
    ref_groups = [np.where(ref == ref[i])[0] for i in range(n_items)]
    fractions = np.zeros((n_runs, n_items))
    for t in range(n_runs):
        labels_t = arr[t]
        for i in range(n_items):
            group = ref_groups[i]
            mates = group[group != i]
            if len(mates) == 0:
                fractions[t, i] = 1.0 if np.sum(labels_t == labels_t[i]) == 1 else 0.0
            else:
                still_with = np.sum(labels_t[mates] == labels_t[i])
                fractions[t, i] = still_with / len(mates)
    return pd.Series(fractions.mean(axis=0), index=range(n_items))

# ========= Main Loop =========
for K in Ks:
    print(f"\n=== K={K} ===")
    row_runs, col_runs = [], []

    for r in range(n_runs):
        X = coappear.copy()
        if noise_scale > 0:
            X += np.random.RandomState(r).normal(0, noise_scale * X.std(), size=X.shape)
        r_labels, c_labels = run_coclustering(X, K, seed=r)
        row_runs.append(r_labels)
        col_runs.append(c_labels)

    # -- Mean ARI --
    ari_rows = mean_pairwise_ari(row_runs)
    ari_cols = mean_pairwise_ari(col_runs)
    print(f"Mean ARI (SNPs):   {ari_rows:.3f}")
    print(f"Mean ARI (Traits): {ari_cols:.3f}")

    # -- Consensus Matrix + Plot --
    C_snps = compute_consensus_matrix(row_runs, n_snps)
    C_traits = compute_consensus_matrix(col_runs, n_traits)

    plot_consensus(C_snps, snp_ids, f"{out_prefix}_consensus_snps_K{K}.png",
                   f"Consensus Co-assignment (SNPs), K={K}")
    plot_consensus(C_traits, trait_names, f"{out_prefix}_consensus_traits_K{K}.png",
                   f"Consensus Co-assignment (Traits), K={K}")

    # -- Group Consistency --
    snp_gc = compute_group_consistency(row_runs)
    snp_gc.index = snp_ids
    snp_gc.name = "group_consistency"
    snp_gc.to_csv(f"{out_prefix}_snp_group_consistency_K{K}.csv")

    trait_gc = compute_group_consistency(col_runs)
    trait_gc.index = trait_names
    trait_gc.name = "group_consistency"
    trait_gc.to_csv(f"{out_prefix}_trait_group_consistency_K{K}.csv")

print("\n All stability checks done. CSVs and PNGs saved.")

#%%
# From gene_match folder, load cluster0_k5_origin.txt, cluster1_k5_origin.txt, cluster2_k5_origin.txt, cluster3_k5_origin.txt to gene_0, gene_1, gene_2, gene_3
# the first line is the header and separated by tab. Only keep the column '#Uploaded_variation' and 'Symbol'
gene_0_origin = pd.read_csv('cluster0_k5_origin.txt', sep='\t', usecols=['#Uploaded_variation', 'SYMBOL'])
gene_1_origin = pd.read_csv('cluster1_k5_origin.txt', sep='\t', usecols=['#Uploaded_variation', 'SYMBOL'])
gene_2_origin = pd.read_csv('cluster2_k5_origin.txt', sep='\t', usecols=['#Uploaded_variation', 'SYMBOL'])
gene_3_origin = pd.read_csv('cluster3_k5_origin.txt', sep='\t', usecols=['#Uploaded_variation', 'SYMBOL'])

#%%
gene_0_hair = pd.read_csv('cluster1_k6_hair.txt', sep='\t', usecols=['#Uploaded_variation', 'SYMBOL'])
gene_1_hair = pd.read_csv('cluster2_k6_hair.txt', sep='\t', usecols=['#Uploaded_variation', 'SYMBOL'])
gene_2_hair = pd.read_csv('cluster3_k6_hair.txt', sep='\t', usecols=['#Uploaded_variation', 'SYMBOL'])
gene_3_hair = pd.read_csv('cluster5_k6_hair.txt', sep='\t', usecols=['#Uploaded_variation', 'SYMBOL'])

#%%
# for gene_0_* to gene_3_* only keep the unique rows
gene_0_origin = gene_0_origin.drop_duplicates()
gene_1_origin = gene_1_origin.drop_duplicates()
gene_2_origin = gene_2_origin.drop_duplicates()
gene_3_origin = gene_3_origin.drop_duplicates()

gene_0_hair = gene_0_hair.drop_duplicates()
gene_1_hair = gene_1_hair.drop_duplicates()
gene_2_hair = gene_2_hair.drop_duplicates()
gene_3_hair = gene_3_hair.drop_duplicates()

#%%
# print all unique 'SYMBOL' in gene_0_* to gene_3_*, in the format a, b, c, d
print("Cluster 0 genes in origin:", ', '.join(gene_0_origin['SYMBOL'].unique()))
print("Cluster 1 genes in origin:", ', '.join(gene_1_origin['SYMBOL'].unique()))
print("Cluster 2 genes in origin:", ', '.join(gene_2_origin['SYMBOL'].unique()))
print("Cluster 3 genes in origin:", ', '.join(gene_3_origin['SYMBOL'].unique()))
print("Cluster 0 genes in hair:", ', '.join(gene_0_hair['SYMBOL'].unique()))
print("Cluster 1 genes in hair:", ', '.join(gene_1_hair['SYMBOL'].unique()))
print("Cluster 2 genes in hair:", ', '.join(gene_2_hair['SYMBOL'].unique()))
print("Cluster 3 genes in hair:", ', '.join(gene_3_hair['SYMBOL'].unique()))

