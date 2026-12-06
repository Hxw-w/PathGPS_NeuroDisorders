#%%
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import os

#%%
# Step 1: Load and preprocess the data from parquet files
data = pd.read_parquet('final_data.parquet')

#%%
###########################################################################
# Add a null trait as a negative control (ONLY RUN THIS IN STABILITY TESTING, NOT IN FINAL ANALYSIS)
# set to True to run the negative control, False to skip
RUN_NEGATIVE_CONTROL = False

if RUN_NEGATIVE_CONTROL:
    from scipy.stats import norm

    rng = np.random.default_rng(20260623)
    reference_trait = "mdd2025"
    null_trait = "null"

    se_ref_col = f"SE_{reference_trait}"
    n_rows = len(data)

    # Sample valid SE values from the reference GWAS.
    reference_se = data.loc[
        data[se_ref_col].notna()
        & (data[se_ref_col] > 0),
        se_ref_col
    ].to_numpy()

    # Generate complete null data first.
    z_null = rng.normal(0.0, 1.0, size=n_rows)
    se_null = rng.choice(
        reference_se, size=n_rows, replace=True
    )

    beta_null = z_null * se_null
    p_null = 2 * norm.sf(np.abs(z_null))

    # Add columns.
    data[f"BETA_{null_trait}"] = beta_null
    data[f"SE_{null_trait}"] = se_null
    data[f"P_{null_trait}"] = p_null
###########################################################################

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


# rename "ea" to "edu" for BETA, SE and P columns
data_normalized = data_normalized.rename(columns={col: col.replace('ea', 'edu') for col in data_normalized.columns if col.startswith('BETA_') or col.startswith('SE_') or col.startswith('P_')})

#%%
# visualize p-value distribution for each trait in selected_df
import matplotlib.pyplot as plt
import seaborn as sns

p_cols = [col for col in data_normalized.columns if col.startswith('P_')]
# remane the columns to remove the prefix "P_" and last 4 digits for better visualization
p_cols_renamed = [col.replace("P_", "") for col in p_cols]
p_cols_renamed = [col[:-4] for col in p_cols_renamed]
# capitalize each trait name
p_cols_renamed = [col.upper() for col in p_cols_renamed]
# Create a figure with subplots
fig, axes = plt.subplots(nrows=3, ncols=5, figsize=(15, 9))
axes = axes.flatten()

# Plot the p-value distribution for each trait
for i, col in enumerate(p_cols_renamed):
    sns.histplot(data_normalized[p_cols[i]], kde=True, ax=axes[i])
    axes[i].set_title(f'{col} Distribution')
    axes[i].set_xlabel('P-value')
    axes[i].set_ylabel('Frequency')

plt.tight_layout()
plt.show()

# %%
# Step 2: Identify signal and noise SNPs

# Find all traits for which we have p-values
p_cols = [col for col in data_normalized.columns if col.startswith('P_')]

# Step 2a: Select 20 significant SNPs per trait
# selection rule:
# Only SNPs with p < signal_p_threshold qualify for a given trait.
# ≥20 significant SNPs: Select the 20 most significant.
# 10–19 significant SNPs: Select all qualifying SNPs.
# Fewer than 10 significant SNPs: Select those available and issue a warning.
# Across traits: Combine selections using a union, removing duplicate SNP rows.
# We choose the minimum threshold that guareentees at least 20 SNPs per trait
SIGNAL_P_THRESHOLD = 1e-3
MIN_SNPS_PER_TRAIT = 10
MAX_SNPS_PER_TRAIT = 20

is_signal = pd.Series(False, index=data_normalized.index)
signal_counts = {}

for col in p_cols:
    significant = data_normalized.loc[data_normalized[col] < SIGNAL_P_THRESHOLD, col]
    top_idx = significant.nsmallest(MAX_SNPS_PER_TRAIT).index
    is_signal.loc[top_idx] = True
    signal_counts[col] = len(top_idx)
    if len(top_idx) < MIN_SNPS_PER_TRAIT:
        print(f"Warning: {col} has only {len(top_idx)} significant SNPs.")

signal_snps_df = data_normalized.loc[is_signal].copy()
print(f"Total unique signal SNPs: {len(signal_snps_df)}")
print(pd.Series(signal_counts, name="Selected SNPs per trait"))

# Step 2b: Find noise SNPs (all non-missing p > 0.08 across traits), (set as an adjustable threshold in the package)
is_noise = ((data_normalized[p_cols] > 0.2) | data_normalized[p_cols].isna()).all(axis=1)
noise_snps_df = data_normalized.loc[is_noise].copy()
print(f"Total unique noise SNPs: {len(noise_snps_df)}")

# %%
# Compute trait-trait adjusted covariance matrix for genetic effects
# Use BETA columns for each trait
beta_cols = [col for col in data_normalized.columns if col.startswith("BETA_")]

# Prepare signal and noise matrices (SNPs x traits)
signal_betas = signal_snps_df[beta_cols].to_numpy(dtype=float)
noise_betas = noise_snps_df[beta_cols].to_numpy(dtype=float)

# Print shapes for debugging
print(f"Signal SNPs shape: {signal_betas.shape}")
print(f"Noise SNPs shape: {noise_betas.shape}")

#%%
# Step 3a: Compute covariance matrices (traits x traits)
S_signal = np.matmul(signal_betas.T, signal_betas)
S_noise = np.matmul(noise_betas.T, noise_betas)

# Step 3b: Scale noise matrix by p/p0 (number of signal/noise SNPs)
p = signal_betas.shape[0]
p0 = noise_betas.shape[0]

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
rank = 6

#%%
# Subsample without replacement bootstrap
import numpy as np
import re
from factor_analyzer.rotator import Rotator

# Parameters
num_bootstrap = 500
subsample_frac = 0.8
threshold_trait = 0.1
threshold_snp = 1.5

# Sizes
num_traits = signal_betas.shape[1]
num_snps = signal_betas.shape[0]
subsample_size = int(num_snps * subsample_frac)
noise_subsample_size = int(noise_betas.shape[0] * subsample_frac)

# Init co-appearance matrices
coappear_traits = np.zeros((num_traits, num_traits), dtype=float)
coappear_snps = np.zeros((num_snps, num_snps), dtype=float)
coappear_snp_trait = np.zeros((num_snps, num_traits), dtype=float)

# Name lists
trait_names = [col.replace('BETA_', '') for col in beta_cols]
# for trait_names, remove any number and convert to uppercase
trait_names = [re.sub(r'\d+', '', name).upper() for name in trait_names]
snp_ids = list(signal_snps_df['SNP'])

#%%
# Bootstrap loop
# we didn't add a seed here since the results changed 
# slightly across runs but are generally stable
# you can add a seed for reproducibility if needed
# np.random.seed(20260623)
for b in range(num_bootstrap):
    # 1. Subsample SNPs and noise SNPs (without replacement)
    resample_idx = np.random.choice(num_snps, size=subsample_size, replace=False)
    betas_resample = signal_betas[resample_idx, :]

    noise_resample_idx = np.random.choice(noise_betas.shape[0], size=noise_subsample_size, replace=False)
    betas_noise_resample = noise_betas[noise_resample_idx, :]

    # 2. Compute PathGPS adjusted covariance
    S_signal = np.matmul(betas_resample.T, betas_resample)
    S_noise = np.matmul(betas_noise_resample.T, betas_noise_resample)
    p = betas_resample.shape[0]
    p0 = betas_noise_resample.shape[0]
    S_genetic = S_signal - (p / p0) * S_noise
    # S_genetic = S_signal # for non-subtraction comparison, use this line and comment out the above line

    # 3. Eigendecomposition
    eigvals, eigvecs = np.linalg.eigh(S_genetic)
    idx = np.argsort(eigvals)[::-1]
    eigvecs_top = eigvecs[:, idx[:rank]]  # (num_traits, r)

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
    for k in range(rank):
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
            "trait_inds_k": [np.where(V_hat_sparse[:, k] != 0)[0] for k in range(rank)],
            "snp_inds_k": [resample_idx[np.where(U_hat_sparse[:, k] != 0)[0]] for k in range(rank)],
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
coappear_traits_norm.to_csv('coappear_traits.csv')

#%%
import seaborn as sns
import matplotlib.pyplot as plt

# Plot the clustered heatmap
g = sns.clustermap(
    coappear_traits_norm,
    method="single", metric="euclidean",
    cmap="viridis", annot=True, fmt=".2f",
    annot_kws={"size": 16},
    linewidths=1.2, linecolor="white",
    figsize=(14, 12)
)

# Heatmap tick labels (x/y)
g.ax_heatmap.tick_params(axis="x", labelsize=20)
g.ax_heatmap.tick_params(axis="y", labelsize=20)
plt.setp(g.ax_heatmap.get_xticklabels(), rotation=45, ha="right")
plt.setp(g.ax_heatmap.get_yticklabels(), rotation=0)   # horizontal y labels

# Colorbar tick labels
g.cax.tick_params(labelsize=14)
plt.show()

#%%
import umap.umap_ as umap
# For UMAP: ASD, OCD, ADHD, OCS use same color for dots, legend as "Neurodevelopmental Disorders"
# PANIC, AN, MDD, SCZ, PTSD, use same color for dots, legend as "Adult Psychiatric Disorders"
# ALZ, ALS, ADRD use same color for dots, legend as "Neurodegenerative Disorders"
# EDU, NEURO use same color for dots, legend as "Other Traits"

# UMAP using metric='correlation'
trait_umap_correlation = umap.UMAP(
    n_neighbors=2,
    min_dist=1,
    spread=10.0,
    n_components=2,
    metric='correlation',
    random_state=42
).fit_transform(coappear_traits_norm.values)

# ---- group definitions ----
groups = {
    "Neurodevelopmental Disorders": {"ASD", "OCD", "ADHD", "OCS"},
    "Adult Psychiatric Disorders": {"PANIC", "AN", "MDD", "SCZ", "PTSD", "BIP"},
    "Neurodegenerative Disorders": {"ALZ", "ALS", "ADRD"},
    "Other Traits": {"EDU", "NEURO"},
}

# Different colors for each group
group_colors = {
    "Neurodevelopmental Disorders": "#ecd4ac",  # orange
    "Adult Psychiatric Disorders": "#bfe6bf",   # green
    "Neurodegenerative Disorders": "#b3d3ea",   # blue
    "Other Traits": "#edcfda",               # purple
}

# Different shapes for each group
group_shapes = {
    "Neurodevelopmental Disorders": "o",  # circle
    "Adult Psychiatric Disorders": "s",   # square
    "Neurodegenerative Disorders": "D",   # diamond
    "Other Traits": "^",               # triangle
}

# Map each trait -> group label (fallback to "Other Traits" if missing)
trait_to_group = {}
for gname, members in groups.items():
    for t in members:
        trait_to_group[t] = gname

trait_groups = [trait_to_group.get(t, "Other Traits") for t in trait_names]
colors = [group_colors[g] for g in trait_groups]
shapes = [group_shapes[g] for g in trait_groups]

#%%
# ---- plot ----
plt.figure(figsize=(16,16))

for gname in group_colors.keys():  # fixed legend order
    idx = [i for i, gg in enumerate(trait_groups) if gg == gname]
    if not idx:
        continue
    plt.scatter(
        trait_umap_correlation[idx, 0],
        trait_umap_correlation[idx, 1],
        s=2480,
        c=group_colors[gname],
        marker=group_shapes[gname],
        alpha=0.8,
        label=gname
    )

# labels
for i, trait in enumerate(trait_names):
    plt.text(
        trait_umap_correlation[i, 0],
        trait_umap_correlation[i, 1],
        trait,
        fontsize=24,
        # fontweight="bold",
        ha="right"
    )

plt.xlabel("UMAP1", fontsize=28)
plt.ylabel("UMAP2", fontsize=28)

# Bigger tick labels + thicker axes
plt.tick_params(axis="both", labelsize=28, width=1.5, length=6)
for spine in plt.gca().spines.values():
    spine.set_linewidth(1.5)

# legend
leg = plt.legend(frameon=False, fontsize=24, loc="best", markerscale=0.5)
plt.tight_layout() 
plt.show()

#%%
coappear_snps /= num_bootstrap
coappear_snps_df = pd.DataFrame(coappear_snps, index=snp_ids, columns=snp_ids)
# Save coappear_snps_df to csv
coappear_snps_df.to_csv('coappear_snps.csv')

coappear_snps_norm = coappear_snps_df / np.sqrt(np.outer(np.diag(coappear_snps_df), np.diag(coappear_snps_df)))
coappear_snps_norm.to_csv('coappear_snps_norm.csv')

#%%
# Normalize co-appearance frequencies
coappear_snp_trait /= num_bootstrap
# Convert to DataFrames for nice labeling
coappear_snp_trait_df = pd.DataFrame(coappear_snp_trait, index=snp_ids, columns=trait_names)
# for 0.0 values, replace with small value 1e-6 to avoid division by zero
coappear_snp_trait_df = coappear_snp_trait_df.replace(0, 1e-6)
# Save coappear_snp_trait_df to csv
coappear_snp_trait_df.to_csv('coappear_snp_trait.csv')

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
    n_snps = coappear.shape[0]
    n_traits = coappear.shape[1]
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
# finds the overlap of SNPs in each stable cluster between 
# final data and final data with null trait

import pandas as pd
from pathlib import Path

def find_cluster_overlap(clusters_1, clusters_2, cluster_1, cluster_2, output_dir="."):
    """
    Find overlapping SNPs between two selected clusters.
    Parameters
    ----------
    clusters_1, clusters_2 : pd.DataFrame
        Cluster assignment tables containing 'snp' and 'cluster'.
    cluster_1 : int
        Cluster ID from the first table.
    cluster_2 : int
        Cluster ID from the second table.
    output_dir : str
        Directory for saving the overlapping SNPs.

    Returns
    -------
    pd.DataFrame
        DataFrame containing the overlapping SNPs.
    """

    # 1. Extract SNPs from each selected cluster
    snps_1 = set(clusters_1.loc[clusters_1["cluster"] == cluster_1, "snp"].dropna())
    snps_2 = set(clusters_2.loc[clusters_2["cluster"] == cluster_2, "snp"].dropna())

    # 2. Find overlapping SNPs
    overlap = sorted(snps_1 & snps_2)
    overlap_df = pd.DataFrame({"snp": overlap})

    # 3. Print results
    print(f"Cluster {cluster_1} vs Cluster {cluster_2}: "
          f"{len(overlap)} overlapping SNPs")
    print(overlap)

    # 4. Save overlapping SNPs
    if overlap:
        output_path = Path(output_dir)
        output_path.mkdir(parents=True, exist_ok=True)
        filename = output_path / f"overlap_cluster_{cluster_1}_{cluster_2}.txt"
        overlap_df.to_csv(filename, index=False, header=False)
        print(f"Saved to {filename}")
    return overlap_df

#%%
clusters_k5 = pd.read_excel("clusters_k5.xlsx", sheet_name="snps_by_cluster")
clusters_k4_null = pd.read_excel("clusters_k4_null.xlsx", sheet_name="snps_by_cluster")
# (cluster from k5, cluster from k4_null)
cluster_pairs = [(0, 2), (1, 0), (2, 0), (4, 1), (1, 1)]

overlap_results = {}
for k5, k4 in cluster_pairs:
    overlap_results[(k5, k4)] = find_cluster_overlap(clusters_k5, 
    clusters_k4_null, cluster_1=k5, cluster_2=k4, output_dir="gene_mapping")


#%%
# Analyze the overlap results
for (k5, k4), overlap_df in overlap_results.items():
    print(f"Overlap between Cluster {k5} (k5) and Cluster {k4} (k4):")
    print(overlap_df)

#%%
# From gene_match folder, load gene_symbols_1_0.txt, gene_symbols_1_1.txt, 
# gene_symbols_2_0.txt, gene_symbols_4_1.txt to gene_0, gene_1, gene_2, gene_3
gene_1 = pd.read_csv('gene_mapping/gene_symbols_1_0.txt', sep='\t')
gene_2 = pd.read_csv('gene_mapping/gene_symbols_1_1.txt', sep='\t')
gene_3 = pd.read_csv('gene_mapping/gene_symbols_2_0.txt', sep='\t')
gene_4 = pd.read_csv('gene_mapping/gene_symbols_4_1.txt', sep='\t')
# name the first column: SYMBOL by position
gene_1.columns = ['SYMBOL']
gene_2.columns = ['SYMBOL']
gene_3.columns = ['SYMBOL']
gene_4.columns = ['SYMBOL']

#%%
# for gene_0_* to gene_3_* only keep the unique rows
gene_1_origin = gene_1.drop_duplicates()
gene_2_origin = gene_2.drop_duplicates()
gene_3_origin = gene_3.drop_duplicates()
gene_4_origin = gene_4.drop_duplicates()

#%%
# print all unique 'SYMBOL' in gene_1 to gene_4, in the format a, b, c, d
print("Overlap genes in cluster (PTSD, AN, MDD, NEURO):", ', '.join(gene_1['SYMBOL'].unique()))
print("Overlap genes in cluster (ADHD, EDU):", ', '.join(gene_2['SYMBOL'].unique()))
print("Overlap genes in cluster (BIP, OCS, SCZ):", ', '.join(gene_3['SYMBOL'].unique()))
print("Overlap genes in cluster (PANIC, ALS):", ', '.join(gene_4['SYMBOL'].unique()))

# %%
