
# %%
import numpy as np
import pandas as pd
from numpy.linalg import eigh, svd
from scipy.optimize import linear_sum_assignment
from sklearn.decomposition import FactorAnalysis
import seaborn as sns
import matplotlib.pyplot as plt
from factor_analyzer.rotator import Rotator
from numpy.linalg import norm

#%%
# ===============================================================================
# I. Main simulation code for PathGPS paper
# Run this first part to replicate the simulation result in the main text (Fig 2)
# and change parameters for Supplementary Fig 2 and Fig 3.
# ===============================================================================

#%%
# =====================================================
# 1. Data generation
# =====================================================

# Simulate genotype data (SNP matrix X) with independent variants.
# 1. Draw random minor allele frequencies (MAF) between 0.1 and 0.5.
# → each SNP is a Binomial(2, MAF) variable (0, 1, 2).
# 2. Simulate n individuals and p SNPs.
# 3. Center and standardize each SNP to have mean 0, variance ≈ 1.
def simulate_independent_snps(n, p):
    mafs = np.random.uniform(0.1, 0.5, p)
    X = np.random.binomial(2, mafs, size=(n, p)).astype(float)
    X -= X.mean(axis=0)
    X /= X.std(axis=0, ddof=1)
    return X

# Create sparse coefficient matrices U,V,W.
# For each column (e.g., one latent factor), only a subset (sparsity × 100%) of rows have nonzero entries.
# Nonzero entries are drawn from Normal(0, scale).
def simulate_sparse_matrix(rows, cols, sparsity, scale=1.0):
    A = np.zeros((rows, cols))
    nnz = max(1, int(np.round(rows * sparsity)))
    for k in range(cols):
        idx = np.random.choice(rows, nnz, replace=False)
        A[idx, k] = np.random.normal(0, scale, nnz)
    return A

# Build a compound-symmetry covariance matrix for environmental effects.
# Every trait shares correlation ρ with all others.
def sigma_env_compound(M, rho):
    return (1 - rho) * np.eye(M) + rho * np.ones((M, M))

# Build a low-rank covariance matrix for environmental effects.
# Models environmental correlation arising from a few shared environmental factors
# Σe=UU⊤, with U being a tall M×r_env matrix.
def sigma_env_lowrank(M, r_env=3):
    U = np.random.normal(0, 1, size=(M, r_env))
    Sig = U @ U.T
    d = np.sqrt(np.diag(Sig))
    Sig = Sig / np.outer(d, d)
    return Sig

def varimax(Phi):
    rot = Rotator(method="varimax")
    return rot.fit_transform(Phi), rot.rotation_

# Selects the top 10% of SNPs with the largest effect norms as signal, 
# and bottom 10% as noise — mimicking PathGPS input β̂ and β̂⁰.
def select_signal_noise(B, frac=0.1):
    s = np.linalg.norm(B, axis=1)
    n = len(s); k = max(1, int(round(frac * n)))
    sig_idx = np.argsort(-s)[:k]
    noi_idx = np.argsort(+s)[:k]
    return B[sig_idx], B[noi_idx]

#%%
# =====================================================
# 2a. Linear SEM simulation
# =====================================================

# simulate genetic + environmental effects and compute marginal β̂.
# 1. Generate SNPs X (independent).
# 2. Create sparse coefficient matrices: U: SNP → genetic mediator
# V: mediator → trait, W: environment → trait
# 3. Simulate latent mediators M=XU+ε_M
# 4. Simulate traits: Y=MV⊤+mW⊤+εY
# 5. Add environmental correlation (by multiplying Y by Σₑ¹ᐟ²).
# 6. Compute marginal SNP–trait associations: β^​=X⊤Y/n
# 7. Standard error matrix S: se_j = sd(Y_j)/sqrt(n) for each trait j.
def simulate_sem(n=5000, p=2000, M=30, r=8, s_env=8,
                 env_type="compound", rho_env=0.3, r_env=2):
    X = simulate_independent_snps(n, p)
    U = simulate_sparse_matrix(p, r, 0.05, scale=0.5)
    V = simulate_sparse_matrix(M, r, 0.15, scale=0.5)
    W = simulate_sparse_matrix(M, s_env, 0.4, scale=1.5)

    # Environmental covariance among latent envs (s_env × s_env)
    Sigma_e = sigma_env_compound(s_env, rho_env) if env_type=="compound" else sigma_env_lowrank(s_env, r_env)
    # Add small value to diagonal to ensure PD
    Sigma_e += 1e-6 * np.eye(Sigma_e.shape[0])
    chol_e = np.linalg.cholesky(Sigma_e)

    # Correlated latent env factors
    m = np.random.normal(0, 1, size=(n, s_env)) @ chol_e.T

    epsM = np.random.normal(0, 0.1, size=(n, r))
    epsY = np.random.normal(0, 0.1, size=(n, M))

    M_lat = X @ U + epsM
    Y = M_lat @ V.T + m @ W.T + epsY

    Beta_hat = (X.T @ Y) / X.shape[0]

    # Standard error matrix S (p × M) 
    # sd of each trait
    sd_Y = Y.std(axis=0, ddof=1)          # length M
    se_vec = sd_Y / np.sqrt(n)            # length M
    S = np.tile(se_vec, (p, 1))           # p × M

    return X, Beta_hat, V, Sigma_e, S


#%%
# =====================================================
# 3. Methods
# =====================================================
# Implements PathGPS Algorithm 1: S~=Bsig⊤​Bsig​−p0​p​Bnoise⊤​Bnoise
# then eigendecompose, rotate (Varimax), and truncate small loadings.
def pathgps(B_signal, B_noise, r):
    p, M = B_signal.shape
    XtX_sig = B_signal.T @ B_signal
    XtX_noi = B_noise.T @ B_noise
    adjusted = XtX_sig - (p / B_noise.shape[0]) * XtX_noi
    vals, vecs = eigh(adjusted)
    V_tilde = vecs[:, np.argsort(-vals)[:r]]
    U_tilde = B_signal @ V_tilde
    V_rot, R = varimax(V_tilde)
    U_rot = U_tilde @ np.linalg.pinv(R).T
    return V_rot

def pathgps_no_adjust(B, r):
    p, M = B.shape
    XtX_sig = B.T @ B
    vals, vecs = eigh(XtX_sig)
    V_tilde = vecs[:, np.argsort(-vals)[:r]]
    U_tilde = B @ V_tilde
    V_rot, R = varimax(V_tilde)
    U_rot = U_tilde @ np.linalg.pinv(R).T
    return V_rot

def fit_svd(B, r):
    U, s, Vt = svd(B, full_matrices=False)
    return Vt.T[:, :r]

def fit_svd_ht(B, S, r, z=2):
    Z = B / S
    B_thr = B.copy()
    B_thr[np.abs(Z) < z] = 0

    return fit_svd(B_thr, r)

def fit_spc_sumabs(B, r, retain_frac=0.8):
    F_est = fit_svd(B, r)
    out = np.zeros_like(F_est)
    for k in range(r):
        # Percentile-based hard thresholding to promote sparsity
        v = F_est[:, k].copy()
        thresh = np.percentile(np.abs(v), (1 - retain_frac) * 100)
        v[np.abs(v) < thresh] = 0
        # Normalize to unit L2 norm
        if norm(v) > 0:
            v /= norm(v)
        out[:, k] = v
    return out

from sklearn.preprocessing import StandardScaler
from sklearn.decomposition import FactorAnalysis

def fit_mlfa(B, n_factors):
    B_std = StandardScaler().fit_transform(B)
    fa = FactorAnalysis(n_components=n_factors, max_iter=5000,
        tol=1e-2, svd_method="lapack", random_state=0)
    fa.fit(B_std)
    L = fa.components_.T
    L_rot, _ = varimax(L)
    return L_rot

import rpy2.robjects as ro
import rpy2.robjects.numpy2ri as numpy2ri
from rpy2.robjects.conversion import localconverter
from rpy2.robjects import default_converter
from rpy2.robjects.packages import importr

gfa_pkg = ro.packages.importr("GFA")  # Jean Morrison’s version


def fit_gfa(B, S, K=None):
    """
    Fit GFA (Genetic Factor Analysis) using B = p × M effect-size matrix.
    Computes S internally using sd(Y)/sqrt(n) logic replicated from the simulation.
    
    Parameters:
        B : numpy array (p × M)
        K : maximum number of factors
    
    Returns:
        F_hat: M × K matrix of factor-trait effects
    """

    p, M = B.shape

    # Convert to R matrices
    with localconverter(default_converter + numpy2ri.converter):
        B_r = ro.conversion.py2rpy(B)
        S_r = ro.conversion.py2rpy(S)

    # Parameters
    params = gfa_pkg.gfa_default_parameters()
    if K is not None:
        params.rx2["kmax"] = ro.IntVector([K])

    # Fit GFA
    fit = gfa_pkg.gfa_fit(B_hat=B_r, S=S_r, params=params)

    # Return trait × factor loadings
    F_hat = np.array(fit.rx2("F_hat"))  # (M × K)
    return F_hat


#%%
# =====================================================
# 4. Evaluation
# =====================================================

def normalize_cols(X):
    X = X.copy()
    norms = np.linalg.norm(X, axis=0)
    norms[norms == 0] = 1.0
    return X / norms

# Compares estimated factor loadings vs. ground truth V:
# - Normalize columns.
# - Compute absolute correlations ∣Ftrue⊤Fest∣.
# - Match columns (Hungarian algorithm).
# - Count:
# Discovered: true factors matched above threshold (≥ 0.9)
# Extraneous: estimated factors with no good match (≤ 0.7)
# Mismatch: total of missed + extraneous
def evaluate_recovery(F_true, F_est, d_thr=0.9, e_thr=0.7):
    Ft = normalize_cols(F_true)
    Fe = normalize_cols(F_est)
    S = np.abs(Ft.T @ Fe)
    Kt, Ke = S.shape
    KK = max(Kt, Ke)
    S_pad = np.zeros((KK, KK))
    S_pad[:Kt, :Ke] = S
    cost = S_pad.max() - S_pad
    row_ind, col_ind = linear_sum_assignment(cost)
    matched = [S[i, j] for i, j in zip(row_ind, col_ind) if i < Kt and j < Ke]
    matched = np.array(matched)
    disc = np.sum(matched > d_thr)
    missed = Kt - disc
    extr = np.sum(np.max(S, axis=0) <= e_thr)
    return {"discovered": disc, "extraneous": extr, "mismatch": missed + extr}

#%%
# 3. Evaluate 
# the compound style
all_rows = []
for rep in range(30):  # run 30 replicates for smoother boxplots
    X, B, F_true, Sigma_e = simulate_sem(env_type="compound", rho_env=0.7)
    B_sig, B_noi = select_signal_noise(B)
    results = {
        "PathGPS": pathgps(B_sig, B_noi, r=5),
        "SVD": fit_svd(B, 5),
        "SVD_HT": fit_svd_ht(B, S, 5),
        "SPC": fit_spc_sumabs(B, 5),
        "MLFA_6": fit_mlfa(B, 6),
        "MLFA_12": fit_mlfa(B, 12)
    }

    for method, F_est in results.items():
        metrics = evaluate_recovery(F_true, F_est)
        metrics.update({"method": method, "scenario": "compound", "rep": rep})
        all_rows.append(metrics)

df_compound = pd.DataFrame(all_rows)

# %%
# Define the 4 scenarios and their parameters
scenarios = [
    {"label": "B1",     "type": "overlap",    "s_env": 3, "rho_env": 0.0, "env_type": "compound"},
    {"label": "B2",     "type": "overlap",    "s_env": 3, "rho_env": 0.3, "env_type": "compound"},
    {"label": "B3",     "type": "overlap",    "s_env": 3, "rho_env": 0.8, "env_type": "compound"},
    {"label": "LowRank","type": "overlap",    "s_env": 3, "rho_env": 0.3, "env_type": "lowrank"},
]


#%%
# --------------------------------------------------------------------------------------
# Use the parameter combination (M=30, r=13 in simulate_sem, r=8 in all methods) 
# to replicate the main text Fig 2.
# To replicate Supplementary Fig 2, use (M=30, r=10 in simulate_sem, r=6 in all methods).
# To replicate Supplementary Fig 3, use (M=50, r=15 in simulate_sem, r=10 in all methods).
# --------------------------------------------------------------------------------------
# Run multiple replicates for each scenario
all_rows = []
R = 30  # number of replicates per scenario

for scen in scenarios:
    for rep in range(R):
        np.random.seed(rep * 13 + 2025)
        X, B, F_true, Sigma_e, S = simulate_sem(
            n=1500, p=5000, M=30, r=13,
            s_env=scen["s_env"],
            env_type=scen["env_type"],
            rho_env=scen["rho_env"]
            )
        B_sig, B_noi = select_signal_noise(B)

        results = {
            "PathGPS":   pathgps(B_sig, B_noi, r=8),
            "PathGPS_NoSubtraction": pathgps_no_adjust(B, r=8),
            "GFA":       fit_gfa(B, S, K=8),
            "SVD":       fit_svd(B, 8),
            "SVD_HT":    fit_svd_ht(B, S, 8),
            "SPC":       fit_spc_sumabs(B, 8),
            "MLFA_4":    fit_mlfa(B, 4),
            "MLFA_8":   fit_mlfa(B, 8)
        }

        for method, F_est in results.items():
            metrics = evaluate_recovery(F_true, F_est)
            metrics.update({
                "method": method,
                "scenario": scen["label"],
                "rep": rep
            })
            all_rows.append(metrics)

df = pd.DataFrame(all_rows)

#%%
# Reshape data for plotting
df_m = df.melt(
    id_vars=["method", "scenario"],
    value_vars=["discovered", "extraneous", "mismatch"],
    var_name="metric",
    value_name="score"
)
metric_labels = {
    "discovered": "Discovered Factors",
    "extraneous": "Extraneous Factors",
    "mismatch":   "Mismatch Score"
}
df_m["metric_label"] = df_m["metric"].map(metric_labels)

#%%
# Save results to CSV 
df_m.to_csv("simulation_30_8_1500_5000.csv", index=False)

#%%
# Make the multi-panel figure (three rows × five scenarios)
import seaborn as sns
import matplotlib.pyplot as plt

# load from csv
df_m = pd.read_csv("simulation_30_8_1500_5000.csv")

g = sns.catplot(
    data=df_m,
    x="scenario", y="score", hue="method",
    col="metric_label", col_wrap=1,
    kind="box", sharey=False,
    height=3.2, aspect=4.2,
    legend_out=True
)

g.set_titles("")
g.set_xlabels("Scenario", fontsize = 16)
# set x-ticks font to 16
for ax in g.axes.flatten():
    ax.tick_params(axis='x', labelsize=16)

# Put each metric label on its corresponding y-axis
for metric, ax in g.axes_dict.items():
    ax.set_ylabel(metric, fontsize=14)

g.figure.subplots_adjust(top=0.93)
g.figure.suptitle("PathGPS vs Baselines Across Four Scenarios", fontsize=16)
plt.show()

#%%
# ===============================================================================
# II. Simulation code for Supplementary Notes
# Run this second part to replicate the simulation result in the Supplementary Fig 4
# ===============================================================================

#%%
# =====================================================
# 2b. Linear SEM simulation with partial sample overlap across traits
# =====================================================

# simulate genetic + environmental effects and compute marginal β̂ with 
# controlled sample overlap across traits.
# 1. Generate n individuals, with n_shared shared across all traits 
# and n_unique specific to each trait.
# 2. For shared individuals, simulate X_shared, M_shared, m_shared, 
# Y_shared as in simulate_sem() — these individuals contribute to all traits, creating correlation.
# 3. For each trait j, simulate X_unique_j, M_unique_j, m_unique_j, 
# Y_unique_j for the unique individuals of that trait.
# 4. Combine shared + unique parts to get full Y_j for each trait j, 
# then compute marginal β̂ and S as before.
def simulate_sem_partial_overlap(
    n=5000, p=2000, M=30, r=8, s_env=8,
    overlap_prop=1.0,
    env_type="compound", rho_env=0.3, r_env=2
):
    """
    Simulate GWAS summary statistics with controlled sample overlap.

    overlap_prop:
        0.00 = no pairwise sample overlap across traits
        0.25 = 25% shared individuals across all traits
        0.50 = 50% shared individuals
        0.75 = 75% shared individuals
        1.00 = complete overlap, equivalent to current simulate_sem()

    Returns:
        Bhat: p × M SNP-trait effect matrix
        V: M × r true factor-trait loading matrix
        Sigma_e: s_env × s_env environmental covariance matrix
        S: p × M standard error matrix
    """

    overlap_prop = float(overlap_prop)
    assert 0.0 <= overlap_prop <= 1.0, "overlap_prop must be between 0 and 1."

    n_shared = int(round(n * overlap_prop))
    n_unique = n - n_shared

    # Shared genetic architecture across traits
    U = simulate_sparse_matrix(p, r, 0.05, scale=0.5)
    V = simulate_sparse_matrix(M, r, 0.15, scale=0.5)
    W = simulate_sparse_matrix(M, s_env, 0.4, scale=1.5)

    # Environmental covariance among latent environmental factors
    if env_type == "compound":
        Sigma_e = sigma_env_compound(s_env, rho_env)
    else:
        Sigma_e = sigma_env_lowrank(s_env, r_env)

    # Ensure positive definiteness for Cholesky
    Sigma_e = Sigma_e + 1e-6 * np.eye(Sigma_e.shape[0])
    chol_e = np.linalg.cholesky(Sigma_e)

    Beta_list = []
    se_list = []

    # -------------------------------------------------
    # Shared individuals used by all traits
    # -------------------------------------------------
    if n_shared > 0:
        X_shared = simulate_independent_snps(n_shared, p)
        epsM_shared = np.random.normal(0, 0.1, size=(n_shared, r))
        M_shared = X_shared @ U + epsM_shared

        m_shared = np.random.normal(0, 1, size=(n_shared, s_env)) @ chol_e.T
        epsY_shared = np.random.normal(0, 0.1, size=(n_shared, M))

        Y_shared = M_shared @ V.T + m_shared @ W.T + epsY_shared
    else:
        X_shared = None
        Y_shared = None

    # -------------------------------------------------
    # Trait-specific individuals
    # -------------------------------------------------
    for j in range(M):

        parts_X = []
        parts_Y = []

        if n_shared > 0:
            parts_X.append(X_shared)
            parts_Y.append(Y_shared[:, j:j+1])

        if n_unique > 0:
            X_unique = simulate_independent_snps(n_unique, p)

            epsM_unique = np.random.normal(0, 0.1, size=(n_unique, r))
            M_unique = X_unique @ U + epsM_unique

            m_unique = np.random.normal(0, 1, size=(n_unique, s_env)) @ chol_e.T
            epsY_unique = np.random.normal(0, 0.1, size=(n_unique, 1))

            Y_unique_j = (
                M_unique @ V[j, :][:, None]
                + m_unique @ W[j, :][:, None]
                + epsY_unique
            )

            parts_X.append(X_unique)
            parts_Y.append(Y_unique_j)

        X_j = np.vstack(parts_X)
        Y_j = np.vstack(parts_Y)

        beta_j = (X_j.T @ Y_j) / n
        Beta_list.append(beta_j)

        se_j = Y_j.std(ddof=1) / np.sqrt(n)
        se_list.append(se_j)

    Bhat = np.hstack(Beta_list)      # p × M
    se_vec = np.array(se_list)       # length M
    S = np.tile(se_vec, (p, 1))      # p × M

    return Bhat, V, Sigma_e, S


#%%
# Define the 5 scenarios with varying sample overlap and environmental correlation
overlap_scenarios = [
    {"label": "Overlap_0",   "overlap_prop": 0.00, "s_env": 3, "rho_env": 0.8, "env_type": "compound"},
    {"label": "Overlap_25",  "overlap_prop": 0.25, "s_env": 3, "rho_env": 0.8, "env_type": "compound"},
    {"label": "Overlap_50",  "overlap_prop": 0.50, "s_env": 3, "rho_env": 0.8, "env_type": "compound"},
    {"label": "Overlap_75",  "overlap_prop": 0.75, "s_env": 3, "rho_env": 0.8, "env_type": "compound"},
]

#%%
# Partial sample overlap scenarios
all_rows = []
R = 30

r_true = 13
r_fit = 8

for scen in overlap_scenarios:
    for rep in range(R):
        np.random.seed(rep * 13 + 2025)

        B, F_true, Sigma_e, S = simulate_sem_partial_overlap(
            n=1500, p=5000, M=30,
            r=r_true, s_env=scen["s_env"],
            overlap_prop=scen["overlap_prop"],
            env_type=scen["env_type"],
            rho_env=scen["rho_env"]
        )

        B_sig, B_noi = select_signal_noise(B)

        results = {
            "PathGPS": pathgps(B_sig, B_noi, r=r_fit),
            "PathGPS_NoSubtraction": pathgps_no_adjust(B, r=r_fit),
            "GFA": fit_gfa(B, S, K=r_fit),
            "SVD": fit_svd(B, r_fit),
            "SVD_HT": fit_svd_ht(B, S, r_fit),
            "SPC": fit_spc_sumabs(B, r_fit),
            "MLFA_4": fit_mlfa(B, 4),
            "MLFA_8": fit_mlfa(B, r_fit)
        }

        for method, F_est in results.items():
            metrics = evaluate_recovery(F_true, F_est)
            metrics.update({
                "method": method,
                "scenario": scen["label"],
                "overlap_prop": scen["overlap_prop"],
                "rep": rep
            })
            all_rows.append(metrics)

df_overlap = pd.DataFrame(all_rows)

# %%
df_m_overlap = df_overlap.melt(
    id_vars=["method", "scenario", "overlap_prop", "rep"],
    value_vars=["discovered", "extraneous", "mismatch"],
    var_name="metric",
    value_name="score"
)

metric_labels = {
    "discovered": "Discovered Factors",
    "extraneous": "Extraneous Factors",
    "mismatch": "Mismatch Score"
}

df_m_overlap["metric_label"] = df_m_overlap["metric"].map(metric_labels)

#%%
# save to csv
df_m_overlap.to_csv("simulation_overlap_30_8_1500_5000.csv", index=False)

#%%
# Make the multi-panel figure (three rows × five scenarios)
import seaborn as sns
import matplotlib.pyplot as plt

# load from csv
df_m_overlap = pd.read_csv("simulation_overlap_30_8_1500_5000.csv")

g = sns.catplot(
    data=df_m_overlap,
    x="overlap_prop", y="score",
    hue="method",
    col="metric_label", col_wrap=1,
    kind="box", sharey=False,
    height=3.2, aspect=4.2,
    legend_out=True
)

g.set_xlabels("Sample Overlap Proportion", fontsize=16)
g.set_titles("")  # remove metric labels from panel titles
# set x-ticks font to 16
for ax in g.axes.flatten():
    ax.tick_params(axis='x', labelsize=16)


# Put each metric label on its corresponding y-axis
for metric, ax in g.axes_dict.items():
    ax.set_ylabel(metric, fontsize=14)

g.figure.subplots_adjust(top=0.93)
g.figure.suptitle(
    "PathGPS vs Baselines Across Sample Overlap Proportions",
    fontsize=16
)

plt.show()


#%%
# ===============================================================================
# III. Simulation code for Supplementary Notes
# Run this third part to replicate the simulation result in the Supplementary Fig 5
# ===============================================================================

#%%
# =====================================================
# 2c. Linear SEM simulation
# =====================================================

# simulate genetic + background + environmental effects and compute marginal β̂.
# 1. Generate SNPs X (independent).
# 2. Create sparse coefficient matrices:
#       U: SNP → genetic mediator
#       V: genetic mediator → trait
#       W: environment → trait
# 3. Add dense weak direct SNP-trait effects Θ to avoid truly null SNPs.
# 4. Simulate mediated genetic component: Y_factor = (XU)V⊤
# 5. Simulate weak polygenic background: Y_background = XΘ
# 6. Simulate environmental component: Y_env = mW⊤
# 7. Combine components: Y_non_noise = Y_factor + Y_background + Y_env, 
# scale to target total h2 = 25% + target env share.
# 8. Compute marginal SNP–trait associations: β̂ = X⊤Y/n
# 9. Standard error matrix S: se_j = sd(Y_j)/sqrt(n) for each trait j.

def scale_to_var(C_raw, target_var, eps=1e-12):
    C = C_raw - C_raw.mean(axis=0, keepdims=True)
    sd = C.std(axis=0, ddof=1)
    scale = np.where(sd > eps, np.sqrt(target_var) / sd, 0.0)
    return C * scale[None, :], scale

def ensure_nonzero_rows(A, scale=1.0):
    """
    Make sure every trait has at least one nonzero loading.
    Useful for V and W so every trait has genetic/environmental variance before scaling.
    """
    A = A.copy()
    zero_rows = np.where(np.all(A == 0, axis=1))[0]

    for i in zero_rows:
        k = np.random.randint(A.shape[1])
        A[i, k] = np.random.normal(0, scale)

    return A


def simulate_dense_background_theta(p, M, scale=1.0):
    """
    Dense weak direct SNP-trait effects.
    Final magnitude is controlled later by target_background_h2.
    """
    return np.random.normal(0, scale, size=(p, M))

def simulate_sem_h2(n=5000, p=5000, M=30, r=8, s_env=3,
    env_type="compound", rho_env=0.3, r_env=2,

    # target total SNP h2
    target_total_h2=0.25,
    background_frac=0.05,      # fraction of genetic h2 assigned to dense background
    target_env_share=0.25,

    U_sparsity=0.03, V_sparsity=0.15, W_sparsity=0.40,
    U_scale=0.5, V_scale=0.5, W_scale=1.5, theta_scale=1.0
):
    if target_total_h2 + target_env_share >= 1:
        raise ValueError("target_total_h2 + target_env_share must be < 1.")

    X = simulate_independent_snps(n, p)

    U = simulate_sparse_matrix(p, r, U_sparsity, scale=U_scale)

    V_raw = simulate_sparse_matrix(M, r, V_sparsity, scale=V_scale)
    V_raw = ensure_nonzero_rows(V_raw, scale=V_scale)

    W_raw = simulate_sparse_matrix(M, s_env, W_sparsity, scale=W_scale)
    W_raw = ensure_nonzero_rows(W_raw, scale=W_scale)

    Theta_raw = simulate_dense_background_theta(p, M, scale=theta_scale)

    if env_type == "compound":
        Sigma_e = sigma_env_compound(s_env, rho_env)
    else:
        Sigma_e = sigma_env_lowrank(s_env, r_env)

    Sigma_e += 1e-6 * np.eye(Sigma_e.shape[0])
    chol_e = np.linalg.cholesky(Sigma_e)

    m = np.random.normal(0, 1, size=(n, s_env)) @ chol_e.T

    Y_factor_raw = (X @ U) @ V_raw.T
    Y_background_raw = X @ Theta_raw
    Y_env_raw = m @ W_raw.T

    # First control the factor/background ratio within the genetic component.
    Y_factor0, factor_scale0 = scale_to_var(
        Y_factor_raw,
        1.0 - background_frac
    )

    Y_background0, background_scale0 = scale_to_var(
        Y_background_raw,
        background_frac
    )

    # Then scale the combined genetic component to target_total_h2.
    Y_gen_raw = Y_factor0 + Y_background0
    Y_gen, genetic_scale = scale_to_var(Y_gen_raw, target_total_h2)

    # Apply equivalent scaling to true loadings.
    V = V_raw * factor_scale0[:, None] * genetic_scale[:, None]
    Theta = Theta_raw * background_scale0[None, :] * genetic_scale[None, :]

    # Scale environmental component.
    Y_env, env_scale = scale_to_var(Y_env_raw, target_env_share)
    W = W_raw * env_scale[:, None]

    Y_non_noise = Y_gen + Y_env

    # Make total trait variance approximately 1.
    var_non_noise = Y_non_noise.var(axis=0, ddof=1)
    noise_var = np.maximum(1.0 - var_non_noise, 1e-8)

    epsY = np.random.normal(0, 1, size=(n, M)) * np.sqrt(noise_var)[None, :]
    Y = Y_non_noise + epsY

    # Standardize traits to variance 1.
    sd_Y = Y.std(axis=0, ddof=1)
    Y = Y / sd_Y[None, :]
    V = V / sd_Y[:, None]

    Beta_hat = (X.T @ Y) / n

    se_vec = Y.std(axis=0, ddof=1) / np.sqrt(n)
    S = np.tile(se_vec, (p, 1))

    h2_actual = (Y_gen / sd_Y[None, :]).var(axis=0, ddof=1)

    return X, Beta_hat, V, Sigma_e, S, h2_actual

#%%
# Fully sample-overlap scenarios (B1-B3, LowRank)
# Run multiple replicates for each scenario
all_rows = []
R = 30  # number of replicates per scenario

for scen in scenarios:
    for rep in range(R):
        np.random.seed(rep * 13 + 2025)
        X, B, F_true, Sigma_e, S, h2_actual = simulate_sem_h2(
            n=1500, p=5000, M=30, r=8,
            s_env=scen["s_env"],
            env_type=scen["env_type"],
            rho_env=scen["rho_env"],
            target_total_h2=0.25,
            background_frac=0.03,
            target_env_share=0.25,
            U_sparsity=0.03
        )

        B_sig, B_noi = select_signal_noise(B)

        results = {
            "PathGPS":   pathgps(B_sig, B_noi, r=8),
            "PathGPS_NoSubtraction": pathgps_no_adjust(B, r=8),
            "GFA":       fit_gfa(B, S),
            "SVD":       fit_svd(B, 8),
            "SVD_HT":    fit_svd_ht(B, S, 8),
            "SPC":       fit_spc_sumabs(B, 8),
            "MLFA_4":    fit_mlfa(B, 4),
            "MLFA_8":   fit_mlfa(B, 8)
        }

        for method, F_est in results.items():
            metrics = evaluate_recovery(F_true, F_est)
            metrics.update({
                "method": method,
                "scenario": scen["label"],
                "rep": rep
            })
            all_rows.append(metrics)

df = pd.DataFrame(all_rows)

#%%
# Reshape data for plotting
df_m_targetshare_nocap = df.melt(
    id_vars=["method", "scenario"],
    value_vars=["discovered", "extraneous", "mismatch"],
    var_name="metric",
    value_name="score"
)
metric_labels = {
    "discovered": "Discovered Factors",
    "extraneous": "Extraneous Factors",
    "mismatch":   "Mismatch Score"
}
df_m_targetshare_nocap["metric_label"] = df_m_targetshare_nocap["metric"].map(metric_labels)

#%%
# save to csv
df_m_targetshare_nocap.to_csv("simulation_targetshare_gfa_nocap.csv", index=False)


#%%
# Make the multi-panel figure (three rows × five scenarios)
import seaborn as sns
import matplotlib.pyplot as plt

# load from csv
df_m_targetshare_nocap = pd.read_csv("simulation_targetshare_gfa_nocap.csv")

g = sns.catplot(
    data=df_m_targetshare_nocap,
    x="scenario", y="score", hue="method",
    col="metric_label", col_wrap=1,
    kind="box", sharey=False,
    height=3.2, aspect=4.2,
    legend_out=True
)

g.set_titles("")
g.set_xlabels("Scenario", fontsize = 16)
# set x-ticks font to 16
for ax in g.axes.flatten():
    ax.tick_params(axis='x', labelsize=16)

# Put each metric label on its corresponding y-axis
for metric, ax in g.axes_dict.items():
    ax.set_ylabel(metric, fontsize=14)

g.figure.subplots_adjust(top=0.93)
g.figure.suptitle("PathGPS vs Baselines Across Four Scenarios", fontsize=16)
plt.show()

# %%
