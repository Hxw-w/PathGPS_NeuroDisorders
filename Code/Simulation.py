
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
# 2. Linear SEM simulation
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

def fit_svd_ht(B, r, z=4):
    B_thr = B.copy()
    B_thr[np.abs(B_thr) < z] = 0
    return fit_svd(B_thr, r)

def fit_spc_sumabs(B, r, sumabs=1.0):
    F_est = fit_svd(B, r)
    out = np.zeros_like(F_est)
    for k in range(r):
        # Soft threshold to enforce L1 ≤ sumabs
        v = F_est[:, k]
        thresh = np.percentile(np.abs(v), (1 - sumabs) * 100)
        v[np.abs(v) < thresh] = 0
        if norm(v) > 0:
            v /= norm(v)
        out[:, k] = v
    return out

def fit_mlfa(B, n_factors):
    R = np.corrcoef(B, rowvar=False)
    fa = FactorAnalysis(n_components=n_factors)
    fa.fit(R)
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
        "SVD_HT": fit_svd_ht(B, 5),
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
            "SVD_HT":    fit_svd_ht(B, 8),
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
# Make the multi-panel figure (three rows × five scenarios)
import seaborn as sns
import matplotlib.pyplot as plt

# load from csv
df_m = pd.read_csv("simulation_30_8_1500_5000.csv")

# remove the scenario A from the plotting dataframe
df_m = df_m[df_m["scenario"] != "A"]

g = sns.catplot(
    data=df_m,
    x="scenario", y="score", hue="method",
    col="metric_label", col_wrap=1,
    kind="box", sharey=False,
    height=3.2, aspect=4.2,
    legend_out=True
)
g.set_titles("{col_name}")
g.set_axis_labels("Scenario", "Score")
g.figure.subplots_adjust(top=0.93)
g.figure.suptitle("PathGPS vs Baselines Across Four Scenarios", fontsize=15)
plt.show()

# %%
