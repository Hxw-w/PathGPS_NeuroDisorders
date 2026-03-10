# README.md

## PathGPS_NeuroDisorders

**PathGPS_NeuroDisorders** is the original research project that developed and validated the **PathGPS** modeling framework for SNP–trait co-appearance and pathway discovery.  
This repository contains the full end-to-end workflow — from raw SNP–trait data preprocessing and PLINK integration to PathGPS modeling, clustering, and visualization.

The separate [`pathgps`](https://github.com/Hxw-w/pathgps) package was later modularized and abstracted directly from this codebase.

---

## Project Structure

```text
PathGPS_NeuroDisorders/
│
├── Code/
│   ├── data_preprocessing.py      # Data merge, imputation, filtering (pre-PLINK and post-PLINK steps)
│   ├── PathGPS_modeling.py        # Full PathGPS modeling pipeline: normalization, covariance, bootstrap, clustering, visualization, stability check
│   ├── Simulation.py              # Synthetic data generator, create controlled trait–SNP structures, run PathGPS and baselines, compute recovery metrics, and export summary tables/plots
│   └── RealData_Comparison/
│   │   ├── GFA.R                  # Baseline comparison: Group Factor Analysis (GFA) pipeline on the same input matrix
│   │   └── GenomicSEM.R           # Baseline comparison: GenomicSEM workflow (munging/LDSC/sumstats/model fit)
├── Data/
│   ├── final_data.parquet         # Main preprocessed dataset used for analysis
│   └── final_data_hair.parquet    # Extended dataset including an additional trait as the negative control (hair color blonde)
│
├── PLINK_log/
│   ├── PLINK_origin/              # Logs and outputs from original PLINK runs
│   └── PLINK_add_hair/            # Logs and outputs for extended dataset (with a hair color trait)
│
├── Results/
│   ├── clustering/
│   │   ├── stability_check_origin/   # Stability results (ARI, consensus heatmaps)
│   │   ├── clusters_k5_origin.xlsx   # Cluster assignments (K=5)
│   │   └── clusters_k6_hair.xlsx     # Cluster assignments for extended dataset (K=6)
│   └── heatmap/
│       └── coappearance_heatmap.png  # Global trait co-appearance heatmap
│
├── README.md
├── LICENSE
└── .gitignore
````

---

## Overview

This project implements the original **PathGPS** pipeline, a computational framework for identifying shared biological pathways across complex traits by modeling SNP–trait co-appearance patterns.
The workflow integrates large-scale GWAS summary statistics, linkage disequilibrium (LD) structure, and unsupervised clustering to identify interpretable, robust genetic pathways.

### **Main Stages**

1. **Data Preprocessing**

   * Merge multi-trait GWAS summary statistics (e.g., P, BETA, SE values).
   * Handle missing data and normalize frequency columns.
   * Select significant SNPs and filter by missingness thresholds.
   * Prepare SNP lists for downstream PLINK pruning.

2. **PLINK Integration**

   * PLINK is used for LD pruning and pairwise correlation analysis between SNPs.
   * Version used: **PLINK v1.9.0-b.7.11 64-bit (19 Aug 2025)**
   * Typical commands:

     ```bash
     plink --bfile reference_data --extract mysnps_imputed.txt --make-bed --out overlap_snps_imputed     
     plink --bfile reference_data --indep-pairwise 1000 5 0.2 --out pruned_snps_imputed
     ```
   * PLINK outputs (`.prune.in`, `.ld`) are stored under `PLINK_log/` and used for LD-based imputation.

3. **Imputation and Filtering**

   * Use LD pairs to impute missing SNP values using a donor–target strategy.
   * Apply per-chromosome filtering based on missing data thresholds.
   * Save imputed data to `.parquet` for efficient access.

4. **PathGPS Modeling**

   * Normalize standard errors and BETA values.
   * Identify signal and noise SNPs via p-value thresholds.
   * Perform low-rank covariance decomposition and bootstrap-based PathGPS modeling.
   * Generate SNP×Trait, Trait×Trait, and SNP×SNP co-appearance matrices.

5. **Visualization and Clustering**

   * Create trait–trait co-appearance heatmaps.
   * Project traits in 2D using UMAP (metric: correlation).
   * Perform Spectral Co-clustering to identify SNP–Trait clusters.
   * Conduct stability testing (multiple runs, ARI, consensus heatmaps, group consistency).

---

## Relation to the `pathgps` Package

This repository represents the **original research implementation** of the PathGPS methodology — the version used for experimentation and validation.
It contains monolithic, script-based workflows used during model development.
The **[`pathgps`](https://github.com/Hxw-w/pathgps)** package was later developed from this repository to provide:

* Modular, reusable Python functions for each processing stage
* Cleaner API for preprocessing, modeling, and visualization
* Public documentation and installation support (`pip install pathgps`)

Thus:

* **This repo** = full research pipeline (scripts, data, results).
* **`pathgps` repo** = reusable, modularized software version.

---

## Setup

### 1. Clone the repository

```bash
git clone https://github.com/Hxw-w/PathGPS_Psychology.git
cd PathGPS_Psychology
```

### 2. Install dependencies

Install required Python packages:

```bash
pip install -r requirements.txt
```

Recommended environment:

* Python == 3.13.5
* PLINK v1.9.0-b.7.11 64-bit (19 Aug 2025)

### 3. Run the workflow

Execute each script in sequence:

```bash
python Code/data_preprocessing.py
python Code/PathGPS_modeling.py
python Code/Simulation.py
```

Intermediate files such as `mysnps_filt.txt`, `ld_pairs.ld`, and `imputed_disorder_data.parquet` will be generated automatically in the corresponding folders.
The data_preprocessing code can't be run at once, because there are many PLINK intermediate steps. You need to save the SNPs list and operate PLINK on the command line 
and reload the result into Python to proceed.

---

## Outputs

| Directory             | Contents                                                          |
| --------------------- | ----------------------------------------------------------------- |
| `Results/clustering/` | Cluster assignment tables, stability CSVs, and Excel summaries    |
| `Results/heatmap/`    | Heatmaps of co-appearance matrices and visual comparisons         |
| `PLINK_log/`          | PLINK logs, pruned SNP lists, and LD pairs for imputation         |
| `Data/`               | Parquet-formatted datasets used for model training and validation |

Sample outputs include:

* **`coappearance_heatmap.png`** – clustered trait–trait co-appearance
* **`stability_consensus_snps_K5.png`** – consensus heatmap of SNP clustering stability
* **`clusters_k5_origin.xlsx`** – SNP×Trait cluster assignments

---

## Key Features

* Complete preprocessing → modeling → visualization pipeline
* Transparent integration with PLINK LD pruning
* Reproducible co-appearance and clustering framework
* Basis for the modularized `pathgps` package
* Supports additional traits (e.g., hair color) for multi-trait extensions

---

## License

This repository is released under the MIT License (see [LICENSE](LICENSE)).

The contents of the `Data/` folder are processed datasets specific to this project and **are not intended for public redistribution**.

---

## Citation

If you use this repository or the PathGPS framework in your research, please cite:

> Huang, Xinwen, Yunpeng Wang, Qingyuan Zhao, and Zijun Gao. 2026. “Background Covariance Adjustment Distills Shared Genetic Architecture across Neurodevelopmental and Neurodegenerative Disorders.” *medRxiv* preprint. https://doi.org/10.64898/2026.03.08.26347891.
