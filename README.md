# README.md

## PathGPS_NeuroDisorders

Research implementation accompanying **Background covariance adjustment distills shared genetic architecture across neurodevelopmental and neurodegenerative disorders** by Xinwen Huang, Yunpeng Wang, Qingyuan Zhao and Zijun Gao.

This repository applies PathGPS (PATHway discovery through Genome–Phenome Summary data) to 15 European-ancestry brain-related GWAS. It includes GWAS harmonization, linkage disequilibrium (LD) pruning, shared background covariance (SBC) adjustment, latent component extraction, co-appearance analysis, simulation benchmarks, and real-data comparisons with Genetic Factor Analysis (GFA) and GenomicSEM.

PathGPS is a complementary exploratory approach for studying shared genetic architecture, rather than a replacement for genome-wide genetic-correlation or factor-modeling methods. The foundational PathGPS method is described in [Gao et al., Biometrics (2024)](https://doi.org/10.1093/biomtc/ujae060). The reusable Python package is available separately at [Hxw-w/pathgps](https://github.com/Hxw-w/pathgps).

### Repository structure

```text
PathGPS_NeuroDisorders/
├── Code/
│   ├── data_preprocessing.py
│   ├── PathGPS_modeling.py
│   ├── Simulation.py
│   ├── GenomicSEM/
│   └── GFA/
├── data/
│   └── data_sources.csv
├── Results/
│   └── clustering/
│       ├── clusters_k5.xlsx
│       └── stability_check_origin/
│           ├── stability_consensus_snps_K5.png
│           └── stability_consensus_traits_K5.png
├── requirements.txt
├── README.md
└── LICENSE
```

The `Code/GenomicSEM/` folder contains the LDSC and GenomicSEM workflows; `Code/GFA/` contains the Genetic Factor Analysis workflow. The tree shows the current folder layout and selected archived results, together with the data-source manifest. Local inputs and generated intermediates described below must be obtained or generated as needed; they are not assumed to be included in the repository.

### Data availability

See [`data/data_sources.csv`](data/data_sources.csv) for study references, release-specific filenames, download sources, genome builds, and access conditions for the 15 GWAS and supporting reference resources.

The trait panel consists of ADHD, ADRD, ALS, ALZ, AN, ASD, BIP, EA (also labeled EDU), MDD, NEURO, OCD, OCS, PANIC, PTSD and SCZ. The MDD release uses the European-ancestry electronic health record/register phenotype. The ALZ2022 and ADRD2026 input releases use GRCh38; the remaining releases are treated as GRCh37.

Obtain the original files directly from their providers and comply with the associated data-use and redistribution conditions. In particular, do not redistribute restricted GWAS summary statistics or derived files unless permitted by the applicable terms. The repository's software license does not grant rights to third-party data.

Required reference resources:

- European 1000 Genomes PLINK reference (`data_maf0.01_rs_ref`; `.bed`, `.bim`, `.fam` files), from the MRC IEU LD reference resource listed in the manifest.
- European LDSC reference and weight scores (`eur_w_ld_chr/`) and the HapMap3 allele reference (`w_hm3.snplist`). See the [LDSC documentation](https://github.com/bulik/ldsc/wiki).
- UCSC [hg38-to-hg19 liftOver chain](https://hgdownload.soe.ucsc.edu/goldenPath/hg38/liftOver/hg38ToHg19.over.chain.gz), `hg38ToHg19.over.chain.gz`.
- Ensembl [Variant Effect Predictor](https://www.ensembl.org/info/docs/tools/vep/index.html) for the supplementary SNP-to-gene annotation analysis, if reproducing it.

### Installation

#### 1. Clone and create a Python environment

```bash
git clone https://github.com/Hxw-w/PathGPS_NeuroDisorders.git
cd PathGPS_NeuroDisorders
python3.14 -m venv .venv
source .venv/bin/activate   # macOS/Linux
# Windows PowerShell: .venv\Scripts\Activate.ps1
```

The recorded Python environment uses **Python 3.14.7**. Direct package versions are pinned in `requirements.txt`. Create the virtual environment using Python 3.14.7 (or select that interpreter in your IDE). Install R before installing the Python dependencies if running the full simulation benchmark, because `rpy2` needs access to R and its shared libraries.

```bash
python -m pip install --upgrade pip
python -m pip install -r requirements.txt
```

The requirements file records the reported current versions of the direct Python dependencies, not a full transitive dependency lockfile. For complete environment recording, save `python -m pip freeze` and R's `sessionInfo()` from the environment used for the run. R package versions and GitHub commit hashes should be recorded separately.

#### 2. Install PLINK and R dependencies

Use [PLINK 1.9](https://www.cog-genomics.org/plink/1.9/) (the preprocessing script records v1.9.0-rc3, 64-bit, 23 September 2026) and ensure `plink` is available on the command line. The simulations including GFA and the real-data benchmark scripts additionally require R.

Run once in R:

```r
install.packages(c("remotes", "devtools", "pacman", "data.table",
                   "R.utils", "rstudioapi", "Matrix", "arrow",
                   "softImpute", "readxl", "ggplot2", "BiocManager"))
BiocManager::install(c("rtracklayer", "GenomicRanges", "IRanges"))

remotes::install_github("GenomicSEM/GenomicSEM", upgrade = "never")
remotes::install_github("stephenslab/fastTopics", upgrade = "never")
remotes::install_github("willwerscheid/flashier", upgrade = "never")
remotes::install_github("jean997/GFA", upgrade = "never")

stopifnot("gfa_fit" %in% getNamespaceExports("GFA"))
```

Use the Genetic Factor Analysis package [jean997/GFA](https://github.com/jean997/GFA), not the unrelated CRAN package of the same name. See [GenomicSEM](https://github.com/GenomicSEM/GenomicSEM) and [rpy2](https://rpy2.github.io/doc.html) for platform-specific installation instructions. Source builds may require compilers and development libraries.

Some R scripts contain interactive installation/setup lines. After installing dependencies, skip those installation lines on subsequent runs. In `genomicSEM_LDSC.R`, use `ggplot2` rather than `ggplot` or `ggsave` in `pacman::p_load()` if running that line (`ggsave` is a function in ggplot2). For non-RStudio execution, skip the initial `getActiveDocumentContext()` working-directory line; the script's subsequent path setup handles command-line execution.

### Reproducing the analyses

The scripts are organized into `#%%` sections and should be run in order within a persistent Python or R session. Some steps require manual PLINK commands or supplementary inputs; they are not a single unattended pipeline.

#### 1. GWAS preprocessing and LD pruning

Run the sections of [`Code/data_preprocessing.py`](Code/data_preprocessing.py) with `Code/` as the working directory. Place the raw compressed GWAS files in trait-specific subdirectories of `data/` (for example, `data/ADHD2022/`), following the manifest. The Python script uses `DATA_ROOT = "../data"`, which matches the lowercase directory when run from `Code/`. Adjust it only if your raw data are stored elsewhere. Place the liftOver chain in the working directory or update `HG38_TO_HG19_CHAIN`.

The preprocessing workflow:

1. Reads the original GWAS releases and standardizes SNP identifiers, coordinates, signed BETA values, SE and p-values, including trait-specific conversions.
2. Harmonizes genome build and effect-allele orientation, then merges the 15 traits.
3. Retains variants with p-values available across all 15 traits, exports a SNP list and performs LD pruning. No LD-based imputation is used in the current analysis.
4. Checks conflicting SNP records and removes duplicate identifiers.
5. Saves `final_data.parquet` and `data_preprocessing_audit.xlsx`, including input-file provenance, transformation records and QC counts.

Pause the Python session after it writes `mysnps_light_missing.txt`. From `Code/`, with the PLINK reference prefix available at `data_maf0.01_rs_ref/data_maf0.01_rs_ref`, run:

```bash
plink --bfile data_maf0.01_rs_ref/data_maf0.01_rs_ref \
      --extract mysnps_light_missing.txt --make-bed --out overlap_light_snps
plink --bfile overlap_light_snps \
      --indep-pairwise 1000kb 5 0.05 \
      --out data_maf0.01_rs_ref/pruned_snps_light_missing
```

Adjust the reference prefix if stored elsewhere. The Python script expects `data_maf0.01_rs_ref/pruned_snps_light_missing.prune.in` relative to its working directory. Resume the remaining preprocessing sections after PLINK finishes. Before modeling, check that the final BETA and SE matrices are finite and SE values are positive.

#### 2. PathGPS real-data analysis

Run [`Code/PathGPS_modeling.py`](Code/PathGPS_modeling.py) from the directory containing `final_data.parquet` (normally `Code/` when following the preceding steps). Run the main sections through the clustering stability analysis first.

| Parameter | Current primary configuration |
| --- | --- |
| Signal SNPs | Union of up to 20 lowest-p SNPs per trait, with p < 0.001 |
| Noise SNPs | p > 0.2 across all traits (nonmissing p-values in the preprocessed panel) |
| Latent eigenvector rank | 6 |
| Rotation | Varimax |
| Absolute trait loading threshold | 0.1 |
| Absolute SNP loading threshold | 1.5 |
| Resamples | 500, sampling 80% of signal and noise sets separately without replacement |
| Spectral co-clustering | K = 4, 5, 6; K = 5 selected for the primary analysis |
| Clustering stability | 20 random initializations per K; pairwise ARI and consensus matrices |
| UMAP | Correlation metric, 2 neighbors, min_dist = 1, spread = 10, random_state = 42 |

The workflow subtracts a SNP-count-scaled weak-association cross-product matrix from the signal cross-product matrix, extracts rotated latent loadings and aggregates component memberships into trait–trait, SNP–SNP and SNP–trait co-appearance matrices. Spectral co-clustering is applied to the SNP–trait matrix; UMAP visualizes normalized trait–trait co-appearance profiles. Six latent components and five biclusters are distinct settings; the primary solution contains four nonempty trait groups.

For the real-data comparison without SBC subtraction, use the commented `S_genetic = S_signal` alternative in the modeling script (including the resampling loop). Retain the same signal SNP selection. Save outputs separately to avoid overwriting the adjusted analysis.

For the synthetic negative control, set `RUN_NEGATIVE_CONTROL = True` and rerun in a separate session/output location. The null trait is generated from standard-normal Z-statistics and SE values sampled from MDD. The current histogram section uses 15 fixed axes; skip it or expand it to 16 traits before running the negative-control analysis. Save the null-trait K = 4 clustering workbook as `clusters_k4_null.xlsx`, and preserve the primary `clusters_k5.xlsx`. The final overlap/annotation sections require both workbooks and externally obtained gene-symbol files under `gene_mapping/`; run those sections only after these inputs are ready.

Threshold sensitivity and odd/even chromosome checks require separate runs with the corresponding thresholds or chromosome subsets. Record the bootstrap random seed if exact repeatability is required (the current script does not enable a bootstrap seed by default).

#### 3. Simulations

[`Code/Simulation.py`](Code/Simulation.py) generates synthetic genotype/phenotype data and evaluates latent-factor recovery under structured environmental covariance and sample overlap. No raw GWAS files are needed. Run the function definitions followed by the desired experiment sections.

The primary four-scenario benchmark uses 30 replicates, 1,500 individuals, 5,000 SNPs, 30 traits, 13 true genetic factors and eight fitted components for the common fixed-rank methods. Additional sections cover partial overlap and automatic GFA rank selection; the script comments specify alternative dimensions for the supplementary fixed-rank experiments.

The comparators are unadjusted PathGPS (full marginal association matrix), SVD, SVD-HT (threshold |B/SE| < 2 to zero, then SVD of retained effects), percentile-thresholded SVD (SPC approximation; about 80% of loadings retained), MLFA (column-standardized marginal effects with varimax rotation), and GFA. Simulated GFA uses the independent residual-error specification. Recovery metrics use optimal factor matching with absolute cosine similarities, counting discovered, missed and extraneous factors.

The earlier exploratory compound-symmetry loop immediately preceding the four main scenarios is not needed for the manuscript figures. Skip that loop, or update its `simulate_sem()` unpacking to include the fifth return value `S`, before executing it. Run the main scenario loop and subsequent supplementary experiment sections instead.

#### 4. Real-data LDSC and factor-model comparisons

The R workflows are organized in two sibling folders: `Code/GenomicSEM/` and `Code/GFA/`. Run each script from its own folder. They use the original genome-wide GWAS releases, not the PathGPS-selected parquet matrix. The recommended execution order is:

1. **`genomicSEM_LDSC.R` (in `Code/GenomicSEM/`)**: prepare the allele-aligned HapMap3 summary statistics, munge them and estimate the full 15-trait LDSC genetic covariance, sampling covariance and intercept matrices. Set `DATA_ROOT`, `LD_DIR`, `HM3_FILE` and `CHAIN_FILE` as needed. `SKIP_COMPLETED = TRUE` reuses existing munged files; remunge affected traits if input releases or sample-size settings change. Approximate study-level N is permitted where source N is unavailable and documented in `sample_size_provenance.csv`.
2. **`GenomicSEM_genomewide.R` (in `Code/GenomicSEM/`)**: with `RUN_MUNGE = FALSE` and `RUN_LDSC = FALSE`, load `LDSC_results/LDSCoutput_15traits.rds`. Perform heritability QC, exploratory factor analysis of the smoothed genetic correlation matrix and the specified five-factor GenomicSEM confirmatory model. Retain the European reference directory expected by its setup. The confirmatory model results are printed by the script; save them separately if needed.
3. **GFA script (in `Code/GFA/`, previously `GFA.R` or `GFA_realdata.R`)**: use the same munged releases and LDSC intercept matrix, with a separate genome-wide LD-pruned HapMap3 panel. GFA uses trait-median sample sizes and permits partial coverage (at least eight traits per SNP).

With the current sibling-folder layout, the GFA script should use the following paths when run from `Code/GFA/`:

```r
munged_dir <- "../GenomicSEM/munged"
ldsc_intercept_file <- "../GenomicSEM/LDSC_results/I_intercept.csv"
```

These paths point to the outputs of the preceding LDSC workflow. No relocation of the munged files or intercept matrix is necessary. In the GenomicSEM folder, `DATA_ROOT` can point to `../../data`, or an absolute location containing the original GWAS files. Ensure `GenomicSEM_genomewide.R` reads the updated LDSC object using `ldsc_file <- file.path(script_dir, "LDSC_results", "LDSCoutput_15traits.rds")` when `RUN_LDSC = FALSE`.

For GFA, create a separate pruned SNP list from the genome-wide HapMap3 SNP IDs (do not use the PathGPS-selected SNP list). From `Code/GFA/`, assuming `eur_w_ld_chr/` is stored in `Code/GenomicSEM/` and the PLINK reference is in `Code/data_maf0.01_rs_ref/` (adjust these paths to your local reference locations):

```bash
awk 'NR > 1 {print $1}' ../GenomicSEM/eur_w_ld_chr/w_hm3.snplist > gfa_hm3_rsids.txt
plink --bfile ../data_maf0.01_rs_ref/data_maf0.01_rs_ref \
      --extract gfa_hm3_rsids.txt --indep-pairwise 1000kb 5 0.05 \
      --out gfa_hm3_pruned
```

Place `gfa_hm3_pruned.prune.in` in the GFA working directory. LDSC itself uses the unpruned genome-wide HapMap3 summary statistics and should not use either of the pruned lists.

### Outputs

The current `Results/clustering/` folder contains the primary K = 5 clustering workbook (`clusters_k5.xlsx`) and two consensus heatmaps in `stability_check_origin/`: `stability_consensus_snps_K5.png` and `stability_consensus_traits_K5.png`. Scripts write other outputs to their working directories or generated output folders. The following table describes generated outputs, not a list of files already committed to GitHub. Preserve PLINK logs locally for reproducibility.

| Analysis | Key outputs |
| --- | --- |
| Preprocessing | `final_data.parquet`, `data_preprocessing_audit.xlsx` |
| PathGPS | `coappear_traits.csv`, `coappear_snp_trait.csv`, `clusters_k*.xlsx`, stability CSVs and consensus heatmaps |
| Simulations | `simulation_30_8_1500_5000.csv`, `simulation_overlap_30_8_1500_5000.csv`, `simulation_targetshare_gfa_nocap.csv` |
| LDSC | `Code/GenomicSEM/LDSC_results/LDSCoutput_15traits.rds`, `S_genetic_cov.csv`, `V_sampling_cov.csv`, `I_intercept.csv`, `G_genetic_corr.csv`, sample-size provenance |
| GenomicSEM | `Code/GenomicSEM/genomicsem_results_genomewide/`, including EFA loadings and heritability QC; confirmatory model results in the R session |
| GFA | `Code/GFA/gfa_results/gfa_fit.rds`, `gfa_trait_factor.csv`, trait sample sizes and alignment QC |

### Citation

If you use this repository, please cite the accompanying study:

> Huang X, Wang Y, Zhao Q, Gao Z. Background covariance adjustment distills shared genetic architecture across neurodevelopmental and neurodegenerative disorders. medRxiv (2026). https://doi.org/10.64898/2026.03.08.26347891

The linked preprint is an earlier version of the study; the current repository reflects the revised analytical workflow.

For the original PathGPS methodology, cite:

> Gao et al. PathGPS: discover shared genetic architecture using GWAS summary data. Biometrics. 2024;80(3):ujae060. https://doi.org/10.1093/biomtc/ujae060

### License

The software is released under the [MIT License](LICENSE). All third-party GWAS data, reference panels and annotation resources remain subject to their original providers' terms of use.
