#%%
# GFA on the exact 15 GenomicSEM-munged GWAS releases used in PathGPS.
# Inputs are the output of genomicSEM_pathgps_15traits.R: munged/<TRAIT>.sumstats.gz
# The munged schema is SNP, N, Z, A1, A2 (NOT CHR/BP/BETA/SE/P).
# GFA here is the Genetic Factor Analysis package by jean997/GFA, NOT CRAN GFA.
# Reference: https://github.com/jean997/GFA

suppressPackageStartupMessages(library(data.table))
if (!requireNamespace('GFA', quietly = TRUE) || !('gfa_fit' %in% getNamespaceExports('GFA'))) {
  stop("Install Jean Morrison's Genetic Factor Analysis package: remotes::install_github('jean997/GFA'). The CRAN GFA package is different.")
}

# download gfortran-14.2-universal.pkg: https://mac.r-project.org/tools/
# Install packages in dependency order
remotes::install_github("stephenslab/fastTopics", upgrade = "never")
remotes::install_github("willwerscheid/flashier", upgrade = "never")
remotes::install_github("jean997/GFA", upgrade = "never")

# Verify
library(GFA)


args <- grep('^--file=', commandArgs(FALSE), value = TRUE)
if (length(args)) {
  script_dir <- dirname(normalizePath(sub('^--file=', '', args[1]), mustWork = TRUE))
} else if (requireNamespace('rstudioapi', quietly = TRUE) && rstudioapi::isAvailable() &&
           nzchar(rstudioapi::getSourceEditorContext()$path)) {
  script_dir <- dirname(normalizePath(rstudioapi::getSourceEditorContext()$path))
} else script_dir <- getwd()
setwd(script_dir)

#%% 1. Data and analysis options: same order/releases as GenomicSEM
traits <- c('ADHD','ADRD','ALS','ALZ','AN','ASD','BIP','EA','MDD','NEURO','OCD','OCS','PANIC','PTSD','SCZ')
stems <- c('adhd2022','adrd2026','als2021','alz2022','an2019','asd2019','bip2024',
           'ea2022','mdd2025','neuro2018','ocd2025','ocs2024','panic2019','ptsd2024','scz2022')
# ALZ=Bellenguez 2022; ADRD=GCST90704647 (no proxy).
munged_dir <- '../GenomicSEM/munged'
ldsc_intercept_file <-'../GenomicSEM/LDSC_results/I_intercept.csv'
output_dir <- 'gfa_results'
min_trait_coverage <- 8L
seed <- 20261022L
# Important: GFA factor inference assumes approximately independent SNP rows.
# Use a genome-wide, LD-pruned HM3 subset from your ancestry-matched PLINK reference;
# do NOT reuse pruned_selected_snps.prune.in (selected by PathGPS P thresholds).
# We used MRC IEU data_maf0.01_rs_ref:
# 1. Extract HapMap3 SNP IDs
# awk 'NR>1 {print $1}' eur_w_ld_chr/w_hm3.snplist > gfa_hm3_rsids.txt
# 2. Prune
# use the same pruning parameters as PathGPS
# plink --bfile data_maf0.01_rs_ref --extract gfa_hm3_rsids.txt \
# --indep-pairwise 1000kb 5 0.05 --out gfa_hm3_pruned
ld_prune_file <- 'gfa_hm3_pruned.prune.in'
REQUIRE_LD_PRUNING <- TRUE  # set FALSE only for exploratory/unpruned diagnostics
ALLOW_INDEPENDENT_R <- FALSE  # set TRUE only for an explicitly labeled sensitivity test

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
files <- file.path(munged_dir, paste0(traits, '.sumstats.gz'))
if (any(!file.exists(files))) stop('Missing GenomicSEM munged files: ',
                                   paste(files[!file.exists(files)], collapse = ', '), '\nRun genomicSEM_pathgps_15traits.R first.')
if (REQUIRE_LD_PRUNING && !file.exists(ld_prune_file)) stop(
  'Genome-wide LD-pruned SNP list missing: ', ld_prune_file,
  '\nUse a GRCh37 EUR PLINK reference to create it (see instructions), or explicitly set REQUIRE_LD_PRUNING=FALSE for exploratory testing.')
pruned_snps <- if (file.exists(ld_prune_file)) unique(scan(ld_prune_file, what = 'character', quiet = TRUE)) else NULL
if (is.null(pruned_snps)) warning('Unpruned HM3 SNPs are NOT approximately independent; GFA inference may be invalid.')

#%% 2. Read the same harmonized GenomicSEM files; no redundant manual allele harmonization
read_munged <- function(k) {
  tr <- traits[k]
  d <- fread(files[k], select = c('SNP','N','Z','A1','A2'), showProgress = FALSE)
  required <- c('SNP','N','Z','A1','A2')
  if (!all(required %in% names(d))) stop(tr, ': expected munged columns ', paste(required, collapse=', '))
  n_raw <- nrow(d)
  d[, `:=`(SNP = as.character(SNP), N = as.numeric(N), Z = as.numeric(Z),
           A1 = toupper(as.character(A1)), A2 = toupper(as.character(A2)))]
  d <- d[grepl('^rs[0-9]+$', SNP) & is.finite(N) & N > 0 & is.finite(Z) &
           A1 %chin% c('A','C','G','T') & A2 %chin% c('A','C','G','T') & A1 != A2]
  # Remove ambiguous palindromic allele pairs, conservatively.
  d <- d[!((A1 == 'A' & A2 == 'T') | (A1 == 'T' & A2 == 'A') |
             (A1 == 'C' & A2 == 'G') | (A1 == 'G' & A2 == 'C'))]
  duplicated_ids <- duplicated(d$SNP) | duplicated(d$SNP, fromLast=TRUE)
  if (any(duplicated_ids)) d <- d[!duplicated_ids]
  N_median <- median(d$N)
  N_q10 <- as.numeric(quantile(d$N, 0.10))
  N_q90 <- as.numeric(quantile(d$N, 0.90))
  if (!is.null(pruned_snps)) d <- d[SNP %chin% pruned_snps]
  if (!nrow(d)) stop(tr, ': zero variants after QC/LD-pruning. Check the HM3/reference SNP IDs.')
  cat(sprintf('%-6s %9s retained of %9s input; N_median=%g\n',
              tr, format(nrow(d), big.mark=','), format(n_raw, big.mark=','), N_median))
  list(data=d, qc=data.table(trait=tr, release=stems[k], n_munged=n_raw,
                             n_after_filter=nrow(d), N_median=N_median, N_p10=N_q10, N_p90=N_q90))
}
loaded <- lapply(seq_along(traits), read_munged)
gwas_list <- lapply(loaded, `[[`, 'data')
names(gwas_list) <- traits
provenance <- rbindlist(lapply(loaded, `[[`, 'qc'))
N_eff <- setNames(provenance$N_median, traits)
if (any(provenance$N_p90 / pmax(provenance$N_p10, 1) > 1.5))
  warning('Some GWAS have substantial SNP-specific N variation; GFA accepts one N per trait. Review sample size provenance.')
fwrite(provenance, file.path(output_dir, 'sample_size_provenance.csv'))

#%% 3. Align on rsID only. GenomicSEM munging has already aligned effect alleles
# to one HM3 reference; CHR/BP/BETA/SE/P are not present in these .sumstats.gz files.
snp_ids <- sort(unique(unlist(lapply(gwas_list, function(d) d$SNP), use.names=FALSE)))
n <- length(snp_ids)
Z_hat <- matrix(NA_real_, nrow=n, ncol=length(traits), dimnames=list(NULL, traits))
ref_a1 <- rep(NA_character_, n)
ref_a2 <- rep(NA_character_, n)
alignment_qc <- data.table(trait=traits, aligned=0L, flipped=0L, allele_mismatch=0L)
for (k in seq_along(traits)) {
  d <- gwas_list[[k]]
  index <- match(snp_ids, d$SNP)
  ii <- which(!is.na(index))
  jj <- index[ii]
  missing_ref <- is.na(ref_a1[ii])
  if (any(missing_ref)) {
    ref_a1[ii[missing_ref]] <- d$A1[jj[missing_ref]]
    ref_a2[ii[missing_ref]] <- d$A2[jj[missing_ref]]
  }
  same <- d$A1[jj] == ref_a1[ii] & d$A2[jj] == ref_a2[ii]
  reversed <- d$A1[jj] == ref_a2[ii] & d$A2[jj] == ref_a1[ii]
  Z_hat[ii[same], k] <- d$Z[jj[same]]
  Z_hat[ii[reversed], k] <- -d$Z[jj[reversed]]
  alignment_qc[k, `:=`(aligned=sum(same), flipped=sum(reversed),
                       allele_mismatch=sum(!(same | reversed)))]
}
coverage <- rowSums(is.finite(Z_hat))
keep <- coverage >= min_trait_coverage
Z_hat <- Z_hat[keep, , drop=FALSE]
selected_snps <- snp_ids[keep]
if (!nrow(Z_hat)) stop('No SNPs after coverage >= ', min_trait_coverage,
                       ' filter; check missingness and allele alignment.')
rownames(Z_hat) <- selected_snps
if (any(!is.finite(N_eff) | N_eff <= 0)) stop('Invalid median sample size in one or more munged GWAS files.')
cat(sprintf('GFA matrix: %s SNPs x %d traits (coverage >= %d)\n',
            format(nrow(Z_hat), big.mark=','), ncol(Z_hat), min_trait_coverage))
fwrite(alignment_qc, file.path(output_dir, 'allele_alignment_qc.csv'))
fwrite(data.table(SNP=selected_snps, trait_coverage=coverage[keep]),
       file.path(output_dir, 'gfa_selected_snps.csv'))
rm(gwas_list, loaded, snp_ids, ref_a1, ref_a2, coverage); gc()

#%% 4. Residual correlation from the already fitted GenomicSEM LDSC intercept matrix
# LDSC I_ij estimates covariance in GWAS z-statistic errors, NOT genetic r_g.
# Convert to unit-diagonal correlations for GFA::gfa_fit(..., R=R_est).
if (file.exists(ldsc_intercept_file)) {
  intercept_df <- read.csv(ldsc_intercept_file, row.names=1, check.names=FALSE)
  if (!all(traits %in% rownames(intercept_df)) || !all(traits %in% colnames(intercept_df)))
    stop('LDSC intercept matrix does not contain exactly the current 15 trait labels.')
  I <- as.matrix(intercept_df[traits, traits, drop=FALSE])
  storage.mode(I) <- 'double'
  if (any(!is.finite(I)) || any(diag(I) <= 0)) stop('Invalid LDSC intercept matrix.')
  if (max(abs(I - t(I))) > 1e-5) stop('LDSC intercept matrix is unexpectedly asymmetric.')
  I <- (I + t(I))/2
  R_est <- I / outer(sqrt(diag(I)), sqrt(diag(I)))
  diag(R_est) <- 1
  # Numerical sampling error may make R indefinite. Shrink uniformly to I if needed.
  eig_min <- min(eigen(R_est, symmetric=TRUE, only.values=TRUE)$values)
  shrink <- if (eig_min < 1e-5) min(1, (1e-5 - eig_min)/(1 - eig_min) + 1e-8) else 0
  if (shrink > 0) R_est <- (1 - shrink)*R_est + shrink*diag(length(traits))
  dimnames(R_est) <- list(traits, traits)
  cat(sprintf('Using normalized LDSC intercepts as residual R (regularization=%.6g).\n', shrink))
} else if (ALLOW_INDEPENDENT_R) {
  R_est <- diag(length(traits)); dimnames(R_est) <- list(traits, traits)
  warning('LDSC intercept file missing: fitting under INDEPENDENT study errors (sensitivity only).')
} else stop('Missing ', ldsc_intercept_file,
            '\nRun GenomicSEM LDSC first to estimate cross-trait residual correlations.')
write.csv(R_est, file.path(output_dir, 'R_residual_from_LDSC.csv'))

#%% 5. Fit GFA to allele-aligned Z statistics, using munged SNP sample sizes
# Note: median effective N approximates SNP-specific N; for binary traits this
# does NOT produce fully comparable liability-scale effects without N_case/pop_prev.
set.seed(seed)
fit <- GFA::gfa_fit(Z_hat=Z_hat, N=unname(N_eff[traits]), R=R_est)
saveRDS(fit, file.path(output_dir, 'gfa_fit.rds'))
write.csv(data.frame(trait=traits, N_median=unname(N_eff[traits])),
          file.path(output_dir, 'gfa_trait_sample_sizes.csv'), row.names=FALSE)
if (!is.null(fit$F_hat)) {
  F_hat <- as.matrix(fit$F_hat)
  if (nrow(F_hat) == length(traits)) rownames(F_hat) <- traits
  write.csv(F_hat, file.path(output_dir, 'gfa_trait_factor.csv'))
  print(F_hat)
} else warning('GFA returned no F_hat; inspect gfa_fit.rds for convergence diagnostics.')
if (!is.null(fit$gfa_pve)) saveRDS(fit$gfa_pve, file.path(output_dir, 'gfa_pve.rds'))
cat('GFA analysis complete. Outputs in ', normalizePath(output_dir), '\n', sep='')

