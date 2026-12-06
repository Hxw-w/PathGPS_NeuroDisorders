############################################################
## GenomicSEM genome-wide trait-factor analysis (NO SNP EFFECTS)
## PathGPS 15-trait panel, October 2026
## Purpose: multivariable LDSC -> h2 QC -> common factor -> EFA
##          -> optional, investigator-specified multi-factor CFA.
## This file runs genome-wide SEM only; no PLINK pruning or SNP-level SEM GWAS.
############################################################

## 0. Setup -------------------------------------------------
suppressPackageStartupMessages({
  library(GenomicSEM)
  library(data.table)
  library(Matrix)
})

args <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
if (length(args)) {
  script_dir <- dirname(normalizePath(sub("^--file=", "", args[1])))
} else if (requireNamespace("rstudioapi", quietly = TRUE) &&
           rstudioapi::isAvailable() &&
           nzchar(rstudioapi::getSourceEditorContext()$path)) {
  script_dir <- dirname(normalizePath(rstudioapi::getSourceEditorContext()$path))
} else {
  script_dir <- getwd()
}
setwd(script_dir)

sumstats_dir <- "sumstats_traits"       # only needed when RUN_MUNGE=TRUE
munged_dir <- "munged"                 # same munged outputs as genomicSEM_pathgps_15traits.R
output_dir <- "genomicsem_results_genomewide"
hm3 <- "eur_w_ld_chr/w_hm3.snplist"
ld_folder <- "eur_w_ld_chr/"
wld_folder <- ld_folder
dir.create(munged_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

RUN_MUNGE <- FALSE        # TRUE only for allele-resolved inputs with valid SNP-specific N
RUN_LDSC <- FALSE         # FALSE loads a previous full-panel LDSC object
USE_H2_QC_FOR_SEM <- TRUE
MIN_H2_Z <- 2           # restrict SEM fitting only; NEVER silently drop traits from full LDSC
RUN_COMMONFACTOR <- TRUE
RUN_EFA <- TRUE
EFA_MAX_FACTORS <- 5L
RUN_CUSTOM_CFA <- TRUE # enable AFTER supplying/reviewing a theoretically justified CFA_MODEL
CFA_MODEL_FILE <- "genomicsem_model.txt"  # standard lavaan =~ / ~~ syntax

## 1. Current releases and file names ------------------------
## Keep order fixed for munging, prevalence vectors, LDSC, and matrices.
config <- data.table(
  trait = c("ADHD", "ADRD", "ALS", "ALZ", "AN", "ASD", "BIP", "EA", "MDD",
            "NEURO", "OCD", "OCS", "PANIC", "PTSD", "SCZ"),
  stem = c("adhd2022", "adrd2026", "als2021", "alz2022", "an2019", "asd2019",
           "bip2024", "ea2022", "mdd2025", "neuro2018", "ocd2025", "ocs2024",
           "panic2019", "ptsd2024", "scz2022"),
  phenotype = c("binary", "binary", "binary", "binary", "binary", "binary",
                "binary", "quantitative", "binary", "quantitative", "binary",
                "quantitative", "binary", "binary", "binary"),
  release_notes = c(
    "Demontis ADHD2022", "ADRD2026 GCST90704647", "ALS2021 GCST90027164",
    "Bellenguez ALZ2022 GCST90027158", "AN2019", "ASD2019",
    "BIP EUR no23andMe", "EA2022", "MDD2025 EHR EUR", "NEURO2018",
    "OCD2025 no23andMe", "OCS2024", "PANIC2019", "PTSD Freeze3 EUR", "SCZ Wave3 EUR"
  )
)
stopifnot(nrow(config) == 15L, !anyDuplicated(config$trait))
traits <- config$trait

## The example GenomicSEM preparation uses effective case-control N for binary
## traits and total N for quantitative traits. In that case sample.prev=0.5
## for binary traits. population.prev=NA keeps results on the observed scale;
## genetic correlations are unchanged by positive liability rescaling.
## Do not substitute total binary case-control N for effective N.
sample.prev <- setNames(ifelse(config$phenotype == "binary", 0.5, NA_real_), traits)
population.prev <- setNames(rep(NA_real_, length(traits)), traits)

stopifnot(file.exists(hm3), dir.exists(ld_folder), dir.exists(wld_folder))
fwrite(config, file.path(output_dir, "trait_releases.csv"))

## 2. Munge (optional) ---------------------------------------
## Use the SAME 15 munged files already produced for GenomicSEM.
## They normally have uppercase names, e.g. munged/ADHD.sumstats.gz.
## If RUN_MUNGE=TRUE, the raw files must be full-genome, allele-resolved,
## and contain effective N in an N column.
find_raw <- function(stem, tr) {
  bases <- c(stem, tolower(tr), tr)
  options <- unlist(lapply(bases, function(x)
    file.path(sumstats_dir, paste0(x, c(".txt.gz", ".tsv.gz", ".txt", ".tsv")))))
  found <- options[file.exists(options)]
  if (!length(found)) stop("Missing allele-resolved raw input for ", tr,
                           " (expected under ", sumstats_dir, ")")
  found[1]
}

if (RUN_MUNGE) {
  for (i in seq_along(traits)) {
    tr <- traits[i]
    raw <- find_raw(config$stem[i], tr)
    header <- names(fread(raw, nrows = 0, showProgress = FALSE))
    if (!all(c("SNP", "A1", "A2", "N") %in% toupper(header))) {
      stop(tr, ": source needs SNP, A1, A2, and N columns before munging: ", raw)
    }
    message("Munging ", tr, " from ", raw)
    GenomicSEM::munge(files = raw, hm3 = hm3, trait.names = tr,
                      N = NA_real_, info.filter = 0.9, maf.filter = 0.01,
                      parallel = FALSE, overwrite = TRUE)
    created <- paste0(tr, ".sumstats.gz")
    if (!file.exists(created)) stop("Expected munge output missing: ", created)
    dest <- file.path(munged_dir, created)
    if (file.exists(dest)) file.remove(dest)
    if (!file.rename(created, dest)) stop("Could not move ", created, " to ", dest)
  }
}

## Accept the canonical uppercase filenames or the older lowercase stems;
## always pass the files to ldsc in the exact order defined above.
resolve_munged <- function(tr, stem) {
  candidates <- c(file.path(munged_dir, paste0(tr, ".sumstats.gz")),
                  file.path(munged_dir, paste0(stem, ".sumstats.gz")),
                  paste0(tr, ".sumstats.gz"),
                  paste0(stem, ".sumstats.gz"))
  good <- candidates[file.exists(candidates)]
  if (!length(good)) stop(tr, ": missing munged file (tried ",
                          paste(candidates, collapse = ", "), ")")
  good[1]
}
munged_files <- vapply(seq_along(traits), function(i)
  resolve_munged(traits[i], config$stem[i]), character(1))
input_manifest <- data.table(trait = traits, stem = config$stem,
                             file = munged_files, sample_prev = unname(sample.prev),
                             population_prev = unname(population.prev))
fwrite(input_manifest, file.path(output_dir, "munged_input_manifest.csv"))

## 3. Full-panel multivariable LDSC --------------------------
## Crucial: LDSC uses unpruned genome-wide HapMap3 data and European LD scores.
## DO NOT apply the 1000kb 5 0.05 PLINK-pruned SNP list here.
# load from completed LDSC_results
ldsc_file <- file.path(script_dir, "LDSC_results", "LDSCoutput_15traits.rds")
if (RUN_LDSC) {
  LDSCoutput <- GenomicSEM::ldsc(
    traits = munged_files, sample.prev = unname(sample.prev[traits]),
    population.prev = unname(population.prev[traits]),
    ld = ld_folder, wld = wld_folder, trait.names = traits,
    n.blocks = 200, ldsc.log = file.path(output_dir, "LDSC_15traits")
  )
  saveRDS(LDSCoutput, ldsc_file)
} else {
  if (!file.exists(ldsc_file)) stop("RUN_LDSC=FALSE but no LDSC output at ", ldsc_file)
  LDSCoutput <- readRDS(ldsc_file)
}

## 4. Export full S, V, intercepts, rg and 105 pairs ----------
S <- as.matrix(LDSCoutput$S)
V <- as.matrix(LDSCoutput$V)
I <- as.matrix(LDSCoutput$I)
if (!identical(dim(S), c(15L, 15L)) || !identical(dim(I), c(15L, 15L))) {
  stop("Full-panel LDSC did not return 15x15 S and I matrices")
}
dimnames(S) <- dimnames(I) <- list(traits, traits)
write.csv(S, file.path(output_dir, "S_genetic_cov.csv"))
write.csv(V, file.path(output_dir, "V_sampling_cov.csv"))
write.csv(I, file.path(output_dir, "I_intercept.csv"))

h2 <- diag(S)
sc <- sqrt(ifelse(is.finite(h2) & h2 > 0, h2, NA_real_))
G <- S / outer(sc, sc)
diag(G) <- ifelse(is.finite(sc), 1, NA_real_)
dimnames(G) <- list(traits, traits)
write.csv(G, file.path(output_dir, "G_genetic_corr.csv"))
write.csv(abs(G), file.path(output_dir, "G_abs_genetic_corr.csv"))
I_cross <- I; diag(I_cross) <- 0
write.csv(I_cross, file.path(output_dir, "I_cross_trait_only.csv"))
write.csv(abs(I_cross), file.path(output_dir, "I_abs_cross_trait.csv"))
pair_idx <- which(upper.tri(S), arr.ind = TRUE)
pairs <- data.table(trait1 = traits[pair_idx[, 1]], trait2 = traits[pair_idx[, 2]],
                    cov_g = S[pair_idx], rg = G[pair_idx],
                    abs_rg = abs(G[pair_idx]), cross_trait_intercept = I[pair_idx])
fwrite(pairs, file.path(output_dir, "LDSC_105_pairs.csv"))

## 5. Derive heritability SE directly from LDSC V ------------
## V is the sampling covariance of the vech(S) vector. Extract the diagonal
## entries corresponding to S_ii, rather than manually editing an h2 CSV.
vech_index <- which(lower.tri(S, diag = TRUE), arr.ind = TRUE)
if (!identical(dim(V), c(nrow(vech_index), nrow(vech_index)))) {
  stop("Unexpected sampling covariance V dimensions; check GenomicSEM version")
}
h2_positions <- which(vech_index[, 1] == vech_index[, 2])
h2_var <- diag(V)[h2_positions]
h2_se <- sqrt(ifelse(is.finite(h2_var) & h2_var > 0, h2_var, NA_real_))
h2_z <- h2 / h2_se
h2_table <- data.table(trait = traits, h2 = h2, se = h2_se, z = h2_z,
                       p = 2 * pnorm(-abs(h2_z)),
                       pass_h2_qc = is.finite(h2_z) & h2_z >= MIN_H2_Z & h2 > 0)
h2_table[, fdr := p.adjust(p, method = "BH")]
fwrite(h2_table, file.path(output_dir, "h2_table.csv"))
print(h2_table)

# load the h2_table back for downstream analysis
h2_table <- fread(file.path(output_dir, "h2_table.csv"))

## 6. SEM analysis set ---------------------------------------
## Full 15-trait matrices above remain intact for PathGPS validation.
## A separate LDSC fit is necessary if low-h2 traits are excluded from the
## genome-wide SEM fit. Never fit a subset using mismatched 15-trait V.
sem_traits <- if (USE_H2_QC_FOR_SEM) traits[h2_table$pass_h2_qc] else traits
fwrite(data.table(trait = traits, included_in_sem = traits %in% sem_traits),
       file.path(output_dir, "sem_trait_inclusion.csv"))
if (length(sem_traits) < 3L) {
  warning("Fewer than three traits pass SEM h2 QC; cannot identify common-factor model")
  sem_covstruc <- NULL
} else if (length(sem_traits) == length(traits)) {
  sem_covstruc <- LDSCoutput
} else {
  message("Refitting LDSC for SEM-only subset: ", paste(sem_traits, collapse = ", "))
  ix <- match(sem_traits, traits)
  sem_covstruc <- GenomicSEM::ldsc(
    traits = munged_files[ix], sample.prev = unname(sample.prev[sem_traits]),
    population.prev = unname(population.prev[sem_traits]),
    ld = ld_folder, wld = wld_folder, trait.names = sem_traits,
    n.blocks = 200, ldsc.log = file.path(output_dir, "LDSC_SEM_subset")
  )
  saveRDS(sem_covstruc, file.path(output_dir, "LDSCoutput_SEM_subset.rds"))
}

## 7. One-factor genome-wide model (original analysis) -------
if (!is.null(sem_covstruc) && RUN_COMMONFACTOR) {
  one_factor <- tryCatch(
    GenomicSEM::commonfactor(covstruc = sem_covstruc, estimation = "DWLS"),
    error = function(e) { warning("commonfactor failed: ", conditionMessage(e)); NULL }
  )
  if (!is.null(one_factor)) {
    saveRDS(one_factor, file.path(output_dir, "GenomicSEM_commonfactor.rds"))
    if (!is.null(one_factor$results))
      write.csv(one_factor$results, file.path(output_dir, "GenomicSEM_commonfactor_results.csv"), row.names = FALSE)
    if (!is.null(one_factor$modelfit))
      write.csv(as.data.frame(one_factor$modelfit),
                file.path(output_dir, "GenomicSEM_commonfactor_fit.csv"), row.names = FALSE)
  }
}

## 8. Exploratory factor analysis on genetic correlations -----
## EFA is descriptive: factanal does NOT incorporate the GenomicSEM V matrix.
## Use EFA to guide hypotheses; confirm models with GenomicSEM::usermodel.
if (!is.null(sem_covstruc) && RUN_EFA) {
  Ss <- as.matrix(sem_covstruc$S)
  dimnames(Ss) <- list(sem_traits, sem_traits)
  diag_s <- diag(Ss)
  if (all(is.finite(diag_s) & diag_s > 0)) {
    rg_sem <- cov2cor(Ss)
    rg_nearpd <- as.matrix(Matrix::nearPD(rg_sem, corr = TRUE)$mat)
    dimnames(rg_nearpd) <- list(sem_traits, sem_traits)
    max_adjust <- max(abs(rg_nearpd - rg_sem))
    write.csv(rg_sem, file.path(output_dir, "SEM_rg_before_nearPD.csv"))
    write.csv(rg_nearpd, file.path(output_dir, "SEM_rg_for_exploratory_EFA.csv"))
    fwrite(data.table(max_abs_nearPD_adjustment = max_adjust),
           file.path(output_dir, "EFA_smoothing_diagnostics.csv"))
    if (max_adjust > 0.025)
      warning(sprintf("Genetic correlation matrix required substantial smoothing (max change %.3f)",
                      max_adjust))
    nf_candidates <- seq_len(min(EFA_MAX_FACTORS, ncol(rg_nearpd) - 1L))
    nf_valid <- nf_candidates[(ncol(rg_nearpd) - nf_candidates)^2 >=
                                ncol(rg_nearpd) + nf_candidates]
    if (length(nf_valid)) {
      nf <- max(nf_valid)
      efa <- tryCatch(stats::factanal(covmat = rg_nearpd, factors = nf,
                                      rotation = "promax"),
                      error = function(e) {warning("EFA failed: ", conditionMessage(e)); NULL})
      if (!is.null(efa)) {
        saveRDS(efa, file.path(output_dir, "GenomicSEM_exploratory_EFA.rds"))
        efa_load <- as.matrix(efa$loadings)
        write.csv(efa_load, file.path(output_dir, "GenomicSEM_EFA_loadings.csv"))
        write.csv(data.frame(trait = rownames(efa_load), uniqueness = efa$uniquenesses),
                  file.path(output_dir, "GenomicSEM_EFA_uniquenesses.csv"), row.names = FALSE)
        print(efa$loadings)
      }
    } else warning("Too few traits for requested EFA dimensions")
  } else warning("Skipping EFA: invalid heritability in SEM covariance matrix")
}

## 9. Optional genome-wide confirmatory factor model --------
model_five <- '
  F1 =~ MDD + PTSD + ADHD + NEURO + BIP + SCZ
  F2 =~ nd5*ADRD + nd5*ALZ
  F3 =~ OCS + OCD + NEURO + PANIC
  F4 =~ AN + OCD + ASD + BIP
  F5 =~ EA + ADHD + ASD + BIP

  F1 ~~ F2 + F3 + F4 + F5
  F2 ~~ F3 + F4 + F5
  F3 ~~ F4 + F5
  F4 ~~ F5

  ALS ~~ ALS
  ALS ~~ F1 + F2 + F3 + F4 + F5
'

Fit_5f <- GenomicSEM::usermodel(
  covstruc = LDSCoutput,
  estimation = "DWLS",
  model = model_five,
  CFIcalc = TRUE,
  std.lv = TRUE,
  imp_cov = TRUE
)

print(Fit_5f$modelfit)
print(Fit_5f$results)

