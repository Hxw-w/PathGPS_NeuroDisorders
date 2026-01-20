# Load libraries and set path
library(pacman)
pacman::p_load(arrow, data.table, rstudioapi, GFA, softImpute) 

setwd(dirname(getActiveDocumentContext()$path))

# Setup
traits <- c(
  "adhd2022","adrd2022","als2021","alz2019","an2017","asd2019",
  "bip2024","ea2022","mdd2025","neuro2018","ocd2024","ocs2024",
  "panic2019","ptsd2024","scz2022"
)

dir_path <- "genomicSEM/sumstats_traits"

# Read all GWAS files
read_gwas <- function(trait) {
  dt <- fread(file.path(dir_path, paste0(trait, ".txt")))
  
  # basic QC
  dt <- dt[SE > 0 & !is.na(BETA) & !is.na(SE)]
  
  # IMPORTANT: de-duplicate by SNP
  setorder(dt, SNP, P)   # smallest p-value first
  dt <- dt[!duplicated(SNP)]
  
  dt[, trait := trait]
  dt
}

gwas_list <- lapply(traits, read_gwas)
names(gwas_list) <- traits

ref_trait <- "mdd2025"

ref <- gwas_list[[ref_trait]][
  , .(SNP, A1_ref = A1, A2_ref = A2)
]

# ensure uniqueness
ref <- ref[!duplicated(SNP)]

# Harmonize alleles across traits
harmonize <- function(dt, ref) {
  
  # Merge (requires both dt and ref to have unique SNPs)
  dt <- merge(
    dt,
    ref,
    by = "SNP",
    all = FALSE
  )
  
  # Drop strand-ambiguous SNPs
  dt <- dt[!(
    (A1 == "A" & A2 == "T") |
      (A1 == "T" & A2 == "A") |
      (A1 == "C" & A2 == "G") |
      (A1 == "G" & A2 == "C")
  )]
  
  # Keep only aligned or flipped SNPs
  dt <- dt[
    (A1 == A1_ref & A2 == A2_ref) |
      (A1 == A2_ref & A2 == A1_ref)
  ]
  
  # Flip BETA *row by row*, no logical vector reuse
  dt[, BETA := ifelse(A1 == A2_ref & A2 == A1_ref, -BETA, BETA)]
  
  # Clean up
  dt[, c("A1_ref", "A2_ref") := NULL]
  
  dt
}

gwas_harm <- lapply(gwas_list, harmonize, ref = ref)

sapply(gwas_harm, nrow)

# Each trait must have its own column names:
# BETA_adhd2022, SE_adhd2022, N_adhd2022
make_wide_trait <- function(d) {
  
  tr <- unique(d$trait)
  stopifnot(length(tr) == 1)
  
  out <- d[, .(
    SNP,
    CHR,
    BP,
    BETA = get(paste0("BETA_", tr)),
    SE   = get(paste0("SE_",   tr)),
    N    = get(paste0("N_",    tr))
  )]
  
  setnames(
    out,
    old = c("BETA", "SE", "N"),
    new = c(
      paste0("BETA_", tr),
      paste0("SE_",   tr),
      paste0("N_",    tr)
    )
  )
  
  out
}

wide_list <- lapply(gwas_harm, make_wide_trait)

# Merge traits into one wide matrix
# Union merge
dt_all <- Reduce(
  function(x, y) merge(x, y, by = c("SNP", "CHR", "BP"), all = TRUE),
  wide_list
)

# Coverage filter: Keep SNPs observed in at least 8 out of 15 traits
beta_cols <- grep("^BETA_", names(dt_all), value = TRUE)
se_cols   <- grep("^SE_",   names(dt_all), value = TRUE)

coverage <- rowSums(!is.na(as.matrix(dt_all[, ..beta_cols])) &
                      !is.na(as.matrix(dt_all[, ..se_cols])))

dt_all <- dt_all[coverage >= 8]

# Build Z matrix and N vector
traits <- sub("^BETA_", "", beta_cols)

BETA_mat <- as.matrix(dt_all[, ..beta_cols])
SE_mat   <- as.matrix(dt_all[, ..se_cols])

Z_hat <- BETA_mat / SE_mat
Z_hat[is.infinite(Z_hat)] <- NA_real_

colnames(Z_hat) <- traits

# Per-trait N (median, vignette-consistent)
N_eff <- sapply(traits, function(tr) {
  median(dt_all[[paste0("N_", tr)]], na.rm = TRUE)
})

# run GFA
R_est <- R_pt(BETA_mat, SE_mat, p_val_thresh = 0.05)

fit <- gfa_fit(
  Z_hat = Z_hat,
  N     = N_eff,
)

F_hat <- fit$F_hat

saveRDS(fit, file = "gfa_fit.rds")

write.csv(
  fit$F_hat,
  file = "gfa_trait_factor.csv",
  row.names = TRUE
)

