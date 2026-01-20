############################################################
## 0. Setup
############################################################
library(devtools)
install_github("GenomicSEM/GenomicSEM")
library(GenomicSEM)
library(rstudioapi)
library(data.table)
library(readxl)

# Set working directory
setwd(dirname(getActiveDocumentContext()$path))

# Folder with raw GWAS summary stats
sumstats_dir <- "sumstats_traits"

# Explicit trait order (this MUST stay consistent across munge, ldsc, sumstats)
traits <- c(
  "adhd2022",
  "adrd2022",
  "als2021",
  "alz2019",
  "an2017",
  "asd2019",
  "bip2024",
  "ea2022",
  "mdd2025",
  "neuro2018",
  "ocd2024",
  "ocs2024",
  "panic2019",
  "ptsd2024",
  "scz2022"
)

raw_files <- file.path(sumstats_dir, paste0(traits, ".txt"))

############################################################
## 1. Munge summary statistics (Wiki 3, Step 1)
############################################################
# HapMap3 reference snplist for LDSC
hm3 <- "eur_w_ld_chr/w_hm3.snplist"

# N vector:
# We already have an N column per SNP in the files, so let munge use that:
N_vec <- rep(NA, length(traits))

info.filter <- 0.9
maf.filter  <- 0.01

munge(
  files       = raw_files,
  hm3         = hm3,
  trait.names = traits,
  N           = N_vec,
  info.filter = info.filter,
  maf.filter  = maf.filter
)

# This writes files like "adhd2022.sumstats.gz" in the working dir.

############################################################
## 2. Multivariable LDSC (Wiki 3, Step 2)
############################################################
munged_files <- paste0(traits, ".sumstats.gz")

# ---- IMPORTANT: fill these two vectors correctly ----
# sample.prev: sample prevalence (cases / total) for *binary* traits.
#   If munged with *sum of effective N*, use 0.5 instead.
#   For continuous traits (EA, neuroticism), use NA.
#
# population.prev: population prevalence; NA for continuous traits.
sample.prev <- c(
  0.17,  # adhd2022   38691 cases, 186843 controls
  0.48,  # adrd2022   20464 cases, 22244 controls
  0.19,  # als2021   29612 cases, 122656 controls
  0.34,  # alz2019   21982 cases, 41944 controls
  0.24,  # an2017    3495 cases, 10982 controls
  0.4,  # asd2019   18381 cases, 27969 controls
  0.05,  # bip2024   131969 cases, 2322416 controls
  NA,   # ea2022     (continuous)
  0.14,  # mdd2025   688808 cases, 4364225 controls
  NA,   # neuro2018  (continuous)
  0.03,  # ocd2024   53660 cases, 2044417 controls
  NA,  # ocs2024    (continuous)   
  0.22,  # panic2019   2248 cases, 7992 controls
  0.5,  # ptsd2024    NEFF
  0.43   # scz2022   74776 cases, 101023 controls
)

population.prev <- c(
  0.05, # adhd2022
  0.10, # adrd2022   (e.g. dementia/ADR)
  0.001,# als2021
  0.10, # alz2019
  0.01, # an2017
  0.01, # asd2019
  0.02, # bip2024
  NA,   # ea2022 (continuous)
  0.15, # mdd2025
  NA,   # neuro2018
  0.02, # ocd2024 
  NA,   # ocs2024 (continuous)
  0.03, # panic2019
  0.08, # ptsd2024
  0.01  # scz2022
)
# -----------------------------------------------------

ld_folder  <- "eur_w_ld_chr/"
wld_folder <- "eur_w_ld_chr/"

# Remove adrd2022 from the trait list because of low overlap
traits <- setdiff(traits, "adrd2022")
raw_files <- raw_files[-2]

munged_files <- paste0(traits, ".sumstats.gz")
sample.prev <- sample.prev[-2]     # remove second entry
population.prev <- population.prev[-2]
LDSCoutput <- ldsc(
  traits = munged_files,
  sample.prev = sample.prev,
  population.prev = population.prev,
  ld = ld_folder,
  wld = wld_folder,
  trait.names = traits
) # Manually get h2 from log and put into h2_table.csv

h2_table <- read.csv("h2_table.csv", header = TRUE)
h2_table$z <- h2_table$h2 / h2_table$se
h2_table$p   <- 2 * pnorm(-abs(h2_table$z))
h2_table$fdr <- p.adjust(h2_table$p, method = "fdr")

write.csv(h2_table, "h2_table.csv")

# KEEP ONLY TRAITS WITH h² Z-score ≥ 2 (remove an2017, panic2019)
filtered_traits <- h2_table$trait[h2_table$z >= 2]

cat("\n\n=== Traits passing QC (h² z ≥ 2) ===\n")
print(filtered_traits)

raw_files <- file.path(sumstats_dir, paste0(filtered_traits, ".txt"))
munged_files_f <- paste0(filtered_traits, ".sumstats.gz")
sample.prev_f     <- as.numeric(sample_prev_all[filtered_traits])
population.prev_f <- as.numeric(population_prev_all[filtered_traits])

LDSCoutput_f <- ldsc(
  traits          = munged_files_f,
  sample.prev     = sample.prev_f,
  population.prev = population.prev_f,
  ld              = ld_folder,
  wld             = wld_folder,
  trait.names     = filtered_traits
)

save(LDSCoutput, file = "LDSCoutput_psych_12traits.RData")
load("LDSCoutput_psych_12traits.RData")

############################################################
## 3. Fit genome-wide SEM model (NO SNP effects) (Wiki 3, Step 3)
############################################################
# inspect the common-factor model on S,V without SNPs:
CommonFactor_DWLS <- commonfactor(covstruc = LDSCoutput, estimation = "DWLS")
results_1factor <- CommonFactor_DWLS$results
write.csv(CommonFactor_DWLS$results, "GenowideModel_1factor.csv")

#smooth the S matrix for EFA using the nearPD function in the Matrix package. 
require(Matrix)
Ssmooth<-as.matrix((nearPD(LDSCoutput$S, corr = FALSE))$mat)

require(stats)

#run EFA with promax rotation and 2 factors using the factanal function in the stats package
EFA<-factanal(covmat = Ssmooth, factors = 4, rotation = "promax")
EFA$loadings

#Specify the Genomic confirmatory factor model
CFAofEFA <- '
# Factor definitions
F1 =~ ptsd2024 + neuro2018 + als2021
F2 =~ scz2022 + bip2024 + ocd2024
F3 =~ adhd2022 + asd2019 + alz2019
F4 =~ mdd2025 + ocs2024

# EA as its own factor (optional but recommended)
F5 =~ ea2022

# Factor correlations
F1 ~~ F2 + F3 + F4 + F5
F2 ~~ F3 + F4 + F5
F3 ~~ F4 + F5
F4 ~~ F5'

#run the model
Fit_5f<-usermodel(LDSCoutput, estimation = "DWLS", model = CFAofEFA,
                  CFIcalc = TRUE, std.lv = TRUE, imp_cov = FALSE)


save(Fit_5f, file="Fit_5f_genowide.RData")




