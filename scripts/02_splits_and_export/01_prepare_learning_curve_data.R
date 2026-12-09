PROJECT_ROOT <- Sys.getenv("PROJECT_ROOT", unset = ".")  # repo root; see README
# ==============================================================================
# 01_prepare_learning_curve_data.R
# Prepares memory-efficient binary matrices for Python learning curve training
# Intersects CpGs between EUR (GSE55763) and AFR-Am (combined_AA_GENOA)
# ==============================================================================

library(data.table)
library(dplyr)
library(stringr)

cat("===========================================================\n")
cat("  Preparing Data for Comparative Learning Curve\n")
cat("===========================================================\n\n")

afr_beta_path <- file.path(PROJECT_ROOT, "data/processed/combined_AA_GENOA/combined_beta_AA_GENOA.csv.gz")
afr_meta_path <- file.path(PROJECT_ROOT, "data/processed/combined_AA_GENOA/combined_metadata_AA_GENOA.csv")

eur_beta_path <- file.path(PROJECT_ROOT, "Aim_2_v2/two_clock_methylation/data/external/GSE55763/beta_matrix_formatted.rds")
eur_meta_path <- file.path(PROJECT_ROOT, "Aim_2_v2/two_clock_methylation/data/external/GSE55763/sample_sheet_aligned.csv")

out_dir <- file.path(PROJECT_ROOT, "data/processed/learning_curve_data")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# ---- 1. Load EUR ----
cat("Loading EUR beta matrix (RDS)...\n")
eur_beta <- readRDS(eur_beta_path)
eur_cpgs <- rownames(eur_beta)

cat("Loading EUR metadata...\n")
eur_meta <- read.csv(eur_meta_path, stringsAsFactors = FALSE)
eur_meta$age_raw <- as.numeric(eur_meta$age)
eur_meta <- eur_meta %>% filter(!is.na(age_raw))
eur_samples <- intersect(colnames(eur_beta), eur_meta$sample_id)
eur_beta <- eur_beta[, eur_samples]
eur_meta <- eur_meta[match(eur_samples, eur_meta$sample_id), ]

# ---- 2. Extract AFR CpGs ----
cat("Extracting AFR CpGs...\n")
afr_cpgs_df <- fread(afr_beta_path, select = 1, col.names = "CpG")
afr_cpgs <- afr_cpgs_df$CpG
rm(afr_cpgs_df)
gc()

# ---- 3. Intersect ----
common_cpgs <- intersect(eur_cpgs, afr_cpgs)
cat(sprintf("Found %d common CpGs between EUR and AFR-Am.\n", length(common_cpgs)))

# ---- 4. Subset EUR and Export Binary ----
cat("Subsetting EUR matrix and exporting...\n")
eur_beta_sub <- eur_beta[common_cpgs, ]
rm(eur_beta)
gc()

writeLines(as.character(c(ncol(eur_beta_sub), nrow(eur_beta_sub))), file.path(out_dir, "clock_combined_full_eur_X_dims.txt"))
writeLines(common_cpgs, file.path(out_dir, "clock_combined_full_eur_cpg_names.txt"))
write.csv(data.frame(sample_id = eur_samples, age_raw = eur_meta$age_raw), file.path(out_dir, "clock_combined_full_eur_y.csv"), row.names = FALSE)
con <- file(file.path(out_dir, "clock_combined_full_eur_X.bin"), "wb")
writeBin(as.double(as.vector(eur_beta_sub)), con)
close(con)
rm(eur_beta_sub)
gc()

# ---- 5. Load AFR Subset and Export Binary ----
cat("Loading full AFR matrix (this may take memory)...\n")
afr_beta_full <- fread(afr_beta_path)
afr_cpgs_full <- afr_beta_full$CpG
afr_beta_full <- as.data.frame(afr_beta_full)
rownames(afr_beta_full) <- afr_cpgs_full
afr_beta_full <- as.matrix(afr_beta_full[, -1])

cat("Subsetting AFR matrix and exporting...\n")
afr_beta_sub <- afr_beta_full[common_cpgs, ]
rm(afr_beta_full)
gc()

afr_meta <- read.csv(afr_meta_path, stringsAsFactors = FALSE)
afr_meta$age_raw <- as.numeric(afr_meta$age)
afr_meta <- afr_meta %>% filter(!is.na(age_raw))
afr_samples <- intersect(colnames(afr_beta_sub), afr_meta$sample_id)
afr_beta_sub <- afr_beta_sub[, afr_samples]
afr_meta <- afr_meta[match(afr_samples, afr_meta$sample_id), ]

writeLines(as.character(c(ncol(afr_beta_sub), nrow(afr_beta_sub))), file.path(out_dir, "clock_combined_full_afr_X_dims.txt"))
writeLines(common_cpgs, file.path(out_dir, "clock_combined_full_afr_cpg_names.txt"))
write.csv(data.frame(sample_id = afr_samples, age_raw = afr_meta$age_raw), file.path(out_dir, "clock_combined_full_afr_y.csv"), row.names = FALSE)
con <- file(file.path(out_dir, "clock_combined_full_afr_X.bin"), "wb")
writeBin(as.double(as.vector(afr_beta_sub)), con)
close(con)
cat("Data successfully prepared.\n")
