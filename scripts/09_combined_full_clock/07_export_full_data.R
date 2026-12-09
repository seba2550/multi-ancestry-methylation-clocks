PROJECT_ROOT <- Sys.getenv("PROJECT_ROOT", unset = ".")  # repo root; see README
FULL_ROOT <- file.path(PROJECT_ROOT, "Aim_2_v2/two_clock_methylation")  # Combined_Full clock workspace
# ==============================================================================
# export_full_data.R — Export full pooled EUR+AFR data for Python
# ==============================================================================
cat("===========================================================\n")
cat("  Exporting FULL Combined (EUR+AFR) Data (No Splits)\n")
cat("===========================================================\n\n")

export_dir <- file.path(FULL_ROOT, "full_dataset_analysis/data")
dir.create(export_dir, showWarnings = FALSE, recursive = TRUE)

transform_age <- function(age, adult_age = 20) {
    ifelse(age <= adult_age, log(age + 1) - log(adult_age + 1), (age - adult_age) / (adult_age + 1))
}

# 1. Load EUR
cat("Loading entire EUR (Swedish) dataset...\n")
beta_A <- readRDS(file.path(FULL_ROOT, "data/processed/GSE87571_beta_final.rds"))
meta_A <- readRDS(file.path(FULL_ROOT, "data/processed/GSE87571_meta_final.rds"))
meta_A <- meta_A[match(colnames(beta_A), meta_A$sample_ID), ]

# Apply explicit EUR age filter >= 30
keep_eur <- meta_A$age >= 30
meta_A <- meta_A[keep_eur, ]
beta_A <- beta_A[, keep_eur]

cat(sprintf("  EUR (Filtered >= 30y): %d samples x %d CpGs\n", ncol(beta_A), nrow(beta_A)))

# 2. Load AFR
cat("Loading entire AFR (GENOA) dataset...\n")
beta_B <- readRDS(file.path(FULL_ROOT, "data/processed/GSE210255_beta_final.rds"))
meta_B <- readRDS(file.path(FULL_ROOT, "data/processed/GSE210255_meta_final.rds"))
meta_B <- meta_B[match(colnames(beta_B), meta_B$sample_ID), ]
cat(sprintf("  AFR: %d samples x %d CpGs\n", ncol(beta_B), nrow(beta_B)))

# 3. Combine
shared_cpgs <- intersect(rownames(beta_A), rownames(beta_B))
cat(sprintf("  Shared CpGs: %d\n", length(shared_cpgs)))

# Being explicitly mindful of memory - load slices into new matrix
beta_combined <- cbind(beta_A[shared_cpgs, ], beta_B[shared_cpgs, ])
meta_combined <- rbind(
    data.frame(sample_ID = meta_A$sample_ID, age = meta_A$age, stringsAsFactors = FALSE),
    data.frame(sample_ID = meta_B$sample_ID, age = meta_B$age, stringsAsFactors = FALSE)
)

# Free individual matrices immediately to save max overhead
rm(beta_A, beta_B, meta_A, meta_B)
gc(verbose = FALSE)

n_samples <- ncol(beta_combined)
n_features <- nrow(beta_combined)
cat(sprintf("\n  Combined Pool: %d samples x %d CpGs\n", n_samples, n_features))

# 4. Transpose
cat("  Transposing matrix for Python (Memory heavy operation)...\n")
X_train <- t(beta_combined)
rm(beta_combined)
gc(verbose = FALSE)

y_raw <- meta_combined$age
y_transformed <- transform_age(y_raw)

prefix <- file.path(export_dir, "clock_combined_full")

# 5. Export
cat("  Writing binary X.bin (Sequential double vectors)...\n")
con <- file(paste0(prefix, "_X.bin"), "wb")
for (i in seq_len(n_samples)) {
    writeBin(as.double(X_train[i, ]), con)
}
close(con)
cat("  Binary export complete!\n")

writeLines(c(as.character(n_samples), as.character(n_features)), paste0(prefix, "_X_dims.txt"))
writeLines(colnames(X_train), paste0(prefix, "_cpg_names.txt"))
write.csv(
    data.frame(sample_id = meta_combined$sample_ID, age_raw = y_raw, age_transformed = y_transformed),
    paste0(prefix, "_y.csv"),
    row.names = FALSE
)

file_size_gb <- file.info(paste0(prefix, "_X.bin"))$size / 1e9
cat(sprintf("  Binary file size: %.2f GB\n", file_size_gb))
cat(sprintf("  Exported to: %s_*\n\n", prefix))

cat("===========================================================\n")
cat("  Memory-safe export complete.\n")
cat("===========================================================\n")
