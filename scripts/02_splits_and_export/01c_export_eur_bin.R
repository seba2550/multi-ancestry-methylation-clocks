PROJECT_ROOT <- Sys.getenv("PROJECT_ROOT", unset = ".")  # repo root; see README
library(dplyr)
cat("Loading EUR beta matrix (RDS)...\n")
eur_beta_path <- file.path(PROJECT_ROOT, "Aim_2_v2/two_clock_methylation/data/external/GSE55763/beta_matrix_formatted.rds")
eur_beta <- readRDS(eur_beta_path)

eur_sample_ids <- eur_beta[, "sample_id"]
rownames(eur_beta) <- eur_sample_ids
eur_beta <- eur_beta[, -1] # Remove the sample_id column

eur_meta_path <- file.path(PROJECT_ROOT, "Aim_2_v2/two_clock_methylation/data/external/GSE55763/sample_sheet_aligned.csv")

out_dir <- file.path(PROJECT_ROOT, "data/processed/learning_curve_data")
common_cpgs <- readLines(file.path(out_dir, "common_cpgs.txt"))

eur_meta <- read.csv(eur_meta_path, stringsAsFactors = FALSE)
eur_meta$age_raw <- as.numeric(eur_meta$age)
eur_meta <- eur_meta %>% filter(!is.na(age_raw))

eur_samples <- intersect(rownames(eur_beta), eur_meta$sample_id)
eur_cpg_cols <- intersect(common_cpgs, colnames(eur_beta))

eur_meta <- eur_meta[match(eur_samples, eur_meta$sample_id), ]

writeLines(as.character(c(length(eur_cpg_cols), length(eur_samples), "cpgs_samples")), file.path(out_dir, "clock_combined_full_eur_X_dims.txt"))
writeLines(eur_cpg_cols, file.path(out_dir, "clock_combined_full_eur_cpg_names.txt"))
write.csv(data.frame(sample_id = eur_samples, age_raw = eur_meta$age_raw), file.path(out_dir, "clock_combined_full_eur_y.csv"), row.names = FALSE)

cat(sprintf("Writing binary sequentially for %d CpGs and %d samples...\n", length(eur_cpg_cols), length(eur_samples)))
con <- file(file.path(out_dir, "clock_combined_full_eur_X.bin"), "wb")

# Precompute indices to avoid O(N) string lookup on 473k column names!
col_indices <- match(eur_cpg_cols, names(eur_beta))

for (i in seq_along(col_indices)) {
    idx <- col_indices[i]
    col_vec <- as.double(eur_beta[[idx]]) # Fast O(1) list extraction by index
    # Handle NA
    if (any(is.na(col_vec))) {
        mean_val <- mean(col_vec, na.rm = TRUE)
        if (is.nan(mean_val)) mean_val <- 0.0
        col_vec[is.na(col_vec)] <- mean_val
    }
    writeBin(col_vec, con)
    
    if (i %% 50000 == 0) {
        cat(sprintf("  Processed %d / %d CpGs\n", i, length(eur_cpg_cols)))
    }
}

close(con)
cat("Exported EUR binary successfully.\n")
