PROJECT_ROOT <- Sys.getenv("PROJECT_ROOT", unset = ".")  # repo root; see README
FULL_ROOT <- file.path(PROJECT_ROOT, "Aim_2_v2/two_clock_methylation")  # Combined_Full clock workspace
# ==============================================================================
# impute_missing.R — Probe-wise mean imputation of remaining NAs
# Two-Clock Methylation Aging Study — Module 02
# ==============================================================================
#
# After sample QC, impute any remaining probe-level NAs using probe-wise
# mean imputation. This replaces NA with the mean beta of that probe across
# all samples in the same study. Fast and sufficient for the low missingness
# expected after probe QC filtering.
# ==============================================================================
cat("===========================================================\n")
cat("  Imputing Missing Values (Probe-wise Mean)\n")
cat("===========================================================\n\n")

# Load shared CpGs and removal IDs
shared_cpgs <- readRDS(file.path(FULL_ROOT, "data/processed/cpg_intersection_qc.rds"))
remove_swedish <- readRDS(file.path(FULL_ROOT, "data/processed/GSE87571_remove_ids.rds"))
remove_genoa <- readRDS(file.path(FULL_ROOT, "data/processed/GSE210255_remove_ids.rds"))

# ---- Function to impute one study ----
impute_study <- function(study_id, beta_path, pheno_path, remove_ids) {
    cat(sprintf("--- Imputing %s ---\n", study_id))

    # Load beta matrix
    cat("  Loading beta matrix...\n")
    beta <- readRDS(beta_path)
    phenos <- readRDS(pheno_path)

    # Remove QC-failed samples
    if (length(remove_ids) > 0) {
        keep_cols <- !colnames(beta) %in% remove_ids
        beta <- beta[, keep_cols]
        phenos <- phenos[phenos$sample_ID %in% colnames(beta), ]
        cat(sprintf(
            "  Removed %d QC-failed samples. Remaining: %d\n",
            length(remove_ids), ncol(beta)
        ))
    } else {
        cat("  No samples to remove.\n")
    }

    # Subset to shared CpGs
    beta <- beta[rownames(beta) %in% shared_cpgs, ]
    cat(sprintf("  Subset to %d shared CpGs\n", nrow(beta)))

    # Count NAs before imputation
    n_na_before <- sum(is.na(beta))
    total_cells <- length(beta)
    cat(sprintf(
        "  NAs before imputation: %d (%.4f%%)\n",
        n_na_before, 100 * n_na_before / total_cells
    ))

    if (n_na_before > 0) {
        # Probe-wise mean imputation (row-wise)
        cat("  Imputing with probe-wise means...\n")
        row_means <- rowMeans(beta, na.rm = TRUE)

        # Find NA positions and replace
        na_rows <- which(is.na(beta), arr.ind = TRUE)
        if (nrow(na_rows) > 0) {
            beta[na_rows] <- row_means[na_rows[, 1]]
        }

        n_na_after <- sum(is.na(beta))
        cat(sprintf("  NAs after imputation: %d\n", n_na_after))

        if (n_na_after > 0) {
            cat("  WARNING: Some NAs remain (probes with all-NA values).\n")
            # Remove any probes that are still all NA
            all_na_probes <- rowSums(is.na(beta)) == ncol(beta)
            if (any(all_na_probes)) {
                cat(sprintf("  Removing %d all-NA probes.\n", sum(all_na_probes)))
                beta <- beta[!all_na_probes, ]
            }
        }
    } else {
        cat("  No NAs found. Skipping imputation.\n")
    }

    cat(sprintf(
        "  Final dimensions: %d probes x %d samples\n",
        nrow(beta), ncol(beta)
    ))

    return(list(beta = beta, phenos = phenos))
}

# ---- Process Swedish ----
result_swedish <- impute_study(
    "GSE87571",
    file.path(FULL_ROOT, "data/raw/GSE87571_beta.rds"),
    file.path(FULL_ROOT, "data/raw/GSE87571_pheno.rds"),
    remove_swedish
)

# Save immediately to free memory
saveRDS(result_swedish$beta, file.path(FULL_ROOT, "data/processed/GSE87571_beta_imputed.rds"))
saveRDS(result_swedish$phenos, file.path(FULL_ROOT, "data/processed/GSE87571_meta_qc.rds"))
cat("  Saved: GSE87571_beta_imputed.rds, GSE87571_meta_qc.rds\n\n")
rm(result_swedish)
gc(verbose = FALSE)

# ---- Process GENOA ----
result_genoa <- impute_study(
    "GSE210255",
    file.path(FULL_ROOT, "data/raw/GSE210255_beta.rds"),
    file.path(FULL_ROOT, "data/raw/GSE210255_pheno.rds"),
    remove_genoa
)

# Save immediately
saveRDS(result_genoa$beta, file.path(FULL_ROOT, "data/processed/GSE210255_beta_imputed.rds"))
saveRDS(result_genoa$phenos, file.path(FULL_ROOT, "data/processed/GSE210255_meta_qc.rds"))
cat("  Saved: GSE210255_beta_imputed.rds, GSE210255_meta_qc.rds\n")
rm(result_genoa)
gc(verbose = FALSE)

cat("\n===========================================================\n")
cat("  impute_missing.R complete.\n")
cat("===========================================================\n")
