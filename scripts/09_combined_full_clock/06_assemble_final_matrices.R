PROJECT_ROOT <- Sys.getenv("PROJECT_ROOT", unset = ".")  # repo root; see README
FULL_ROOT <- file.path(PROJECT_ROOT, "Aim_2_v2/two_clock_methylation")  # Combined_Full clock workspace
# ==============================================================================
# assemble_final_matrices.R — Build final analysis-ready matrices
# Two-Clock Methylation Aging Study — Module 02
# ==============================================================================
#
# 1. Load imputed beta matrices and QC-d metadata
# 2. Ensure CpG row order is identical across both matrices
# 3. Confirm sample alignment (colnames == metadata rownames)
# 4. Save final matrices for modeling
# ==============================================================================
cat("===========================================================\n")
cat("  Assembling Final Analysis-Ready Matrices\n")
cat("===========================================================\n\n")

# ---- Load data ----
shared_cpgs <- readRDS(file.path(FULL_ROOT, "data/processed/cpg_intersection_qc.rds"))

cat("Loading Swedish imputed data...\n")
beta_swedish <- readRDS(file.path(FULL_ROOT, "data/processed/GSE87571_beta_imputed.rds"))
meta_swedish <- readRDS(file.path(FULL_ROOT, "data/processed/GSE87571_meta_qc.rds"))

cat("Loading GENOA imputed data...\n")
beta_genoa <- readRDS(file.path(FULL_ROOT, "data/processed/GSE210255_beta_imputed.rds"))
meta_genoa <- readRDS(file.path(FULL_ROOT, "data/processed/GSE210255_meta_qc.rds"))

# ---- Step 1: Ensure both matrices have the same CpGs in the same order ----
cat("\nStep 1: Aligning CpG row order...\n")

# Use the intersection of what's available in both imputed matrices
# (should be the same as shared_cpgs, but handle edge cases)
common_cpgs <- intersect(rownames(beta_swedish), rownames(beta_genoa))
common_cpgs <- intersect(common_cpgs, shared_cpgs)
cat(sprintf("  Common CpGs across both imputed matrices: %d\n", length(common_cpgs)))

# Sort for consistent order
common_cpgs <- sort(common_cpgs)

beta_swedish <- beta_swedish[common_cpgs, ]
beta_genoa <- beta_genoa[common_cpgs, ]

# Verify row order is identical
stopifnot(all(rownames(beta_swedish) == rownames(beta_genoa)))
cat("  CpG row order: IDENTICAL ✓\n")

# ---- Step 2: Confirm sample alignment ----
cat("\nStep 2: Confirming sample alignment...\n")

# Swedish
if (!all(colnames(beta_swedish) == meta_swedish$sample_ID)) {
    cat("  Swedish: reordering metadata to match beta columns...\n")
    meta_swedish <- meta_swedish[match(colnames(beta_swedish), meta_swedish$sample_ID), ]
}
if (!all(colnames(beta_swedish) == meta_swedish$sample_ID)) {
    stop("  ERROR: Swedish sample alignment failed!")
}
cat(sprintf("  Swedish alignment: CONFIRMED (%d samples)\n", ncol(beta_swedish)))

# GENOA
if (!all(colnames(beta_genoa) == meta_genoa$sample_ID)) {
    cat("  GENOA: reordering metadata to match beta columns...\n")
    meta_genoa <- meta_genoa[match(colnames(beta_genoa), meta_genoa$sample_ID), ]
}
if (!all(colnames(beta_genoa) == meta_genoa$sample_ID)) {
    stop("  ERROR: GENOA sample alignment failed!")
}
cat(sprintf("  GENOA alignment: CONFIRMED (%d samples)\n", ncol(beta_genoa)))

# ---- Step 3: Final validation ----
cat("\nStep 3: Final validation...\n")

cat(sprintf("  Swedish: %d probes x %d samples\n", nrow(beta_swedish), ncol(beta_swedish)))
cat(sprintf("  GENOA:   %d probes x %d samples\n", nrow(beta_genoa), ncol(beta_genoa)))
cat(sprintf("  NAs in Swedish: %d\n", sum(is.na(beta_swedish))))
cat(sprintf("  NAs in GENOA:   %d\n", sum(is.na(beta_genoa))))

# ---- Step 4: Save final matrices ----
cat("\nStep 4: Saving final matrices...\n")

saveRDS(beta_swedish, file.path(FULL_ROOT, "data/processed/GSE87571_beta_final.rds"))
saveRDS(beta_genoa, file.path(FULL_ROOT, "data/processed/GSE210255_beta_final.rds"))
saveRDS(meta_swedish, file.path(FULL_ROOT, "data/processed/GSE87571_meta_final.rds"))
saveRDS(meta_genoa, file.path(FULL_ROOT, "data/processed/GSE210255_meta_final.rds"))

cat("  Saved: data/processed/GSE87571_beta_final.rds\n")
cat("  Saved: data/processed/GSE210255_beta_final.rds\n")
cat("  Saved: data/processed/GSE87571_meta_final.rds\n")
cat("  Saved: data/processed/GSE210255_meta_final.rds\n")

# ---- Final summary ----
cat("\n===========================================================\n")
cat("  Final Matrix Dimensions\n")
cat("===========================================================\n")
cat(sprintf(
    "  GSE87571 (Swedish/EUR):  %d probes x %d samples\n",
    nrow(beta_swedish), ncol(beta_swedish)
))
cat(sprintf(
    "  GSE210255 (GENOA/AFR):   %d probes x %d samples\n",
    nrow(beta_genoa), ncol(beta_genoa)
))
cat(sprintf("  Shared CpG count:        %d\n", length(common_cpgs)))
cat("===========================================================\n")
cat("  assemble_final_matrices.R complete.\n")
cat("===========================================================\n")
