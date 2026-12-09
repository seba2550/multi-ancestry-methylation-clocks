PROJECT_ROOT <- Sys.getenv("PROJECT_ROOT", unset = ".")  # repo root; see README
FULL_ROOT <- file.path(PROJECT_ROOT, "Aim_2_v2/two_clock_methylation")  # Combined_Full clock workspace
# ==============================================================================
# load_genoa.R — Load and standardize GSE210255 (GENOA African American, EPIC)
# Two-Clock Methylation Aging Study — Module 01
# ==============================================================================
#
# This script:
#   1. Downloads metadata via GEOquery
#   2. Loads pre-downloaded space-separated beta matrix
#   3. Aligns metadata to beta matrix sample order
#   4. Applies age restriction (20–80 inclusive)
#   5. Converts to numeric matrix with CpG rownames
#   6. Validates values and alignment
#   7. Saves .rds and .csv outputs
# ==============================================================================

library(GEOquery)
library(data.table)
library(dplyr)
cat("===========================================================\n")
cat("  Loading GSE210255 (GENOA African American, EPIC)\n")
cat("===========================================================\n\n")

# ---- Step 1: Load metadata via GEOquery ----
cat("Step 1: Downloading metadata from GEO...\n")
gse <- getGEO("GSE210255", GSEMatrix = TRUE)
gse_data <- gse[[1]]
phenos <- pData(gse_data)

# Free memory immediately
rm(gse, gse_data)
gc()

cat(sprintf("  Raw metadata rows: %d\n", nrow(phenos)))

# Parse age from characteristics_ch1.2
phenos$age <- as.numeric(gsub(".+:\\s*([0-9.]+).*", "\\1", phenos$characteristics_ch1.2))

# Parse sex from characteristics_ch1.1
# Converts "gender: F" -> "F" and "gender: M" -> "M"
phenos$sex <- gsub("gender: ", "", phenos$characteristics_ch1.1)

# Confirm sex values are exactly F and M
valid_sex <- phenos$sex %in% c("F", "M")
if (!all(valid_sex)) {
    n_invalid <- sum(!valid_sex)
    cat(sprintf("  WARNING: %d samples with unexpected sex values. Setting to NA.\n", n_invalid))
    cat(sprintf(
        "    Unique unexpected values: %s\n",
        paste(unique(phenos$sex[!valid_sex]), collapse = ", ")
    ))
    phenos$sex[!valid_sex] <- NA
}

cat(sprintf(
    "  Sex counts: F=%d, M=%d\n",
    sum(phenos$sex == "F", na.rm = TRUE),
    sum(phenos$sex == "M", na.rm = TRUE)
))

# Add fixed ancestry label
phenos$ancestry_label <- "AFR_Am"

# Build sample_ID: strip "sample" from title field
# Converts "Methylation_EPIC_sample1" -> "Methylation_EPIC_1"
phenos$sample_ID <- gsub("sample", "", phenos$title)

# Print side-by-side title vs sample_ID for visual confirmation
cat("\n  Sample ID construction (title -> sample_ID):\n")
print(data.frame(
    title     = head(phenos$title, 6),
    sample_ID = head(phenos$sample_ID, 6)
), right = FALSE)
cat("\n")

cat(sprintf(
    "  Age range: %.0f – %.0f\n",
    min(phenos$age, na.rm = TRUE), max(phenos$age, na.rm = TRUE)
))

# ---- Step 2: Load beta matrix from pre-downloaded flat file ----
cat("Step 2: Loading beta matrix from pre-downloaded file...\n")
cat("  (This is a ~21 GB file — this may take several minutes)\n")

beta_file <- "~/Desktop/Capra Lab/Thesis Project/Aim_1/AA_GENOA_Methylation_Data/GSE210255_Beta_value_EPIC.txt"

beta_genoa <- fread(beta_file,
    header = TRUE, sep = " ",
    check.names = FALSE, quote = "\""
)

cat(sprintf("  Raw dimensions: %d rows x %d columns\n", nrow(beta_genoa), ncol(beta_genoa)))

# Rename first column to CpG
colnames(beta_genoa)[1] <- "CpG"

# Print first 10 column names for user confirmation
cat("  First 10 column names:\n")
cat(sprintf("    %s\n", paste(head(colnames(beta_genoa), 10), collapse = ", ")))

# ---- Step 3: Align metadata and beta matrix ----
cat("\nStep 3: Aligning metadata to beta matrix...\n")

sample_ids_in_beta <- colnames(beta_genoa)[-1] # exclude CpG column
matching_indices <- match(sample_ids_in_beta, phenos$sample_ID)

n_matched <- sum(!is.na(matching_indices))
n_unmatched <- sum(is.na(matching_indices))

cat(sprintf(
    "  Beta columns: %d | Matched to phenos: %d | Unmatched: %d\n",
    length(sample_ids_in_beta), n_matched, n_unmatched
))

if (any(is.na(matching_indices))) {
    # Print mismatched IDs to help diagnose the problem
    unmatched <- sample_ids_in_beta[is.na(matching_indices)]
    message("Unmatched beta column IDs: ", paste(head(unmatched, 10), collapse = ", "))
    stop("Sample ID alignment failed. Check sample_ID parsing in Step 1.")
}

phenos_genoa <- phenos[matching_indices, ]

cat(sprintf(
    "  phenos_genoa rows: %d | beta_genoa sample cols: %d\n",
    nrow(phenos_genoa), ncol(beta_genoa) - 1
))

stopifnot(nrow(phenos_genoa) == ncol(beta_genoa) - 1)

# ---- Step 4: Apply age restriction (20–80 inclusive) ----
cat("\nStep 4: Applying age restriction (20–80)...\n")

n_before <- nrow(phenos_genoa)
keep_genoa <- phenos_genoa$age >= 20 & phenos_genoa$age <= 80 &
    !is.na(phenos_genoa$age)

phenos_genoa <- phenos_genoa[keep_genoa, ]
beta_genoa <- beta_genoa[, c(TRUE, keep_genoa), with = FALSE]

n_after <- nrow(phenos_genoa)
cat(sprintf("  Before: %d | After: %d | Removed: %d\n", n_before, n_after, n_before - n_after))

# ---- Step 5: Convert to numeric matrix with CpG rownames ----
cat("\nStep 5: Converting to matrix...\n")

cpg_ids <- beta_genoa$CpG
beta_genoa_m <- as.matrix(beta_genoa[, -1])
rownames(beta_genoa_m) <- cpg_ids
rm(beta_genoa)
gc()

cat(sprintf(
    "  Matrix dimensions: %d probes x %d samples\n",
    nrow(beta_genoa_m), ncol(beta_genoa_m)
))

# ---- Step 6: Validate ----
cat("\nStep 6: Validating...\n")

# Check rownames start with "cg"
n_cg <- sum(grepl("^cg", rownames(beta_genoa_m)))
cat(sprintf("  Probes starting with 'cg': %d / %d\n", n_cg, nrow(beta_genoa_m)))

# Check values in [0, 1] — column-wise to stay within memory
# (full-matrix range() exceeds the 32 GB limit)
cat("  Computing value range (column-wise for memory efficiency)...\n")
global_min <- Inf
global_max <- -Inf
for (j in seq_len(ncol(beta_genoa_m))) {
    col_range <- range(beta_genoa_m[, j], na.rm = TRUE)
    global_min <- min(global_min, col_range[1])
    global_max <- max(global_max, col_range[2])
}
val_range <- c(global_min, global_max)
cat(sprintf("  Value range: [%.4f, %.4f]\n", val_range[1], val_range[2]))

if (val_range[1] < -0.1 || val_range[2] > 1.1) {
    cat("  WARNING: Values appear to be M-values. Converting to beta column-wise.\n")
    for (j in seq_len(ncol(beta_genoa_m))) {
        M <- beta_genoa_m[, j]
        beta_genoa_m[, j] <- 2^M / (2^M + 1)
    }
    rm(M)
    # Re-check range on a sample of columns
    sample_cols <- sample(ncol(beta_genoa_m), min(10, ncol(beta_genoa_m)))
    new_range <- range(beta_genoa_m[, sample_cols], na.rm = TRUE)
    cat(sprintf("  New value range (sampled): [%.4f, %.4f]\n", new_range[1], new_range[2]))
}

# Confirm column/row alignment
if (!all(phenos_genoa$sample_ID == colnames(beta_genoa_m))) {
    cat("  Reordering phenos to match beta column order...\n")
    phenos_genoa <- phenos_genoa[match(colnames(beta_genoa_m), phenos_genoa$sample_ID), ]
}
stopifnot(all(phenos_genoa$sample_ID == colnames(beta_genoa_m)))
cat("  Column/row alignment: CONFIRMED\n")

# ---- Step 7: Save ----
cat("\nStep 7: Saving outputs...\n")

saveRDS(beta_genoa_m, file.path(FULL_ROOT, "data/raw/GSE210255_beta.rds"))
saveRDS(phenos_genoa, file.path(FULL_ROOT, "data/raw/GSE210255_pheno.rds"))
write.csv(phenos_genoa, file.path(FULL_ROOT, "data/raw/GSE210255_pheno.csv"), row.names = FALSE)

cat("  Saved: data/raw/GSE210255_beta.rds\n")
cat("  Saved: data/raw/GSE210255_pheno.rds\n")
cat("  Saved: data/raw/GSE210255_pheno.csv\n")

# ---- Final summary ----
cat("\n===========================================================\n")
cat("  GSE210255 (GENOA/AFR-Am) — Summary\n")
cat("===========================================================\n")
cat(sprintf("  Samples (post age filter 20–80): %d\n", nrow(phenos_genoa)))
cat(sprintf("  Probes: %d\n", nrow(beta_genoa_m)))
cat(sprintf(
    "  Age:  min=%.0f  max=%.0f  mean=%.1f  median=%.0f  SD=%.1f\n",
    min(phenos_genoa$age), max(phenos_genoa$age),
    mean(phenos_genoa$age), median(phenos_genoa$age),
    sd(phenos_genoa$age)
))
cat(sprintf(
    "  Sex:  F=%d (%.1f%%)  M=%d (%.1f%%)\n",
    sum(phenos_genoa$sex == "F"),
    100 * mean(phenos_genoa$sex == "F"),
    sum(phenos_genoa$sex == "M"),
    100 * mean(phenos_genoa$sex == "M")
))
cat("\n  First 5 rows of metadata:\n")
print(head(phenos_genoa[, c("sample_ID", "age", "sex", "ancestry_label")], 5))
cat("\n  Sample ID head (confirming 'sample' stripping):\n")
print(data.frame(
    title     = head(phenos_genoa$title, 6),
    sample_ID = head(phenos_genoa$sample_ID, 6)
), right = FALSE)
cat("\n===========================================================\n")
cat("  load_genoa.R complete.\n")
cat("===========================================================\n")
