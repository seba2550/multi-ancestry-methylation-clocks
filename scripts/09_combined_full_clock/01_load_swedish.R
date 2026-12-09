PROJECT_ROOT <- Sys.getenv("PROJECT_ROOT", unset = ".")  # repo root; see README
FULL_ROOT <- file.path(PROJECT_ROOT, "Aim_2_v2/two_clock_methylation")  # Combined_Full clock workspace
# ==============================================================================
# load_swedish.R — Load and standardize GSE87571 (White Swedish, 450K)
# Two-Clock Methylation Aging Study — Module 01
# ==============================================================================
#
# This script:
#   1. Downloads metadata via GEOquery
#   2. Loads two pre-downloaded beta matrix files, strips p-value columns, merges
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
cat("  Loading GSE87571 (White Swedish, 450K)\n")
cat("===========================================================\n\n")

# ---- Step 1: Load metadata via GEOquery ----
cat("Step 1: Downloading metadata from GEO...\n")
gse <- getGEO("GSE87571", GSEMatrix = TRUE)
gse_data <- gse[[1]]
phenos <- pData(gse_data)

# Free memory immediately
rm(gse, gse_data)
gc()

cat(sprintf("  Raw metadata rows: %d\n", nrow(phenos)))

# Parse age from characteristics_ch1.1
phenos$age <- as.numeric(gsub(".*age: ([0-9]+).*", "\\1", phenos$characteristics_ch1.1))

# Parse sex from gender:ch1
phenos$sex <- phenos$`gender:ch1`

# Harmonize sex labels to F / M
phenos$sex <- dplyr::recode(phenos$sex, "Female" = "F", "Male" = "M")

# Add fixed ancestry label
phenos$ancestry_label <- "EUR"

# Build sample_ID: first whitespace-delimited token of title
phenos$sample_ID <- gsub("^([^ ]+).*", "\\1", phenos$title)

cat(sprintf("  Age range: %d – %d\n", min(phenos$age, na.rm = TRUE), max(phenos$age, na.rm = TRUE)))
cat(sprintf(
    "  Sex counts: F=%d, M=%d\n",
    sum(phenos$sex == "F", na.rm = TRUE),
    sum(phenos$sex == "M", na.rm = TRUE)
))

# ---- Step 2: Load beta matrices from pre-downloaded flat files ----
cat("\nStep 2: Loading beta matrices from pre-downloaded files...\n")

beta_file <- "~/Desktop/Capra Lab/Thesis Project/Aim_1/GSE87571/GSE87571_matrix1of2.txt"
beta_file2 <- "~/Desktop/Capra Lab/Thesis Project/Aim_1/GSE87571/GSE87571_matrix2of2.txt"

cat("  Loading matrix 1 of 2...\n")
beta1 <- fread(beta_file, header = TRUE, sep = "\t", check.names = FALSE)
cat(sprintf("    Dimensions: %d x %d\n", nrow(beta1), ncol(beta1)))

cat("  Loading matrix 2 of 2...\n")
beta2 <- fread(beta_file2, header = TRUE, sep = "\t", check.names = FALSE)
cat(sprintf("    Dimensions: %d x %d\n", nrow(beta2), ncol(beta2)))

# Strip p-value columns (any column name ending in ".1")
cols1 <- names(beta1)[!grepl("\\.1$", names(beta1))]
cols2 <- names(beta2)[!grepl("\\.1$", names(beta2))]
beta1 <- beta1[, ..cols1]
beta2 <- beta2[, ..cols2]

cat(sprintf("  After stripping p-value columns: %d / %d columns\n", ncol(beta1), ncol(beta2)))

# Rename ID_REF to CpG
beta1 <- dplyr::rename(beta1, CpG = ID_REF)
beta2 <- dplyr::rename(beta2, CpG = ID_REF)

# Merge on CpG
cat("  Merging matrices on CpG column...\n")
beta_swedish <- merge(beta1, beta2, by = "CpG", all = TRUE)
rm(beta1, beta2)
gc()

cat(sprintf(
    "  Merged beta matrix: %d probes x %d sample columns\n",
    nrow(beta_swedish), ncol(beta_swedish) - 1
))

# ---- Step 3: Align metadata and beta matrix ----
cat("\nStep 3: Aligning metadata to beta matrix...\n")

sample_ids_in_beta <- colnames(beta_swedish)[-1] # exclude CpG column
matching_indices <- match(sample_ids_in_beta, phenos$sample_ID)

n_matched <- sum(!is.na(matching_indices))
n_unmatched <- sum(is.na(matching_indices))

cat(sprintf(
    "  Beta columns: %d | Matched to phenos: %d | Unmatched: %d\n",
    length(sample_ids_in_beta), n_matched, n_unmatched
))

if (any(is.na(matching_indices))) {
    unmatched <- sample_ids_in_beta[is.na(matching_indices)]
    warning(sprintf(
        "Some beta column IDs not found in phenos (n=%d): %s",
        length(unmatched), paste(head(unmatched, 5), collapse = ", ")
    ))
    # Keep only matched columns
    keep_cols <- c(TRUE, !is.na(matching_indices))
    beta_swedish <- beta_swedish[, ..keep_cols]
    matching_indices <- na.omit(matching_indices)
}

phenos_swedish <- phenos[matching_indices, ]
cat(sprintf(
    "  phenos_swedish rows: %d | beta_swedish sample cols: %d\n",
    nrow(phenos_swedish), ncol(beta_swedish) - 1
))

stopifnot(nrow(phenos_swedish) == ncol(beta_swedish) - 1)

# ---- Step 4: Apply age restriction (20–80 inclusive) ----
cat("\nStep 4: Applying age restriction (20–80)...\n")

n_before <- nrow(phenos_swedish)
keep_swedish <- phenos_swedish$age >= 20 & phenos_swedish$age <= 80 &
    !is.na(phenos_swedish$age)

phenos_swedish <- phenos_swedish[keep_swedish, ]
beta_swedish <- beta_swedish[, c(TRUE, keep_swedish), with = FALSE]

n_after <- nrow(phenos_swedish)
cat(sprintf("  Before: %d | After: %d | Removed: %d\n", n_before, n_after, n_before - n_after))

# ---- Step 5: Convert to numeric matrix with CpG rownames ----
cat("\nStep 5: Converting to matrix...\n")

cpg_ids <- beta_swedish$CpG
beta_swedish_m <- as.matrix(beta_swedish[, -1])
rownames(beta_swedish_m) <- cpg_ids
rm(beta_swedish)
gc()

cat(sprintf(
    "  Matrix dimensions: %d probes x %d samples\n",
    nrow(beta_swedish_m), ncol(beta_swedish_m)
))

# ---- Step 6: Validate ----
cat("\nStep 6: Validating...\n")

# Check rownames start with "cg"
n_cg <- sum(grepl("^cg", rownames(beta_swedish_m)))
cat(sprintf("  Probes starting with 'cg': %d / %d\n", n_cg, nrow(beta_swedish_m)))

# Check values in [0, 1]
val_range <- range(beta_swedish_m, na.rm = TRUE)
cat(sprintf("  Value range: [%.4f, %.4f]\n", val_range[1], val_range[2]))

if (val_range[1] < -0.1 || val_range[2] > 1.1) {
    cat("  WARNING: Values appear to be M-values. Converting to beta.\n")
    beta_swedish_m <- 2^beta_swedish_m / (2^beta_swedish_m + 1)
    val_range <- range(beta_swedish_m, na.rm = TRUE)
    cat(sprintf("  New value range: [%.4f, %.4f]\n", val_range[1], val_range[2]))
}

# Confirm column/row alignment
# phenos_swedish rownames should match beta column names
if (!all(phenos_swedish$sample_ID == colnames(beta_swedish_m))) {
    cat("  Reordering phenos to match beta column order...\n")
    phenos_swedish <- phenos_swedish[match(colnames(beta_swedish_m), phenos_swedish$sample_ID), ]
}
stopifnot(all(phenos_swedish$sample_ID == colnames(beta_swedish_m)))
cat("  Column/row alignment: CONFIRMED\n")

# ---- Step 7: Save ----
cat("\nStep 7: Saving outputs...\n")

saveRDS(beta_swedish_m, file.path(FULL_ROOT, "data/raw/GSE87571_beta.rds"))
saveRDS(phenos_swedish, file.path(FULL_ROOT, "data/raw/GSE87571_pheno.rds"))
write.csv(phenos_swedish, file.path(FULL_ROOT, "data/raw/GSE87571_pheno.csv"), row.names = FALSE)

cat("  Saved: data/raw/GSE87571_beta.rds\n")
cat("  Saved: data/raw/GSE87571_pheno.rds\n")
cat("  Saved: data/raw/GSE87571_pheno.csv\n")

# ---- Final summary ----
cat("\n===========================================================\n")
cat("  GSE87571 (Swedish/EUR) — Summary\n")
cat("===========================================================\n")
cat(sprintf("  Samples (post age filter 20–80): %d\n", nrow(phenos_swedish)))
cat(sprintf("  Probes: %d\n", nrow(beta_swedish_m)))
cat(sprintf(
    "  Age:  min=%.0f  max=%.0f  mean=%.1f  median=%.0f  SD=%.1f\n",
    min(phenos_swedish$age), max(phenos_swedish$age),
    mean(phenos_swedish$age), median(phenos_swedish$age),
    sd(phenos_swedish$age)
))
cat(sprintf(
    "  Sex:  F=%d (%.1f%%)  M=%d (%.1f%%)\n",
    sum(phenos_swedish$sex == "F"),
    100 * mean(phenos_swedish$sex == "F"),
    sum(phenos_swedish$sex == "M"),
    100 * mean(phenos_swedish$sex == "M")
))
cat("\n  First 5 rows of metadata:\n")
print(head(phenos_swedish[, c("sample_ID", "age", "sex", "ancestry_label")], 5))
cat("\n===========================================================\n")
cat("  load_swedish.R complete.\n")
cat("===========================================================\n")
