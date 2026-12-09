PROJECT_ROOT <- Sys.getenv("PROJECT_ROOT", unset = ".")  # repo root; see README
FULL_ROOT <- file.path(PROJECT_ROOT, "Aim_2_v2/two_clock_methylation")  # Combined_Full clock workspace
# ==============================================================================
# qc_samples.R — Sample quality control for both studies
# Two-Clock Methylation Aging Study — Module 02
# ==============================================================================
#
# For each study, flag/remove samples based on:
#   1. Missing probe rate (>5% of QC-passed shared CpGs are NA)
#   2. Out-of-range betas (>1% of probes outside [0, 1])
#   3. Sex mismatch check (estimated vs reported sex) — FLAG only, do NOT remove
#
# Saves updated metadata with QC flags and lists of samples to remove.
# ==============================================================================

library(dplyr)
cat("===========================================================\n")
cat("  Sample QC\n")
cat("===========================================================\n\n")

# Load the QC-passed shared CpG list
shared_cpgs <- readRDS(file.path(FULL_ROOT, "data/processed/cpg_intersection_qc.rds"))
cat(sprintf("QC-passed shared CpGs: %d\n\n", length(shared_cpgs)))

# Load 450K annotation for chrX probes (used for sex estimation)
library(IlluminaHumanMethylation450kanno.ilmn12.hg19)
anno <- getAnnotation(IlluminaHumanMethylation450kanno.ilmn12.hg19)
chrX_probes <- rownames(anno[anno$chr == "chrX", ])
# Restrict to probes also in our shared set (after QC)
# For sex estimation, we also need chrX probes that may have been removed
# from the shared set. Use the study-level probes instead.
chrX_probes_all <- chrX_probes # Keep all chrX probes for sex estimation

# ---- Function to QC one study ----
qc_one_study <- function(study_id, beta_path, pheno_path) {
    cat(sprintf("--- Processing %s ---\n", study_id))

    # Load data
    cat("  Loading beta matrix...\n")
    beta <- readRDS(beta_path)
    phenos <- readRDS(pheno_path)

    n_samples <- ncol(beta)
    cat(sprintf("  Samples: %d | Probes: %d\n", n_samples, nrow(beta)))

    # Subset to shared CpGs for missing rate check
    beta_shared <- beta[rownames(beta) %in% shared_cpgs, ]
    cat(sprintf("  Shared CpGs in this matrix: %d\n", nrow(beta_shared)))

    # --- QC 1: Missing probe rate ---
    cat("  QC 1: Checking missing probe rate...\n")
    sample_miss_rate <- colMeans(is.na(beta_shared))
    fail_missing <- sample_miss_rate > 0.05
    cat(sprintf("    Samples with >5%% missing CpGs: %d\n", sum(fail_missing)))

    # --- QC 2: Out-of-range betas ---
    cat("  QC 2: Checking out-of-range betas...\n")
    # Check column-wise to be memory efficient
    oor_frac <- numeric(ncol(beta_shared))
    for (j in seq_len(ncol(beta_shared))) {
        vals <- beta_shared[, j]
        vals <- vals[!is.na(vals)]
        oor_frac[j] <- mean(vals < 0 | vals > 1)
    }
    names(oor_frac) <- colnames(beta_shared)
    fail_oor <- oor_frac > 0.01
    cat(sprintf("    Samples with >1%% out-of-range betas: %d\n", sum(fail_oor)))

    # --- QC 3: Sex mismatch check ---
    cat("  QC 3: Estimating biological sex from chrX betas...\n")
    chrX_in_beta <- intersect(chrX_probes_all, rownames(beta))
    cat(sprintf("    chrX probes available: %d\n", length(chrX_in_beta)))

    beta_chrX <- beta[chrX_in_beta, ]

    # Compute median chrX beta per sample (column-wise)
    median_chrX <- apply(beta_chrX, 2, function(x) median(x, na.rm = TRUE))

    # Estimate sex: high median (~0.4-0.5+) = female (2 X chromosomes, heterozygous)
    # Low median (~0.2-0.3) = male (hemizygous X)
    estimated_sex <- ifelse(median_chrX > 0.35, "F", "M")

    # Compare to reported sex
    reported_sex <- phenos$sex[match(colnames(beta), phenos$sample_ID)]
    sex_mismatch <- !is.na(reported_sex) & !is.na(estimated_sex) &
        reported_sex != estimated_sex

    cat(sprintf("    Sex mismatches detected: %d\n", sum(sex_mismatch)))
    if (sum(sex_mismatch) > 0) {
        mismatch_ids <- colnames(beta)[sex_mismatch]
        cat("    Mismatched samples:\n")
        for (id in mismatch_ids) {
            idx <- which(colnames(beta) == id)
            cat(sprintf(
                "      %s: reported=%s, estimated=%s (median chrX beta=%.3f)\n",
                id, reported_sex[idx], estimated_sex[idx], median_chrX[idx]
            ))
        }
    }

    # Confirm no out-of-range ages slipped through
    ages <- phenos$age
    age_oor <- ages < 20 | ages > 80 | is.na(ages)
    if (any(age_oor)) {
        cat(sprintf("  WARNING: %d samples with ages outside 20-80!\n", sum(age_oor)))
    } else {
        cat("  Age range check: all ages within 20-80 ✓\n")
    }

    # Free memory
    rm(beta, beta_shared, beta_chrX)
    gc(verbose = FALSE)

    # --- Compile results ---
    qc_result <- data.frame(
        sample_id = colnames(readRDS(beta_path)),
        miss_rate = sample_miss_rate,
        oor_rate = oor_frac,
        median_chrX_beta = median_chrX,
        estimated_sex = estimated_sex,
        reported_sex = reported_sex,
        sex_mismatch = sex_mismatch,
        fail_missing = fail_missing,
        fail_oor = fail_oor,
        stringsAsFactors = FALSE
    )

    # Samples to remove (missing + OOR, NOT sex mismatch)
    remove_ids <- qc_result$sample_id[qc_result$fail_missing | qc_result$fail_oor]

    cat(sprintf("\n  Summary for %s:\n", study_id))
    cat(sprintf("    Total samples: %d\n", nrow(qc_result)))
    cat(sprintf("    Fail missing rate: %d\n", sum(fail_missing)))
    cat(sprintf("    Fail out-of-range: %d\n", sum(fail_oor)))
    cat(sprintf("    Sex mismatches (flagged, not removed): %d\n", sum(sex_mismatch)))
    cat(sprintf("    Samples to remove: %d\n", length(remove_ids)))
    cat(sprintf("    Samples retained: %d\n", nrow(qc_result) - length(remove_ids)))

    return(list(
        qc_table = qc_result,
        remove_ids = remove_ids,
        sex_mismatch_ids = qc_result$sample_id[sex_mismatch]
    ))
}

# ---- Run for Swedish ----
qc_swedish <- qc_one_study(
    "GSE87571",
    file.path(FULL_ROOT, "data/raw/GSE87571_beta.rds"),
    file.path(FULL_ROOT, "data/raw/GSE87571_pheno.rds")
)

cat("\n")

# ---- Run for GENOA ----
qc_genoa <- qc_one_study(
    "GSE210255",
    file.path(FULL_ROOT, "data/raw/GSE210255_beta.rds"),
    file.path(FULL_ROOT, "data/raw/GSE210255_pheno.rds")
)

# ---- Save QC results ----
cat("\nSaving QC results...\n")

saveRDS(qc_swedish, file.path(FULL_ROOT, "data/processed/qc_swedish_results.rds"))
saveRDS(qc_genoa, file.path(FULL_ROOT, "data/processed/qc_genoa_results.rds"))

# Save removal IDs for downstream scripts
saveRDS(qc_swedish$remove_ids, file.path(FULL_ROOT, "data/processed/GSE87571_remove_ids.rds"))
saveRDS(qc_genoa$remove_ids, file.path(FULL_ROOT, "data/processed/GSE210255_remove_ids.rds"))

cat("  Saved: data/processed/qc_swedish_results.rds\n")
cat("  Saved: data/processed/qc_genoa_results.rds\n")
cat("  Saved: data/processed/GSE87571_remove_ids.rds\n")
cat("  Saved: data/processed/GSE210255_remove_ids.rds\n")

cat("\n===========================================================\n")
cat("  qc_samples.R complete.\n")
cat("===========================================================\n")
