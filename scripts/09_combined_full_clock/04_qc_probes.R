PROJECT_ROOT <- Sys.getenv("PROJECT_ROOT", unset = ".")  # repo root; see README
FULL_ROOT <- file.path(PROJECT_ROOT, "Aim_2_v2/two_clock_methylation")  # Combined_Full clock workspace
# ==============================================================================
# qc_probes.R — CpG quality control and intersection across platforms
# Two-Clock Methylation Aging Study — Module 02
# ==============================================================================
#
# Steps:
#   1. Compute raw probe intersection (450K ∩ EPIC)
#   2. Remove cross-reactive probes
#   3. Remove sex chromosome probes
#   4. Remove probes with SNPs near CpG site
#   5. Remove high-missingness probes (>5% NA in either study)
#   6. Save final QC-passed probe list
# ==============================================================================

library(data.table)
library(dplyr)
cat("===========================================================\n")
cat("  CpG Probe QC and Intersection\n")
cat("===========================================================\n\n")

# ---- Step 1: Compute the raw intersection ----
cat("Step 1: Computing raw probe intersection...\n")

# Load rownames only (load full matrix, extract rownames, free)
cat("  Loading Swedish beta rownames...\n")
beta_swedish <- readRDS(file.path(FULL_ROOT, "data/raw/GSE87571_beta.rds"))
probes_swedish <- rownames(beta_swedish)
rm(beta_swedish)
gc(verbose = FALSE)

cat("  Loading GENOA beta rownames...\n")
beta_genoa <- readRDS(file.path(FULL_ROOT, "data/raw/GSE210255_beta.rds"))
probes_genoa <- rownames(beta_genoa)
rm(beta_genoa)
gc(verbose = FALSE)

# Compute intersection
shared_probes <- intersect(probes_swedish, probes_genoa)
only_swedish <- setdiff(probes_swedish, probes_genoa)
only_genoa <- setdiff(probes_genoa, probes_swedish)

cat(sprintf("  Probes in GSE87571 (450K) only:     %d\n", length(only_swedish)))
cat(sprintf("  Probes in GSE210255 (EPIC) only:     %d\n", length(only_genoa)))
cat(sprintf("  Probes in both (intersection):       %d\n", length(shared_probes)))

# Save the raw intersection
saveRDS(shared_probes, file.path(FULL_ROOT, "data/processed/cpg_intersection_raw.rds"))

# Track probe counts for waterfall plot
waterfall <- data.frame(
    step = character(),
    n_probes = integer(),
    n_removed = integer(),
    stringsAsFactors = FALSE
)
waterfall <- rbind(waterfall, data.frame(
    step = "Raw 450K probes", n_probes = length(probes_swedish), n_removed = 0
))
waterfall <- rbind(waterfall, data.frame(
    step = "Raw EPIC probes", n_probes = length(probes_genoa), n_removed = 0
))
waterfall <- rbind(waterfall, data.frame(
    step = "Intersection", n_probes = length(shared_probes), n_removed = 0
))

n_before <- length(shared_probes)

# ---- Step 2: Remove cross-reactive probes ----
cat("\nStep 2: Removing cross-reactive probes...\n")

# Try downloading from sirselim GitHub blacklist
xreact_url <- "https://raw.githubusercontent.com/sirselim/illumina_array_cross-hyb_blacklist/master/cross_reactive_probes.txt"
xreact_file <- file.path(FULL_ROOT, "data/raw/cross_reactive_probes.txt")

tryCatch(
    {
        download.file(xreact_url, xreact_file, method = "auto", quiet = TRUE)
        cat("  Downloaded combined 450K+EPIC blacklist from sirselim.\n")
    },
    error = function(e) {
        cat(sprintf("  WARNING: Failed to download from sirselim: %s\n", e$message))
        cat("  Trying alternative URL...\n")
        # Fallback: try the main repo raw content
        alt_url <- "https://raw.githubusercontent.com/sirselim/illumina_array_cross-hyb_blacklist/main/cross_reactive_probes.txt"
        tryCatch(
            {
                download.file(alt_url, xreact_file, method = "auto", quiet = TRUE)
                cat("  Downloaded from alternative URL.\n")
            },
            error = function(e2) {
                cat(sprintf("  WARNING: Fallback also failed: %s\n", e2$message))
                cat("  Will skip cross-reactive probe removal.\n")
            }
        )
    }
)

if (file.exists(xreact_file)) {
    xreact_probes <- tryCatch(
        {
            # Try reading as a simple list of probe IDs (one per line)
            xr <- fread(xreact_file, header = FALSE, stringsAsFactors = FALSE)
            # The first column should contain probe IDs
            unique(xr$V1)
        },
        error = function(e) {
            # Try reading with header
            xr <- fread(xreact_file, header = TRUE, stringsAsFactors = FALSE)
            unique(xr[[1]])
        }
    )

    n_xreact_in_shared <- sum(shared_probes %in% xreact_probes)
    shared_probes <- shared_probes[!shared_probes %in% xreact_probes]
    cat(sprintf("  Cross-reactive probes in blacklist: %d\n", length(xreact_probes)))
    cat(sprintf("  Removed from intersection: %d\n", n_xreact_in_shared))
} else {
    cat("  No cross-reactive probe file found. Skipping this step.\n")
    n_xreact_in_shared <- 0
}

waterfall <- rbind(waterfall, data.frame(
    step = "After cross-reactive removal", n_probes = length(shared_probes),
    n_removed = n_before - length(shared_probes)
))
n_before <- length(shared_probes)

# ---- Step 3: Remove probes on sex chromosomes ----
cat("\nStep 3: Removing probes on sex chromosomes...\n")

library(IlluminaHumanMethylation450kanno.ilmn12.hg19)
anno <- getAnnotation(IlluminaHumanMethylation450kanno.ilmn12.hg19)

sex_probes <- rownames(anno[anno$chr %in% c("chrX", "chrY"), ])
n_sex_in_shared <- sum(shared_probes %in% sex_probes)
shared_probes <- shared_probes[!shared_probes %in% sex_probes]

cat(sprintf("  Sex chromosome probes in 450K annotation: %d\n", length(sex_probes)))
cat(sprintf("  Removed from intersection: %d\n", n_sex_in_shared))

waterfall <- rbind(waterfall, data.frame(
    step = "After sex chromosome removal", n_probes = length(shared_probes),
    n_removed = n_before - length(shared_probes)
))
n_before <- length(shared_probes)

# ---- Step 4: Remove probes with SNPs near CpG site ----
cat("\nStep 4: Removing probes with SNPs near CpG site...\n")

# Get SNP information from the annotation
snp_info <- anno[, c(
    "Probe_rs", "Probe_maf", "CpG_rs", "CpG_maf",
    "SBE_rs", "SBE_maf"
)]

# Identify probes with common SNPs (MAF > 0.05) at or near the CpG site
# CpG_maf: SNP at the CpG site itself
# SBE_maf: SNP at the single base extension
has_cpg_snp <- !is.na(snp_info$CpG_maf) & snp_info$CpG_maf > 0.05
has_sbe_snp <- !is.na(snp_info$SBE_maf) & snp_info$SBE_maf > 0.05
has_probe_snp <- !is.na(snp_info$Probe_maf) & snp_info$Probe_maf > 0.05

snp_probes <- rownames(snp_info)[has_cpg_snp | has_sbe_snp]
n_snp_in_shared <- sum(shared_probes %in% snp_probes)
shared_probes <- shared_probes[!shared_probes %in% snp_probes]

cat(sprintf("  Probes with common SNPs near CpG site: %d\n", length(snp_probes)))
cat(sprintf("  Removed from intersection: %d\n", n_snp_in_shared))

waterfall <- rbind(waterfall, data.frame(
    step = "After SNP removal", n_probes = length(shared_probes),
    n_removed = n_before - length(shared_probes)
))
n_before <- length(shared_probes)

# ---- Step 5: Remove high-missingness probes ----
cat("\nStep 5: Removing high-missingness probes (>5% NA in either study)...\n")

# Load Swedish beta and compute per-probe missingness for shared probes
cat("  Computing missingness in GSE87571...\n")
beta_swedish <- readRDS(file.path(FULL_ROOT, "data/raw/GSE87571_beta.rds"))
swedish_shared <- beta_swedish[rownames(beta_swedish) %in% shared_probes, ]
miss_swedish <- rowMeans(is.na(swedish_shared))
rm(beta_swedish, swedish_shared)
gc(verbose = FALSE)

cat("  Computing missingness in GSE210255...\n")
beta_genoa <- readRDS(file.path(FULL_ROOT, "data/raw/GSE210255_beta.rds"))
genoa_shared <- beta_genoa[rownames(beta_genoa) %in% shared_probes, ]
miss_genoa <- rowMeans(is.na(genoa_shared))
rm(beta_genoa, genoa_shared)
gc(verbose = FALSE)

# Align missingness vectors to the same probe order
miss_threshold <- 0.05
high_miss_probes <- union(
    names(miss_swedish[miss_swedish > miss_threshold]),
    names(miss_genoa[miss_genoa > miss_threshold])
)

n_miss_removed <- sum(shared_probes %in% high_miss_probes)
shared_probes <- shared_probes[!shared_probes %in% high_miss_probes]

cat(sprintf(
    "  Probes with >5%% missingness in Swedish: %d\n",
    sum(miss_swedish > miss_threshold)
))
cat(sprintf(
    "  Probes with >5%% missingness in GENOA: %d\n",
    sum(miss_genoa > miss_threshold)
))
cat(sprintf("  Union removed from intersection: %d\n", n_miss_removed))

waterfall <- rbind(waterfall, data.frame(
    step = "After missingness removal", n_probes = length(shared_probes),
    n_removed = n_before - length(shared_probes)
))

# ---- Step 6: Save final QC-passed probe list ----
cat("\nStep 6: Saving final QC-passed probe list...\n")

saveRDS(shared_probes, file.path(FULL_ROOT, "data/processed/cpg_intersection_qc.rds"))
saveRDS(waterfall, file.path(FULL_ROOT, "data/processed/probe_filter_waterfall.rds"))

cat(sprintf("\n  *** Final QC-passed shared CpGs: %d ***\n\n", length(shared_probes)))

# Print waterfall summary
cat("  Probe filtering waterfall:\n")
cat("  -----------------------------------------------\n")
for (i in seq_len(nrow(waterfall))) {
    cat(sprintf("  %-35s %6d", waterfall$step[i], waterfall$n_probes[i]))
    if (waterfall$n_removed[i] > 0) {
        cat(sprintf("  (-%d)", waterfall$n_removed[i]))
    }
    cat("\n")
}
cat("  -----------------------------------------------\n")

cat("\n===========================================================\n")
cat("  qc_probes.R complete.\n")
cat("===========================================================\n")
