##############################################################################
# WORKFLOW 4: GENOA DISCOVERY + COMPATIBILITY AUDIT
# Target Study: GSE132203 (GTP) and GSE210255 (GENOA EPIC)
# Log: logs/GSE132203_W4_audit.log
##############################################################################

log_file <- "logs/GSE132203_W4_audit.log"
cat("", file = log_file)

log_msg <- function(...) {
  msg <- paste0(...)
  message(msg)
  cat(msg, "\n", file = log_file, append = TRUE)
}

log_msg("=== GSE132203 Workflow 4: GENOA Discovery + Compatibility Audit ===")
log_msg("Started: ", Sys.time())
log_msg("")

suppressPackageStartupMessages({
  library(data.table)
  library(GEOquery)
  library(dplyr)
})

##############################################################################
# STEP 1: Locate GENOA files
##############################################################################
log_msg("──────────────────────────────────────────────────────────")
log_msg("STEP 1: Locate GENOA files via existing project scripts")
log_msg("──────────────────────────────────────────────────────────")
log_msg("")

# The user prompt mentions GSE157131 as GENOA, but workspace analysis shows
# GSE157131 is a South Asian dataset, while GENOA is GSE210255 (EPIC) and GSE210254 (450K).
# We will use the explicitly labeled GENOA EPIC files found in the workspace.

genoa_epic_beta_path <- "Aim_1/AA_GENOA_Methylation_Data/GSE210255_Beta_value_EPIC.txt"
genoa_epic_meta_path <- "Aim_1/AA_GENOA_Methylation_Data/GSE210255_series_matrix.txt"
genoa_450k_beta_path <- "Aim_1/AA_GENOA_Methylation_Data/GSE210254_Beta_value_450K.txt"

log_msg("Found multiple GENOA versions:")
log_msg("  [1] ", genoa_epic_beta_path, " (EPIC)")
log_msg("  [2] ", genoa_450k_beta_path, " (450K)")
log_msg("")
log_msg("As per instructions to use the EPIC version, proceeding with GSE210255.")
log_msg("")

##############################################################################
# STEP 2: Load GENOA EPIC data
##############################################################################
log_msg("──────────────────────────────────────────────────────────")
log_msg("STEP 2: Load GENOA EPIC data")
log_msg("──────────────────────────────────────────────────────────")
log_msg("")

log_msg("Loading GENOA metadata...")
genoa_gse <- getGEO(filename = genoa_epic_meta_path, GSEMatrix = TRUE)
meta_GENOA <- pData(genoa_gse)
log_msg("GENOA metadata loaded: ", nrow(meta_GENOA), " samples x ", ncol(meta_GENOA), " columns")
log_msg("")

log_msg("Loading GENOA beta matrix (this is a 21GB file and will take a while)...")
load_start <- Sys.time()
beta_GENOA_dt <- data.table::fread(genoa_epic_beta_path, header = TRUE, sep = " ", data.table = FALSE)
load_time <- difftime(Sys.time(), load_start, units = "mins")

log_msg(sprintf("Load time: %.1f minutes", as.numeric(load_time)))
log_msg(sprintf("GENOA Raw dimensions: %d rows x %d cols", nrow(beta_GENOA_dt), ncol(beta_GENOA_dt)))
log_msg("First column name: ", colnames(beta_GENOA_dt)[1])

cpg_genoa <- beta_GENOA_dt[[1]]
# Avoid allocating a full matrix if we just need column names and rownames for the audit, 
# but the prompt says "Load the GENOA beta matrix and metadata... Report dimensions".
# We have dimensions. For memory safety, we'll just keep the dt.
genoa_samples <- colnames(beta_GENOA_dt)[-1]

if(nrow(beta_GENOA_dt) < 500000) {
  log_msg("*** ERROR: Probe count is ~450K. Wrong version loaded! ***")
  stop("Wrong version loaded.")
} else {
  log_msg("GENOA probe count is consistent with EPIC (~866K).")
}
log_msg("")

##############################################################################
# STEP 3: Probe compatibility audit (EPIC vs. EPIC)
##############################################################################
log_msg("──────────────────────────────────────────────────────────")
log_msg("STEP 3: Probe compatibility audit (EPIC vs. EPIC)")
log_msg("──────────────────────────────────────────────────────────")
log_msg("")

log_msg("Loading GTP confirmed beta matrix...")
beta_GTP <- readRDS("data/processed/GSE132203/beta_GSE132203_clean.rds")
probes_GTP <- rownames(beta_GTP)
probes_GENOA <- cpg_genoa

shared <- intersect(probes_GTP, probes_GENOA)

log_msg("N probes in GTP:    ", length(probes_GTP))
log_msg("N probes in GENOA:  ", length(probes_GENOA))
log_msg("N shared probes:    ", length(shared))
log_msg("N unique to GTP:    ", length(setdiff(probes_GTP, probes_GENOA)))
log_msg("N unique to GENOA:  ", length(setdiff(probes_GENOA, probes_GTP)))
log_msg("")

if(length(shared) < 700000) {
  log_msg("*** FLAG: Shared probe count is unexpectedly low (< 700K). ***")
} else {
  log_msg("Shared probe count is high and consistent with full EPIC arrays.")
}
log_msg("")

##############################################################################
# STEP 4: Sample overlap check
##############################################################################
log_msg("──────────────────────────────────────────────────────────")
log_msg("STEP 4: Sample overlap check")
log_msg("──────────────────────────────────────────────────────────")
log_msg("")

meta_GTP <- read.csv("data/processed/GSE132203/GSE132203_metadata_clean.csv", row.names = 1, stringsAsFactors = FALSE)
gtp_samples <- rownames(meta_GTP)
genoa_samples_meta <- rownames(meta_GENOA)

overlap <- intersect(gtp_samples, genoa_samples_meta)
log_msg("Sample overlap between GTP and GENOA: ", length(overlap))
if(length(overlap) > 0) {
  log_msg("*** ERROR: Sample overlap detected! ***")
  log_msg("Overlapping IDs: ", paste(head(overlap), collapse = ", "))
} else {
  log_msg("✓ No sample overlap detected (expected).")
}
log_msg("")

##############################################################################
# STEP 5: Metadata column audit
##############################################################################
log_msg("──────────────────────────────────────────────────────────")
log_msg("STEP 5: Metadata column audit")
log_msg("──────────────────────────────────────────────────────────")
log_msg("")

cols_GTP <- colnames(meta_GTP)
cols_GENOA <- colnames(meta_GENOA)

shared_cols <- intersect(cols_GTP, cols_GENOA)
unique_GTP <- setdiff(cols_GTP, cols_GENOA)
unique_GENOA <- setdiff(cols_GENOA, cols_GTP)

log_msg("Columns present in both (", length(shared_cols), "):")
log_msg("  ", paste(shared_cols, collapse = ", "))
log_msg("")
log_msg("Columns unique to GTP (first 20 of ", length(unique_GTP), "):")
log_msg("  ", paste(head(unique_GTP, 20), collapse = ", "))
log_msg("")
log_msg("Columns unique to GENOA (first 20 of ", length(unique_GENOA), "):")
log_msg("  ", paste(head(unique_GENOA, 20), collapse = ", "))
log_msg("")

# Check key clock training variables
check_var <- function(var_name, regex, cols) {
  matches <- cols[grepl(regex, cols, ignore.case = TRUE)]
  if(length(matches) > 0) {
    return(paste("Found:", paste(matches, collapse = ", ")))
  } else {
    return("MISSING")
  }
}

log_msg("Key Variable Audit:")
log_msg("  [GTP]")
log_msg("    Age:      ", check_var("Age", "age", cols_GTP))
log_msg("    Sex:      ", check_var("Sex", "sex|gender", cols_GTP))
log_msg("    Ancestry: ", check_var("Ancestry", "race|ancestry|ethnicity", cols_GTP))
log_msg("    Platform: ", check_var("Platform", "platform", cols_GTP))
log_msg("  [GENOA]")
log_msg("    Age:      ", check_var("Age", "age", cols_GENOA))
log_msg("    Sex:      ", check_var("Sex", "sex|gender", cols_GENOA))
log_msg("    Ancestry: ", check_var("Ancestry", "race|ancestry|ethnicity", cols_GENOA))
log_msg("    Platform: ", check_var("Platform", "platform", cols_GENOA))
log_msg("")

##############################################################################
# Save findings
##############################################################################
out_dir <- "data/processed/combined_AA_GENOA/"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
audit_file <- file.path(out_dir, "compatibility_audit_GTP_GENOA.txt")

sink(audit_file)
cat("=== Compatibility Audit: GTP (GSE132203) vs GENOA (GSE210255) ===\n")
cat("Generated:", as.character(Sys.time()), "\n\n")

cat("[1] File Paths & Versions\n")
cat("    GTP Beta: data/processed/GSE132203/beta_GSE132203_clean.rds\n")
cat("    GENOA Beta:", genoa_epic_beta_path, "\n")
cat("    -> Both are EPIC arrays.\n\n")

cat("[2] Probe Compatibility\n")
cat("    GTP Probes:   ", length(probes_GTP), "\n")
cat("    GENOA Probes: ", length(probes_GENOA), "\n")
cat("    Shared:       ", length(shared), "\n\n")

cat("[3] Sample Overlap\n")
cat("    Overlapping samples: ", length(overlap), "\n\n")

cat("[4] Key Metadata Variables\n")
cat("    GTP:\n")
cat("      Age:      ", check_var("Age", "age", cols_GTP), "\n")
cat("      Sex:      ", check_var("Sex", "sex|gender", cols_GTP), "\n")
cat("      Ancestry: ", check_var("Ancestry", "race|ancestry|ethnicity", cols_GTP), "\n")
cat("    GENOA:\n")
cat("      Age:      ", check_var("Age", "age", cols_GENOA), "\n")
cat("      Sex:      ", check_var("Sex", "sex|gender", cols_GENOA), "\n")
cat("      Ancestry: ", check_var("Ancestry", "race|ancestry|ethnicity", cols_GENOA), "\n\n")
sink()

log_msg("Audit saved to: ", audit_file)
log_msg("")
log_msg("=== END OF WORKFLOW 4 ===")
