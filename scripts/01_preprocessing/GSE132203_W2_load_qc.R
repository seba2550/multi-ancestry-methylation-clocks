##############################################################################
# WORKFLOW 2 (continued): Load beta matrix + QC for GSE132203
# File already downloaded manually and moved to data/raw/GSE132203/
# Log: logs/GSE132203_W2_betamatrix.log
##############################################################################

log_file <- "logs/GSE132203_W2_betamatrix.log"

# Overwrite any partial log from the failed download attempt
cat("", file = log_file)

log_msg <- function(...) {
  msg <- paste0(...)
  message(msg)
  cat(msg, "\n", file = log_file, append = TRUE)
}

log_msg("=== GSE132203 Workflow 2: Beta Matrix Load + QC ===")
log_msg("Started: ", Sys.time())
log_msg("")

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(stringr)
})

beta_file <- "data/raw/GSE132203/GSE132203_Geo_Submission_GTPEpic.csv.gz"
fi <- file.info(beta_file)
log_msg("Beta matrix file: ", basename(beta_file))
log_msg("File size: ", sprintf("%.1f GB", fi$size / 1e9))
log_msg("")

##############################################################################
# STEP 2: Load the beta matrix
##############################################################################
log_msg("──────────────────────────────────────────────────────────")
log_msg("STEP 2: Load the beta matrix")
log_msg("──────────────────────────────────────────────────────────")
log_msg("")

log_msg("Reading with data.table::fread (this may take several minutes)...")
load_start <- Sys.time()

dt <- data.table::fread(beta_file, header = TRUE, data.table = FALSE)

load_time <- difftime(Sys.time(), load_start, units = "mins")
log_msg(sprintf("Load time: %.1f minutes", as.numeric(load_time)))
log_msg(sprintf("Raw table dimensions: %d rows x %d cols", nrow(dt), ncol(dt)))
log_msg("")

# First column should be CpG probe IDs
log_msg("First column name: ", colnames(dt)[1])
log_msg("First 5 values of col 1: ", paste(head(dt[[1]], 5), collapse = ", "))
log_msg("")

# Convert to matrix
log_msg("Converting to matrix...")
rownames_col <- dt[[1]]
beta_GTP <- as.matrix(dt[, -1])
rownames(beta_GTP) <- rownames_col
rm(dt); gc()

log_msg(sprintf("Matrix dimensions: %d probes x %d samples", nrow(beta_GTP), ncol(beta_GTP)))
log_msg("")

# (a) Dimensions
log_msg("(a) Dimensions:")
log_msg("    Rows (CpG probes): ", nrow(beta_GTP))
log_msg("    Cols (samples):    ", ncol(beta_GTP))
log_msg("")

# (b) Value range
log_msg("(b) Value range:")
val_min <- min(beta_GTP, na.rm = TRUE)
val_max <- max(beta_GTP, na.rm = TRUE)
val_mean <- mean(beta_GTP, na.rm = TRUE)
log_msg("    Min:  ", val_min)
log_msg("    Max:  ", val_max)
log_msg("    Mean: ", round(val_mean, 4))
if (val_min < 0 || val_max > 1) {
  log_msg("    *** WARNING: Values outside 0-1 range detected! ***")
} else {
  log_msg("    ✓ Values within expected beta range [0, 1]")
}
log_msg("")

# (c) NA values
total_vals <- length(beta_GTP)
na_count <- sum(is.na(beta_GTP))
na_pct <- 100 * na_count / total_vals
log_msg("(c) Missing values:")
log_msg("    Total values: ", format(total_vals, big.mark = ","))
log_msg("    NA count:     ", format(na_count, big.mark = ","))
log_msg("    NA rate:      ", sprintf("%.4f%%", na_pct))
log_msg("")

# (d) First 5 row and column names
log_msg("(d) First 5 CpG probe IDs (row names):")
log_msg("    ", paste(head(rownames(beta_GTP), 5), collapse = ", "))
log_msg("    First 5 sample IDs (col names):")
log_msg("    ", paste(head(colnames(beta_GTP), 5), collapse = ", "))
log_msg("")

##############################################################################
# STEP 3: Confirm sample ID alignment with metadata
##############################################################################
log_msg("──────────────────────────────────────────────────────────")
log_msg("STEP 3: Confirm sample ID alignment with metadata")
log_msg("──────────────────────────────────────────────────────────")
log_msg("")

meta <- read.csv("data/raw/GSE132203/GSE132203_metadata_full.csv",
                 row.names = 1, stringsAsFactors = FALSE)

beta_ids <- colnames(beta_GTP)
meta_geo <- meta$geo_accession

log_msg("N samples in beta matrix:  ", length(beta_ids))
log_msg("N samples in metadata:     ", length(meta_geo))
log_msg("")

# Direct match on geo_accession
in_both_geo <- intersect(beta_ids, meta_geo)
log_msg("Direct match (geo_accession): ", length(in_both_geo))

# Match on rownames of meta (which are also GSM IDs)
in_both_rn <- intersect(beta_ids, rownames(meta))
log_msg("Match via meta rownames:       ", length(in_both_rn))

# Match on title
if ("title" %in% colnames(meta)) {
  in_both_title <- intersect(beta_ids, meta$title)
  log_msg("Match via meta$title:          ", length(in_both_title))
}

# Show format comparison
log_msg("")
log_msg("Beta matrix ID format (first 3): ", paste(head(beta_ids, 3), collapse = ", "))
log_msg("Metadata geo_accession (first 3): ", paste(head(meta_geo, 3), collapse = ", "))
log_msg("Metadata rownames (first 3):      ", paste(head(rownames(meta), 3), collapse = ", "))
if ("title" %in% colnames(meta)) {
  log_msg("Metadata title (first 3):         ", paste(head(meta$title, 3), collapse = ", "))
}
log_msg("")

# Determine best match
best_match <- max(length(in_both_geo), length(in_both_rn))
if (exists("in_both_title")) best_match <- max(best_match, length(in_both_title))

if (best_match == length(beta_ids)) {
  log_msg("✓ Perfect alignment achieved.")
} else if (best_match > 0) {
  log_msg("Partial alignment: ", best_match, " of ", length(beta_ids), " matched.")
  in_beta_only <- setdiff(beta_ids, meta_geo)
  in_meta_only <- setdiff(meta_geo, beta_ids)
  if (length(in_beta_only) > 0) {
    log_msg("  In beta only (first 5): ", paste(head(in_beta_only, 5), collapse = ", "))
  }
  if (length(in_meta_only) > 0) {
    log_msg("  In meta only (first 5): ", paste(head(in_meta_only, 5), collapse = ", "))
  }
} else {
  log_msg("*** NO direct matches found. Investigating ID formats... ***")
  # Try stripping X prefix
  if (all(grepl("^X", beta_ids))) {
    stripped <- sub("^X", "", beta_ids)
    in_both_stripped <- intersect(stripped, meta_geo)
    log_msg("  After stripping 'X' prefix: ", length(in_both_stripped), " matches")
  }
  # Try matching via description or other columns
  log_msg("  Beta IDs look like: ", paste(head(beta_ids, 5), collapse = ", "))
  log_msg("  Possible resolution needed by user.")
}
log_msg("")

##############################################################################
# Save summary
##############################################################################
summary_file <- "data/raw/GSE132203/GSE132203_betamatrix_summary.txt"
summary_con <- file(summary_file, "w")
writeLines(c(
  "=== GSE132203 Beta Matrix Summary ===",
  paste("Generated:", Sys.time()),
  "",
  paste("Source file:", basename(beta_file)),
  paste("File size:", sprintf("%.1f GB", fi$size / 1e9)),
  paste("Dimensions:", nrow(beta_GTP), "probes x", ncol(beta_GTP), "samples"),
  paste("Value range:", val_min, "to", val_max),
  paste("Mean beta:", round(val_mean, 4)),
  paste("NA count:", format(na_count, big.mark = ","), sprintf("(%.4f%%)", na_pct)),
  paste("First 5 CpG IDs:", paste(head(rownames(beta_GTP), 5), collapse = ", ")),
  paste("First 5 sample IDs:", paste(head(colnames(beta_GTP), 5), collapse = ", ")),
  "",
  "Metadata alignment:",
  paste("  Beta matrix samples:", length(beta_ids)),
  paste("  Metadata samples:  ", length(meta_geo)),
  paste("  Best match count:  ", best_match)
), summary_con)
close(summary_con)

log_msg("Summary saved to: ", summary_file)

log_msg("")
log_msg("──────────────────────────────────────────────────────────")
log_msg("CHECKPOINT SUMMARY")
log_msg("──────────────────────────────────────────────────────────")
log_msg("Probe count:   ", nrow(beta_GTP))
log_msg("Sample count:  ", ncol(beta_GTP))
log_msg("Value range:   ", val_min, " to ", val_max)
log_msg("NA rate:       ", sprintf("%.4f%%", na_pct))
log_msg("ID alignment:  ", best_match, " of ", length(meta_geo), " metadata samples matched")
log_msg("")
log_msg("Completed: ", Sys.time())
log_msg("=== END OF WORKFLOW 2 ===")
