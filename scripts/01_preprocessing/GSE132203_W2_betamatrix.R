##############################################################################
# WORKFLOW 2: Beta Matrix Download + QC for GSE132203
# Target Study: Grady Trauma Project (EPIC, GPL21145)
# Log: logs/GSE132203_W2_betamatrix.log
##############################################################################

# ---- Open log file ----
log_file <- "logs/GSE132203_W2_betamatrix.log"
sink(log_file, split = TRUE)
cat("=== GSE132203 Workflow 2: Beta Matrix Download + QC ===\n")
cat("Started:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n\n")

suppressPackageStartupMessages({
  library(GEOquery)
  library(data.table)
  library(dplyr)
  library(stringr)
})

##############################################################################
# STEP 1: Download supplementary files
##############################################################################
cat("──────────────────────────────────────────────────────────\n")
cat("STEP 1: Download supplementary files\n")
cat("──────────────────────────────────────────────────────────\n\n")

supp_dir <- "data/raw/GSE132203/"

# Check what's already downloaded
existing <- list.files(supp_dir, pattern = "\\.(gz|txt|csv|rds|RData)$",
                       ignore.case = TRUE, full.names = TRUE)
if (length(existing) > 0) {
  cat("Files already present in", supp_dir, ":\n")
  for (f in existing) {
    fi <- file.info(f)
    cat(sprintf("  %s  (%.1f MB)\n", basename(f), fi$size / 1e6))
  }
  cat("\n")
}

cat("Downloading supplementary files from GEO...\n")
supp_files <- getGEOSuppFiles("GSE132203",
                               makeDirectory = FALSE,
                               baseDir = supp_dir)

cat("\nDownloaded files:\n")
print(supp_files)
cat("\n")

# List all files now present
all_files <- list.files(supp_dir, full.names = TRUE, recursive = FALSE)
cat("All files in", supp_dir, ":\n")
for (f in all_files) {
  fi <- file.info(f)
  cat(sprintf("  %-60s  %.1f MB\n", basename(f), fi$size / 1e6))
}
cat("\n")

# Identify beta matrix candidates
beta_patterns <- c("beta", "methylation", "matrix")
candidates <- all_files[grepl(paste(beta_patterns, collapse = "|"),
                              basename(all_files), ignore.case = TRUE)]

# Also consider any large .txt.gz or .csv.gz files as potential beta matrices
large_files <- all_files[file.info(all_files)$size > 50e6]
candidates <- unique(c(candidates, large_files))
# Remove metadata/csv files we created ourselves
candidates <- candidates[!grepl("metadata_full|metadata_inspection|_summary",
                                basename(candidates))]

cat("Beta matrix candidates:\n")
if (length(candidates) == 0) {
  cat("  NO beta matrix candidates found!\n")
  cat("  Listing all supplementary files for manual identification:\n")
  for (f in all_files) {
    cat("    -", basename(f), "\n")
  }
  sink()
  stop("No beta matrix file identified. User review needed.")
}

for (f in candidates) {
  fi <- file.info(f)
  cat(sprintf("  %s  (%.1f MB)\n", basename(f), fi$size / 1e6))
}
cat("\n")

if (length(candidates) > 1) {
  cat("*** MULTIPLE candidates found. Listing for review: ***\n")
  for (i in seq_along(candidates)) {
    cat(sprintf("  [%d] %s\n", i, basename(candidates[i])))
  }
  cat("\nUsing the largest file as the primary beta matrix.\n")
  sizes <- file.info(candidates)$size
  beta_file <- candidates[which.max(sizes)]
} else {
  beta_file <- candidates[1]
}

cat("Selected beta matrix file:", basename(beta_file), "\n\n")

##############################################################################
# STEP 2: Load the beta matrix
##############################################################################
cat("──────────────────────────────────────────────────────────\n")
cat("STEP 2: Load the beta matrix\n")
cat("──────────────────────────────────────────────────────────\n\n")

ext <- tolower(tools::file_ext(beta_file))
# Handle double extensions like .txt.gz
bn <- basename(beta_file)

cat("File:", bn, "\n")
cat("Loading...\n")

load_start <- Sys.time()

if (grepl("\\.rds$", bn, ignore.case = TRUE)) {
  cat("Format: RDS\n")
  beta_GTP <- readRDS(beta_file)

} else if (grepl("\\.RData$|\\.rda$", bn, ignore.case = TRUE)) {
  cat("Format: RData\n")
  env <- new.env()
  load(beta_file, envir = env)
  obj_names <- ls(env)
  cat("Objects in RData:", paste(obj_names, collapse = ", "), "\n")
  # Take the largest matrix-like object
  for (on in obj_names) {
    obj <- get(on, envir = env)
    if (is.matrix(obj) || is.data.frame(obj)) {
      cat("Using object:", on, "with dimensions", nrow(obj), "x", ncol(obj), "\n")
      beta_GTP <- as.matrix(obj)
      break
    }
  }

} else if (grepl("\\.(txt|csv|tsv)", bn, ignore.case = TRUE)) {
  cat("Format: delimited text (possibly gzipped)\n")
  dt <- data.table::fread(beta_file, header = TRUE, data.table = FALSE)
  cat("Raw table dimensions:", nrow(dt), "x", ncol(dt), "\n")
  # First column should be CpG probe IDs
  cat("First column name:", colnames(dt)[1], "\n")
  cat("First few values of col 1:", paste(head(dt[[1]], 3), collapse = ", "), "\n")
  rownames_col <- dt[[1]]
  beta_GTP <- as.matrix(dt[, -1])
  rownames(beta_GTP) <- rownames_col

} else {
  # Try fread as a catch-all for .gz files
  cat("Format: attempting fread on", bn, "\n")
  dt <- data.table::fread(beta_file, header = TRUE, data.table = FALSE)
  cat("Raw table dimensions:", nrow(dt), "x", ncol(dt), "\n")
  cat("First column name:", colnames(dt)[1], "\n")
  cat("First few values of col 1:", paste(head(dt[[1]], 3), collapse = ", "), "\n")
  rownames_col <- dt[[1]]
  beta_GTP <- as.matrix(dt[, -1])
  rownames(beta_GTP) <- rownames_col
}

load_time <- difftime(Sys.time(), load_start, units = "mins")
cat(sprintf("Load time: %.1f minutes\n\n", as.numeric(load_time)))

# Ensure numeric
if (!is.numeric(beta_GTP)) {
  cat("Converting to numeric matrix...\n")
  beta_GTP <- apply(beta_GTP, 2, as.numeric)
}

# (a) Dimensions
cat("(a) Dimensions:\n")
cat("    Rows (CpG probes):", nrow(beta_GTP), "\n")
cat("    Cols (samples):   ", ncol(beta_GTP), "\n\n")

# (b) Value range
cat("(b) Value range:\n")
val_min <- min(beta_GTP, na.rm = TRUE)
val_max <- max(beta_GTP, na.rm = TRUE)
val_mean <- mean(beta_GTP, na.rm = TRUE)
cat("    Min: ", val_min, "\n")
cat("    Max: ", val_max, "\n")
cat("    Mean:", round(val_mean, 4), "\n")
if (val_min < 0 || val_max > 1) {
  cat("    *** WARNING: Values outside 0-1 range detected! ***\n")
  cat("    This may indicate M-values or unnormalized data.\n")
} else {
  cat("    ✓ Values are within expected beta range [0, 1]\n")
}
cat("\n")

# (c) NA values
total_vals <- length(beta_GTP)
na_count <- sum(is.na(beta_GTP))
na_pct <- 100 * na_count / total_vals
cat("(c) Missing values:\n")
cat("    Total values:", format(total_vals, big.mark = ","), "\n")
cat("    NA count:    ", format(na_count, big.mark = ","), "\n")
cat("    NA rate:     ", sprintf("%.4f%%", na_pct), "\n\n")

# (d) First 5 row and column names
cat("(d) First 5 CpG probe IDs (row names):\n")
cat("   ", paste(head(rownames(beta_GTP), 5), collapse = ", "), "\n")
cat("    First 5 sample IDs (col names):\n")
cat("   ", paste(head(colnames(beta_GTP), 5), collapse = ", "), "\n\n")

##############################################################################
# STEP 3: Confirm sample ID alignment with metadata
##############################################################################
cat("──────────────────────────────────────────────────────────\n")
cat("STEP 3: Confirm sample ID alignment with metadata\n")
cat("──────────────────────────────────────────────────────────\n\n")

meta <- read.csv("data/raw/GSE132203/GSE132203_metadata_full.csv",
                 row.names = 1, stringsAsFactors = FALSE)

beta_ids <- colnames(beta_GTP)
meta_ids <- meta$geo_accession

cat("N samples in beta matrix: ", length(beta_ids), "\n")
cat("N samples in metadata:    ", length(meta_ids), "\n")

# Direct match
in_both <- intersect(beta_ids, meta_ids)
cat("N in BOTH (direct match): ", length(in_both), "\n\n")

if (length(in_both) == length(beta_ids) && length(in_both) == length(meta_ids)) {
  cat("✓ Perfect alignment: all sample IDs match between beta matrix and metadata.\n\n")
} else {
  # Show discrepancies
  in_beta_only <- setdiff(beta_ids, meta_ids)
  in_meta_only <- setdiff(meta_ids, beta_ids)

  if (length(in_beta_only) > 0) {
    cat("IDs in beta matrix ONLY (", length(in_beta_only), "):\n")
    cat("  ", paste(head(in_beta_only, 10), collapse = ", "), "\n")
  }
  if (length(in_meta_only) > 0) {
    cat("IDs in metadata ONLY (", length(in_meta_only), "):\n")
    cat("  ", paste(head(in_meta_only, 10), collapse = ", "), "\n")
  }

  # Try alternate ID columns
  cat("\nAttempting alternate ID matching...\n")
  # Check if beta IDs match rownames of meta
  in_both_rn <- intersect(beta_ids, rownames(meta))
  cat("Match with meta rownames:", length(in_both_rn), "\n")

  # Check title column
  if ("title" %in% colnames(meta)) {
    in_both_title <- intersect(beta_ids, meta$title)
    cat("Match with meta$title:  ", length(in_both_title), "\n")
  }

  # Check if beta IDs are GSM IDs embedded differently
  cat("\nSample beta matrix IDs format: ", paste(head(beta_ids, 3), collapse = ", "), "\n")
  cat("Sample metadata IDs format:   ", paste(head(meta_ids, 3), collapse = ", "), "\n")

  # Try stripping "X" prefix that R sometimes adds
  if (all(grepl("^X", beta_ids))) {
    stripped <- sub("^X", "", beta_ids)
    in_both_stripped <- intersect(stripped, meta_ids)
    cat("Match after stripping 'X' prefix:", length(in_both_stripped), "\n")
  }
  cat("\n")
}

##############################################################################
# Save summary
##############################################################################
summary_file <- "data/raw/GSE132203/GSE132203_betamatrix_summary.txt"
sink()
sink(summary_file, split = FALSE)

cat("=== GSE132203 Beta Matrix Summary ===\n")
cat("Generated:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n\n")
cat("Source file:", basename(beta_file), "\n")
cat("Dimensions:", nrow(beta_GTP), "probes x", ncol(beta_GTP), "samples\n")
cat("Value range:", val_min, "to", val_max, "\n")
cat("Mean beta:", round(val_mean, 4), "\n")
cat("NA count:", format(na_count, big.mark = ","), 
    sprintf("(%.4f%%)", na_pct), "\n")
cat("First 5 CpG IDs:", paste(head(rownames(beta_GTP), 5), collapse = ", "), "\n")
cat("First 5 sample IDs:", paste(head(colnames(beta_GTP), 5), collapse = ", "), "\n\n")
cat("Metadata alignment:\n")
cat("  Beta matrix samples:", length(beta_ids), "\n")
cat("  Metadata samples:   ", length(meta_ids), "\n")
cat("  Matched:            ", length(in_both), "\n")

sink()

# Reopen main log to finalize
sink(log_file, append = TRUE, split = TRUE)

cat("\nSummary saved to:", summary_file, "\n")

cat("\n──────────────────────────────────────────────────────────\n")
cat("CHECKPOINT SUMMARY\n")
cat("──────────────────────────────────────────────────────────\n")
cat("Probe count:      ", nrow(beta_GTP), "\n")
cat("Sample count:     ", ncol(beta_GTP), "\n")
cat("Value range:      ", val_min, "to", val_max, "\n")
cat("NA rate:          ", sprintf("%.4f%%", na_pct), "\n")
cat("ID alignment:     ", length(in_both), "of", length(meta_ids), "metadata samples matched\n")
cat("\nCompleted:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n")
cat("=== END OF WORKFLOW 2 ===\n")
sink()

cat("\nWorkflow 2 complete. Log saved to:", log_file, "\n")
