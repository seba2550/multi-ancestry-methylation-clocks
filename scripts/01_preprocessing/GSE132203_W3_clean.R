##############################################################################
# WORKFLOW 3: Clean beta matrix for GSE132203
# - Drop interleaved Detection PVal columns
# - Map Sentrix IDs → GSM IDs via metadata$title
# - Save clean beta matrix + aligned metadata
# Log: logs/GSE132203_W3_clean.log
##############################################################################

log_file <- "logs/GSE132203_W3_clean.log"
cat("", file = log_file)

log_msg <- function(...) {
  msg <- paste0(...)
  message(msg)
  cat(msg, "\n", file = log_file, append = TRUE)
}

log_msg("=== GSE132203 Workflow 3: Clean Beta Matrix ===")
log_msg("Started: ", Sys.time())
log_msg("")

suppressPackageStartupMessages({
  library(data.table)
})

##############################################################################
# STEP 1: Load raw beta matrix
##############################################################################
log_msg("──────────────────────────────────────────────────────────")
log_msg("STEP 1: Load raw beta matrix")
log_msg("──────────────────────────────────────────────────────────")
log_msg("")

beta_file <- "data/raw/GSE132203/GSE132203_Geo_Submission_GTPEpic.csv.gz"
log_msg("Reading: ", basename(beta_file))

load_start <- Sys.time()
dt <- data.table::fread(beta_file, header = TRUE, data.table = FALSE)
load_time <- difftime(Sys.time(), load_start, units = "mins")
log_msg(sprintf("Load time: %.1f minutes", as.numeric(load_time)))
log_msg(sprintf("Raw dimensions: %d rows x %d cols", nrow(dt), ncol(dt)))
log_msg("")

# Extract CpG IDs from first column, then drop it
cpg_ids <- dt[[1]]
dt <- dt[, -1]

##############################################################################
# STEP 2: Drop Detection PVal columns
##############################################################################
log_msg("──────────────────────────────────────────────────────────")
log_msg("STEP 2: Drop Detection PVal columns")
log_msg("──────────────────────────────────────────────────────────")
log_msg("")

all_cols <- colnames(dt)
pval_cols <- grepl("^Detection PVal", all_cols, ignore.case = TRUE)
n_pval <- sum(pval_cols)
n_beta <- sum(!pval_cols)

log_msg("Total columns:         ", length(all_cols))
log_msg("Detection PVal columns: ", n_pval)
log_msg("Beta value columns:     ", n_beta)
log_msg("")

# Keep only beta columns
dt_clean <- dt[, !pval_cols]
rm(dt); gc()

beta_GTP <- as.matrix(dt_clean)
rownames(beta_GTP) <- cpg_ids
rm(dt_clean); gc()

log_msg("Clean matrix dimensions: ", nrow(beta_GTP), " probes x ", ncol(beta_GTP), " samples")
log_msg("")

##############################################################################
# STEP 3: Map Sentrix IDs to GSM IDs
##############################################################################
log_msg("──────────────────────────────────────────────────────────")
log_msg("STEP 3: Map Sentrix IDs to GSM IDs via metadata")
log_msg("──────────────────────────────────────────────────────────")
log_msg("")

meta <- read.csv("data/raw/GSE132203/GSE132203_metadata_full.csv",
                 row.names = 1, stringsAsFactors = FALSE)

# Build mapping: title (Sentrix ID) → geo_accession (GSM ID)
id_map <- setNames(meta$geo_accession, meta$title)

beta_sentrix <- colnames(beta_GTP)
matched <- beta_sentrix %in% names(id_map)
log_msg("Samples matched to metadata: ", sum(matched), " / ", length(beta_sentrix))

if (!all(matched)) {
  unmatched <- beta_sentrix[!matched]
  log_msg("*** WARNING: Unmatched sample IDs: ", paste(head(unmatched, 10), collapse = ", "))
  log_msg("Keeping only matched samples.")
  beta_GTP <- beta_GTP[, matched]
  beta_sentrix <- colnames(beta_GTP)
}

# Rename columns to GSM IDs
colnames(beta_GTP) <- id_map[beta_sentrix]
log_msg("Columns renamed to GSM IDs.")
log_msg("First 5 col names: ", paste(head(colnames(beta_GTP), 5), collapse = ", "))
log_msg("")

# Align metadata rows to match beta matrix column order
meta_clean <- meta[colnames(beta_GTP), ]
log_msg("Metadata aligned: ", nrow(meta_clean), " samples")
log_msg("")

##############################################################################
# STEP 4: Quick QC on clean matrix
##############################################################################
log_msg("──────────────────────────────────────────────────────────")
log_msg("STEP 4: Quick QC on clean matrix")
log_msg("──────────────────────────────────────────────────────────")
log_msg("")

log_msg("Dimensions: ", nrow(beta_GTP), " probes x ", ncol(beta_GTP), " samples")
log_msg("Value range: ", min(beta_GTP, na.rm = TRUE), " to ", max(beta_GTP, na.rm = TRUE))
log_msg("Mean beta: ", round(mean(beta_GTP, na.rm = TRUE), 4))

na_count <- sum(is.na(beta_GTP))
na_pct <- 100 * na_count / length(beta_GTP)
log_msg("NA count: ", format(na_count, big.mark = ","), sprintf(" (%.4f%%)", na_pct))
log_msg("")

# Age and sex summary
log_msg("Age range: ", min(as.numeric(meta_clean$`age:ch1`), na.rm = TRUE),
        " - ", max(as.numeric(meta_clean$`age:ch1`), na.rm = TRUE))
log_msg("Sex distribution: ")
sex_tab <- table(meta_clean$`gender:ch1`, useNA = "ifany")
for (s in names(sex_tab)) {
  log_msg("  ", s, ": ", sex_tab[s])
}
log_msg("Race distribution: ")
race_tab <- table(meta_clean$`race:ch1`, useNA = "ifany")
for (r in names(race_tab)) {
  log_msg("  ", r, ": ", race_tab[r])
}
log_msg("")

##############################################################################
# STEP 5: Save clean outputs
##############################################################################
log_msg("──────────────────────────────────────────────────────────")
log_msg("STEP 5: Save clean outputs")
log_msg("──────────────────────────────────────────────────────────")
log_msg("")

out_dir <- "data/processed/GSE132203/"

# Save beta matrix as RDS (much more efficient than CSV for large matrices)
rds_path <- file.path(out_dir, "beta_GSE132203_clean.rds")
log_msg("Saving beta matrix as RDS...")
saveRDS(beta_GTP, rds_path)
rds_size <- file.info(rds_path)$size / 1e9
log_msg(sprintf("Saved: %s (%.2f GB)", basename(rds_path), rds_size))

# Save clean metadata
meta_path <- file.path(out_dir, "GSE132203_metadata_clean.csv")
write.csv(meta_clean, meta_path, row.names = TRUE)
log_msg("Saved: ", basename(meta_path))
log_msg("")

log_msg("──────────────────────────────────────────────────────────")
log_msg("SUMMARY")
log_msg("──────────────────────────────────────────────────────────")
log_msg("Clean beta matrix: ", nrow(beta_GTP), " probes x ", ncol(beta_GTP), " samples")
log_msg("All samples treated as African American (cohort by design)")
log_msg("Output files:")
log_msg("  ", rds_path)
log_msg("  ", meta_path)
log_msg("")
log_msg("Completed: ", Sys.time())
log_msg("=== END OF WORKFLOW 3 ===")
