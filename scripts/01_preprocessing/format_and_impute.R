# Runs inside the GSE55763 workspace (relative data/ paths)
setwd(file.path(Sys.getenv("PROJECT_ROOT", unset = "."), "Aim_2_v2/two_clock_methylation"))
library(data.table)
library(dplyr)

cat("Starting formatting and imputation pipeline for GSE147740 and GSE55763...\n")

gses <- c("GSE147740", "GSE55763")

matrix_files <- list(
  "GSE147740" = "GSE147740_beta_QN_normalisation.txt.gz",
  "GSE55763"  = "GSE55763_normalized_betas.txt.gz"
)

for (gse in gses) {
  cat(sprintf("\n=== Processing %s ===\n", gse))
  
  data_dir <- file.path("data/external", gse)
  sample_sheet_path <- file.path(data_dir, "sample_sheet.csv")
  matrix_path <- file.path(data_dir, matrix_files[[gse]])
  mapping_path <- file.path(data_dir, "id_mapping.csv")
  
  if (!file.exists(sample_sheet_path)) {
    cat("Warning: sample_sheet.csv not found for", gse, "\n")
    next
  }
  if (!file.exists(matrix_path)) {
    cat("Warning: matrix file not found for", gse, "\n")
    next
  }
  
  meta <- fread(sample_sheet_path)
  
  cat("Reading header to determine columns to keep...\n")
  con <- gzfile(matrix_path, "rt")
  header_line <- readLines(con, n = 1)
  close(con)
  
  col_names <- strsplit(header_line, "\t")[[1]]
  # Clean up quotes
  col_names <- gsub("\"", "", col_names)
  
  # For GSE147740, the header might have 1134 items but data has 1135
  # So col_names length might be 1 less than total columns.
  # We can handle this by dynamically dropping.
  if (gse == "GSE55763") {
    # It has interleaved "Detection Pval"
    cols_to_keep_idx <- grep("Detection Pval|Detection", col_names, invert=TRUE, ignore.case=TRUE)
    cat(sprintf("  Keeping %d columns out of %d based on header.\n", length(cols_to_keep_idx), length(col_names)))
    
    cat("Loading beta matrix into memory...\n")
    beta_data <- fread(matrix_path, select=cols_to_keep_idx, fill=TRUE)
  } else {
    cat("Loading beta matrix into memory...\n")
    beta_data <- fread(matrix_path, fill=TRUE)
  }
  
  # Remove single-line footers if they got read as a row
  if (is.na(beta_data[[1]][nrow(beta_data)])) {
    beta_data <- beta_data[-nrow(beta_data)]
  }
  
  cpg_colname <- colnames(beta_data)[1]
  cpgs <- beta_data[[cpg_colname]]
  beta_data[, (cpg_colname) := NULL]
  
  # FIX: Handle off-by-one column name shift for R-style matrix exports.
  # When the raw file header has N sample IDs but data rows have N+1 fields
  # (because the first field is the row name with no header placeholder), fread
  # assigns header_id[1] as the name of the CpG column. After removing that
  # column, the remaining data columns are named header_id[2:N] + "V(N+1)",
  # but they actually contain data for samples header_id[1:N]. We detect this
  # by reading the true header and reassigning correct column names.
  true_header <- strsplit(header_line, "\\s+")[[1]]
  true_header <- gsub("\"", "", true_header)
  true_header <- true_header[true_header != ""]
  
  if (ncol(beta_data) == length(true_header)) {
    cat(sprintf("  Correcting column names: header has %d IDs, data has %d cols (off-by-one detected).\n",
                length(true_header), ncol(beta_data)))
    setnames(beta_data, true_header)
  }
  
  valid_cpgs <- grepl("^cg|^ch|^rs", cpgs)
  if (!all(valid_cpgs)) {
    cat(sprintf("  Dropping %d rows that are not standard CpGs.\n", sum(!valid_cpgs)))
    beta_data <- beta_data[valid_cpgs, ]
    cpgs <- cpgs[valid_cpgs]
  }
  
  cat("Converting to matrix and transposing...\n")
  mat <- t(as.matrix(beta_data))
  colnames(mat) <- cpgs
  rm(beta_data)
  gc()
  
  cat("Aligning with metadata...\n")
  sample_ids <- rownames(mat)
  
  common_samples <- intersect(meta$sample_id, sample_ids)
  
  if (length(common_samples) == 0 && file.exists(mapping_path)) {
    cat("  Using id_mapping.csv to align Sentrix IDs to GSM IDs...\n")
    id_map <- fread(mapping_path)
    
    mapped_idx <- match(sample_ids, id_map$sentrix_id)
    mapped_gsms <- id_map$sample_id[mapped_idx]
    
    rownames(mat)[!is.na(mapped_gsms)] <- mapped_gsms[!is.na(mapped_gsms)]
    sample_ids <- rownames(mat)
    
    common_samples <- intersect(meta$sample_id, sample_ids)
  }
  
  if (length(common_samples) == 0 && nrow(mat) == nrow(meta)) {
    cat("Warning: No matching sample IDs found. Assuming exact order mapping.\n")
    rownames(mat) <- meta$sample_id
    common_samples <- meta$sample_id
  } else if (length(common_samples) == 0) {
    cat("Warning: No matching sample IDs found and dimensions do not match. Skipping...\n")
    next
  }
  
  cat(sprintf("Matched %d / %d samples from metadata.\n", length(common_samples), nrow(meta)))
  
  meta_aligned <- meta[match(common_samples, meta$sample_id), ]
  mat <- mat[match(common_samples, rownames(mat)), , drop=FALSE]
  
  cat("Imputing missing values...\n")
  na_idx <- which(is.na(mat), arr.ind=TRUE)
  if (nrow(na_idx) > 0) {
    cat(sprintf("  Found %d missing values to impute.\n", nrow(na_idx)))
    cols_with_na <- unique(na_idx[, 2])
    cmeans <- colMeans(mat[, cols_with_na, drop=FALSE], na.rm=TRUE)
    cmeans[is.nan(cmeans)] <- 0.5
    mat[na_idx] <- cmeans[match(na_idx[, 2], cols_with_na)]
  } else {
    cat("  No missing values found.\n")
  }
  
  beta_t_aligned <- as.data.table(mat)
  beta_t_aligned$sample_id <- rownames(mat)
  setcolorder(beta_t_aligned, c("sample_id", setdiff(names(beta_t_aligned), "sample_id")))
  
  cat("Saving formatted matrix...\n")
  out_matrix_path <- file.path(data_dir, "beta_matrix_formatted.rds")
  out_meta_path <- file.path(data_dir, "sample_sheet_aligned.csv")
  
  saveRDS(beta_t_aligned, out_matrix_path)
  fwrite(meta_aligned, out_meta_path)
  
  cat("Saved to", out_matrix_path, "\n")
  
  rm(mat, beta_t_aligned, meta_aligned)
  gc()
}

cat("\nFormatting and imputation complete!\n")
