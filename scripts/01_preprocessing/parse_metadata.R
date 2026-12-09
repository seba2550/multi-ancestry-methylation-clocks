# Runs inside the GSE55763 workspace (relative data/ paths)
setwd(file.path(Sys.getenv("PROJECT_ROOT", unset = "."), "Aim_2_v2/two_clock_methylation"))
library(GEOquery)
library(dplyr)
library(tidyr)

options(stringsAsFactors = FALSE)
log_file <- "logs/acquisition/metadata_validation.log"
cat("Starting metadata parsing validation...\n", file = log_file)

# Configuration for each GSE
gse_config <- list(
  "GSE51032" = list(expected_n = 845, key_cols = c("age", "sex", "cancer status")),
  "GSE121633" = list(expected_n = 480, key_cols = c("age", "twin pair ID", "periodontal disease status")),
  "GSE50660" = list(expected_n = 464, key_cols = c("age", "sex", "site", "CAD status")),
  "GSE147740" = list(expected_n = 1129, key_cols = c("age", "sex")),
  "GSE55763" = list(expected_n = 2664, key_cols = c("age", "sex", "T2D status"))
)

gses <- names(gse_config)

log_warning <- function(msg) {
  cat(paste0("[WARNING] ", msg, "\n"), file = log_file, append = TRUE)
}

# For large files (> 500MB), extract metadata lines without loading full matrix
parse_metadata_fast <- function(filepath) {
  cat(sprintf("  Using fast header-only parsing for large file: %s\n", basename(filepath)))
  
  con <- gzfile(filepath, "r")
  on.exit(close(con))
  
  header_lines <- character(0)
  while (TRUE) {
    line <- readLines(con, n = 1, warn = FALSE)
    if (length(line) == 0) break
    
    if (startsWith(line, "!series_data_table_begin")) {
      break
    }
    if (startsWith(line, "!Sample_")) {
      header_lines <- c(header_lines, line)
    }
  }
  
  # Parse the lines into a list
  parsed_data <- list()
  char_count <- 1
  for (line in header_lines) {
    parts <- strsplit(line, "\t")[[1]]
    if (length(parts) < 2) next
    
    key <- gsub("^!Sample_", "", parts[1])
    key <- gsub('\"', '', key)
    values <- gsub('\"', '', parts[-1])
    
    if (key == "characteristics_ch1") {
      key <- paste0("characteristics_ch1.", char_count)
      char_count <- char_count + 1
    }
    
    parsed_data[[key]] <- values
  }
  
  # Create data frame
  if (!"geo_accession" %in% names(parsed_data)) {
    return(NULL)
  }
  
  df <- data.frame(geo_accession = parsed_data[["geo_accession"]], stringsAsFactors = FALSE)
  for (k in names(parsed_data)) {
    if (k != "geo_accession" && length(parsed_data[[k]]) == nrow(df)) {
      df[[k]] <- parsed_data[[k]]
    }
  }
  
  # Create a mock GEOquery object structure (just the pData part)
  # But since we use pData() on it later, let's just return an object with a pData method or just the df
  # Wait, the code expects a GEOquery object so pData(obj) works.
  # Let's create an S4 ExpressionSet object or just modify the caller.
  return(df)
}

parse_gse_metadata <- function(gse) {
  cat(sprintf("\nProcessing %s...\n", gse))
  
  matrix_dir <- file.path("data/external", gse)
  matrix_files <- list.files(matrix_dir, pattern = "series_matrix.txt.gz$", full.names = TRUE)
  
  if (length(matrix_files) == 0) {
    log_warning(sprintf("%s: No series matrix files found locally.", gse))
    return(NULL)
  }
  
  # Read and combine pData if multiple matrices exist
  pdata_list <- lapply(matrix_files, function(f) {
    fsize <- file.info(f)$size
    if (fsize > 500e6) {
      # Large file: use fast header-only parsing (returns data frame directly)
      parse_metadata_fast(f)
    } else {
      gse_obj <- getGEO(filename = f, getGPL = FALSE)
      pData(gse_obj)
    }
  })
  
  pdata <- bind_rows(pdata_list)
  
  # Initialize cleaned dataframe
  cleaned <- data.frame(sample_id = pdata$geo_accession)
  
  # Helper to find column via fuzzy matching
  find_col <- function(pattern) {
    idx <- grep(pattern, colnames(pdata), ignore.case = TRUE)
    if (length(idx) > 0) return(pdata[[idx[1]]])
    
    char_cols <- grep("characteristics_ch1", colnames(pdata), value = TRUE)
    for (col in char_cols) {
      is_match <- grepl(paste0("^\\s*", pattern, "\\s*:"), pdata[[col]], ignore.case = TRUE)
      if(any(is_match)) {
         extracted <- rep(NA, nrow(pdata))
         extracted[is_match] <- sub(paste0("^\\s*", pattern, "\\s*:\\s*"), "", pdata[[col]][is_match], ignore.case = TRUE)
         return(extracted)
      }
    }
    return(rep(NA, nrow(pdata)))
  }
  
  cleaned$age <- as.numeric(find_col("age"))
  cleaned$sex <- find_col("sex|gender")
  
  if (gse == "GSE51032") {
    cleaned$disease_status <- find_col("cancer|status|disease")
    cleaned$is_healthy_control <- grepl("healthy|control|normal", cleaned$disease_status, ignore.case = TRUE)
  } else if (gse == "GSE121633") {
    cleaned$disease_status <- find_col("periodont")
    cleaned$twin_pair_id <- find_col("twin pair")
  } else if (gse == "GSE50660") {
    cleaned$disease_status <- find_col("CAD|coronary|disease")
    cleaned$batch <- find_col("site")
    cleaned$is_healthy_control <- grepl("healthy|control|normal", cleaned$disease_status, ignore.case = TRUE) & !grepl("CAD", cleaned$disease_status, ignore.case = TRUE)
  } else if (gse == "GSE147740") {
    # only age, sex
  } else if (gse == "GSE55763") {
    cleaned$disease_status <- find_col("T2D|diabetes|disease")
  }
  
  cleaned$array_type <- find_col("array|platform")
  
  # Validation
  config <- gse_config[[gse]]
  obs_n <- nrow(cleaned)
  
  if (abs(obs_n - config$expected_n) / config$expected_n > 0.05) {
    log_warning(sprintf("%s: Observed n (%d) is not within +/- 5%% of expected n (%d)", gse, obs_n, config$expected_n))
  }
  
  na_age_pct <- sum(is.na(cleaned$age)) / obs_n
  if (na_age_pct > 0.20) {
    log_warning(sprintf("%s: > 20%% NA in age column (%.1f%%)", gse, na_age_pct * 100))
  }
  
  valid_ages <- cleaned$age[!is.na(cleaned$age)]
  if (length(valid_ages) > 0 && (min(valid_ages) < 18 || max(valid_ages) > 120)) {
    log_warning(sprintf("%s: Age range out of bounds [18, 120]. Min: %s, Max: %s", gse, min(valid_ages), max(valid_ages)))
  }
  
  valid_sex <- unique(na.omit(cleaned$sex))
  if (length(valid_sex) > 3) {
    log_warning(sprintf("%s: > 3 unique values in sex column (%s)", gse, paste(valid_sex, collapse=", ")))
  }
  
  if ("disease_status" %in% colnames(cleaned)) {
    if (length(unique(na.omit(cleaned$disease_status))) <= 1) {
      log_warning(sprintf("%s: disease_status column has no variance", gse))
    }
  }
  
  out_path <- file.path(matrix_dir, "sample_sheet.csv")
  write.csv(cleaned, out_path, row.names = FALSE)
  
  cat(sprintf("  n = %d\n", obs_n))
  cat(sprintf("  Cols found: %s\n", paste(colnames(cleaned), collapse=", ")))
  cat(sprintf("  Age range: [%.1f, %.1f]\n", suppressWarnings(min(cleaned$age, na.rm=T)), suppressWarnings(max(cleaned$age, na.rm=T))))
  cat("  Sex dist:\n")
  print(table(cleaned$sex, useNA = "always"))
}

for (gse in gses) {
  tryCatch({
    parse_gse_metadata(gse)
  }, error = function(e) {
    log_warning(sprintf("Error parsing %s: %s", gse, e$message))
    cat(sprintf("  ERROR: %s\n", e$message))
  })
}

cat("\nMetadata parsing complete.\n")
