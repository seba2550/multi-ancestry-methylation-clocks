##############################################################################
# WORKFLOW 1: Environment Setup + Metadata Discovery for GSE132203
# Target Study: Grady Trauma Project (EPIC, single platform GPL21145)
# Log: logs/GSE132203_W1_setup.log
##############################################################################

# ---- Open log file ----
log_file <- "logs/GSE132203_W1_setup.log"
dir.create("logs", showWarnings = FALSE)
sink(log_file, split = TRUE)
cat("=== GSE132203 Workflow 1: Setup & Metadata Discovery ===\n")
cat("Started:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n\n")

##############################################################################
# STEP 1: Check and install required R packages
##############################################################################
cat("──────────────────────────────────────────────────────────\n")
cat("STEP 1: Check and install required R packages\n")
cat("──────────────────────────────────────────────────────────\n\n")

required_pkgs <- c("GEOquery", "data.table", "dplyr", "stringr")
newly_installed <- character(0)

for (pkg in required_pkgs) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    cat("Installing missing package:", pkg, "\n")
    if (pkg == "GEOquery") {
      if (!requireNamespace("BiocManager", quietly = TRUE))
        install.packages("BiocManager", repos = "https://cloud.r-project.org")
      BiocManager::install(pkg, ask = FALSE, update = FALSE)
    } else {
      install.packages(pkg, repos = "https://cloud.r-project.org")
    }
    newly_installed <- c(newly_installed, pkg)
  } else {
    cat("Already installed:", pkg, "\n")
  }
}

cat("\nNewly installed packages:", 
    ifelse(length(newly_installed) == 0, "None", paste(newly_installed, collapse = ", ")), "\n\n")

# Load all
suppressPackageStartupMessages({
  library(GEOquery)
  library(data.table)
  library(dplyr)
  library(stringr)
})
cat("All packages loaded successfully.\n\n")

##############################################################################
# STEP 2: Create directory structure
##############################################################################
cat("──────────────────────────────────────────────────────────\n")
cat("STEP 2: Create directory structure\n")
cat("──────────────────────────────────────────────────────────\n\n")

dirs <- c(
  "data/raw/GSE132203",
  "data/processed/GSE132203",
  "data/processed/combined_AA_GENOA",
  "logs"
)
for (d in dirs) {
  created <- dir.create(d, recursive = TRUE, showWarnings = FALSE)
  cat(sprintf("  %-40s %s\n", d, ifelse(created, "[CREATED]", "[EXISTS]")))
}
cat("\n")

##############################################################################
# STEP 3: Download GSE132203 metadata
##############################################################################
cat("──────────────────────────────────────────────────────────\n")
cat("STEP 3: Download GSE132203 metadata\n")
cat("──────────────────────────────────────────────────────────\n\n")

gse_list <- getGEO("GSE132203", GSEMatrix = TRUE, getGPL = FALSE,
                    destdir = "data/raw/GSE132203")

cat("Number of Series Matrix objects returned:", length(gse_list), "\n")

if (length(gse_list) != 1) {
  cat("\n*** ERROR: Expected 1 list element but got", length(gse_list), "***\n")
  cat("*** Multi-platform structure detected — STOPPING for user review ***\n")
  sink()
  stop("Unexpected multi-platform structure in GSE132203. Requires user review.")
}

platform_id <- annotation(gse_list[[1]])
sample_n    <- ncol(gse_list[[1]])
cat("Platform ID:", platform_id, "\n")
cat("Sample count:", sample_n, "\n\n")

if (platform_id != "GPL21145") {
  cat("*** WARNING: Expected GPL21145 (EPIC) but got", platform_id, "***\n\n")
}

##############################################################################
# STEP 4: Save metadata
##############################################################################
cat("──────────────────────────────────────────────────────────\n")
cat("STEP 4: Save metadata\n")
cat("──────────────────────────────────────────────────────────\n\n")

meta_full <- pData(gse_list[[1]])
write.csv(meta_full,
          "data/raw/GSE132203/GSE132203_metadata_full.csv",
          row.names = TRUE)
cat("Saved metadata: N =", nrow(meta_full), "samples\n")
cat("File: data/raw/GSE132203/GSE132203_metadata_full.csv\n\n")

##############################################################################
# STEP 5: Inspect metadata
##############################################################################
cat("──────────────────────────────────────────────────────────\n")
cat("STEP 5: Inspect metadata\n")
cat("──────────────────────────────────────────────────────────\n\n")

# (a) Total N
cat("(a) Total N samples:", nrow(meta_full), "\n\n")

# (b) All column names
cat("(b) All column names in pData (", ncol(meta_full), " columns):\n")
for (cn in colnames(meta_full)) {
  cat("    -", cn, "\n")
}
cat("\n")

# (c) Ancestry / race / ethnicity columns
ancestry_patterns <- c("race", "ethnicity", "ancestry", "population",
                        "background", "afr", "african", "\\bAA\\b", "admix")
ancestry_regex <- paste(ancestry_patterns, collapse = "|")

ancestry_cols <- colnames(meta_full)[
  grepl(ancestry_regex, colnames(meta_full), ignore.case = TRUE)
]

cat("(c) Columns matching ancestry/race/ethnicity keywords:\n")
if (length(ancestry_cols) == 0) {
  cat("    NONE FOUND.\n")
  cat("    NOTE: The Grady Trauma Project is documented as an entirely\n")
  cat("    African American cohort by study design. Absence of an explicit\n")
  cat("    ancestry column is expected and is NOT an error.\n\n")
} else {
  for (ac in ancestry_cols) {
    cat("    Column:", ac, "\n")
  }
  cat("\n")
}

# (d) Unique values for ancestry columns
cat("(d) Unique values for ancestry-related columns:\n")
if (length(ancestry_cols) == 0) {
  cat("    N/A — no ancestry columns found.\n\n")
} else {
  for (ac in ancestry_cols) {
    uv <- unique(meta_full[[ac]])
    cat("    Column:", ac, "\n")
    cat("      Unique values (", length(uv), "):\n")
    for (v in sort(as.character(uv))) {
      cat("        -", v, "\n")
    }
    cat("\n")
  }
}

# Also search within values of all character columns for ancestry terms
cat("    Additional: Searching all column VALUES for ancestry-related terms...\n")
value_hits <- character(0)
for (cn in colnames(meta_full)) {
  vals <- as.character(meta_full[[cn]])
  if (any(grepl(ancestry_regex, vals, ignore.case = TRUE))) {
    value_hits <- c(value_hits, cn)
  }
}
if (length(value_hits) > 0) {
  cat("    Columns with ancestry-related terms in VALUES:\n")
  for (vh in value_hits) {
    uv <- unique(meta_full[[vh]])
    matches <- uv[grepl(ancestry_regex, as.character(uv), ignore.case = TRUE)]
    cat("      Column:", vh, "\n")
    cat("        Matching values:", paste(matches, collapse = "; "), "\n")
  }
} else {
  cat("    No ancestry-related terms found in any column values.\n")
}
cat("\n")

# (e) Age column
cat("(e) Age column:\n")
age_cols <- colnames(meta_full)[grepl("age", colnames(meta_full), ignore.case = TRUE)]
if (length(age_cols) == 0) {
  cat("    No column with 'age' in name found.\n")
  # Check characteristics columns for age
  char_cols <- colnames(meta_full)[grepl("characteristics_ch1", colnames(meta_full))]
  for (cc in char_cols) {
    vals <- as.character(meta_full[[cc]])
    if (any(grepl("age", vals, ignore.case = TRUE))) {
      cat("    Found age info in:", cc, "\n")
      cat("    Sample values:", head(vals, 5), "\n")
      # Try to extract numeric ages
      nums <- as.numeric(gsub("[^0-9.]", "", vals))
      if (!all(is.na(nums))) {
        cat("    Age range:", min(nums, na.rm = TRUE), "-", max(nums, na.rm = TRUE), "\n")
        cat("    Mean age:", round(mean(nums, na.rm = TRUE), 1), "\n")
        cat("    NAs:", sum(is.na(nums)), "\n")
      }
    }
  }
} else {
  for (ac in age_cols) {
    cat("    Column:", ac, "\n")
    vals <- meta_full[[ac]]
    if (is.numeric(vals)) {
      cat("    Range:", min(vals, na.rm = TRUE), "-", max(vals, na.rm = TRUE), "\n")
      cat("    Mean:", round(mean(vals, na.rm = TRUE), 1), "\n")
      cat("    NAs:", sum(is.na(vals)), "\n")
    } else {
      cat("    Unique values:", paste(head(unique(vals), 20), collapse = "; "), "\n")
    }
  }
}
cat("\n")

# (f) Sex column
cat("(f) Sex column:\n")
sex_cols <- colnames(meta_full)[grepl("sex|gender", colnames(meta_full), ignore.case = TRUE)]
if (length(sex_cols) == 0) {
  cat("    No column with 'sex' or 'gender' in name found.\n")
  # Check characteristics
  char_cols <- colnames(meta_full)[grepl("characteristics_ch1", colnames(meta_full))]
  for (cc in char_cols) {
    vals <- as.character(meta_full[[cc]])
    if (any(grepl("sex|gender|male|female", vals, ignore.case = TRUE))) {
      cat("    Found sex/gender info in:", cc, "\n")
      cat("    Unique values:", paste(unique(vals), collapse = "; "), "\n")
    }
  }
} else {
  for (sc in sex_cols) {
    cat("    Column:", sc, "\n")
    cat("    Unique values:", paste(unique(meta_full[[sc]]), collapse = "; "), "\n")
  }
}
cat("\n")

# (g) All characteristics_ch1.* columns
cat("(g) characteristics_ch1.* columns and unique values:\n")
char_cols <- colnames(meta_full)[grepl("characteristics_ch1", colnames(meta_full))]
if (length(char_cols) == 0) {
  cat("    No characteristics_ch1 columns found.\n")
} else {
  for (cc in char_cols) {
    uv <- unique(meta_full[[cc]])
    cat("    Column:", cc, "(", length(uv), "unique values)\n")
    if (length(uv) <= 30) {
      for (v in sort(as.character(uv))) {
        cat("      -", v, "\n")
      }
    } else {
      cat("      [Too many values — showing first 30]\n")
      for (v in sort(as.character(uv))[1:30]) {
        cat("      -", v, "\n")
      }
      cat("      ... and", length(uv) - 30, "more\n")
    }
    cat("\n")
  }
}

##############################################################################
# Save inspection report
##############################################################################
inspection_file <- "data/raw/GSE132203/GSE132203_metadata_inspection.txt"

# Capture the inspection output
sink()  # close main log temporarily

# Write to inspection file
sink(inspection_file, split = FALSE)
cat("=== GSE132203 Metadata Inspection Report ===\n")
cat("Generated:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n\n")

cat("Platform ID:", platform_id, "\n")
cat("Sample count:", sample_n, "\n\n")

cat("(a) Total N samples:", nrow(meta_full), "\n\n")

cat("(b) All column names:\n")
for (cn in colnames(meta_full)) cat("    -", cn, "\n")
cat("\n")

cat("(c) Ancestry-related columns:", 
    ifelse(length(ancestry_cols) == 0, "NONE (expected — all-AA cohort by design)", 
           paste(ancestry_cols, collapse = ", ")), "\n\n")

if (length(ancestry_cols) > 0) {
  cat("(d) Unique values for ancestry columns:\n")
  for (ac in ancestry_cols) {
    uv <- unique(meta_full[[ac]])
    cat("    Column:", ac, "->", paste(sort(as.character(uv)), collapse = "; "), "\n")
  }
  cat("\n")
}

if (length(value_hits) > 0) {
  cat("    Columns with ancestry terms in VALUES:", paste(value_hits, collapse = ", "), "\n\n")
}

cat("(e) Age columns:", paste(age_cols, collapse = ", "), "\n")
if (length(age_cols) > 0) {
  for (ac in age_cols) {
    vals <- meta_full[[ac]]
    if (is.numeric(vals)) {
      cat("    Range:", min(vals, na.rm=TRUE), "-", max(vals, na.rm=TRUE), "\n")
    } else {
      cat("    Values:", paste(head(unique(vals), 10), collapse = "; "), "\n")
    }
  }
}
cat("\n")

cat("(f) Sex columns:", paste(sex_cols, collapse = ", "), "\n")
if (length(sex_cols) > 0) {
  for (sc in sex_cols) {
    cat("    Values:", paste(unique(meta_full[[sc]]), collapse = "; "), "\n")
  }
}
cat("\n")

cat("(g) characteristics_ch1.* columns:\n")
for (cc in char_cols) {
  uv <- unique(meta_full[[cc]])
  cat("    ", cc, "(", length(uv), "unique):", 
      paste(head(sort(as.character(uv)), 30), collapse = "; "), "\n")
}

sink()

# Reopen main log to finalize
sink(log_file, append = TRUE, split = TRUE)
cat("\nInspection report saved to:", inspection_file, "\n")

cat("\n──────────────────────────────────────────────────────────\n")
cat("CHECKPOINT SUMMARY\n")
cat("──────────────────────────────────────────────────────────\n")
cat("(1) Platform: ", platform_id, 
    ifelse(platform_id == "GPL21145", " ✓ EPIC confirmed", " ✗ UNEXPECTED"), "\n")
cat("(2) Sample N:", sample_n, "\n")
cat("(3) Explicit ancestry column:", 
    ifelse(length(ancestry_cols) == 0, "ABSENT (expected for all-AA cohort)", 
           paste(ancestry_cols, collapse = ", ")), "\n")
cat("(4) Ancestry terms in column values:", 
    ifelse(length(value_hits) == 0, "None found", paste(value_hits, collapse = ", ")), "\n")
cat("(5) Age columns:", ifelse(length(age_cols) == 0, "None in column names", paste(age_cols, collapse = ", ")), "\n")
cat("(6) Sex columns:", ifelse(length(sex_cols) == 0, "None in column names", paste(sex_cols, collapse = ", ")), "\n")
cat("\nCompleted:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n")
cat("=== END OF WORKFLOW 1 ===\n")
sink()

cat("\nWorkflow 1 complete. Log saved to:", log_file, "\n")
