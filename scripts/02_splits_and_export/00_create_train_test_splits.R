PROJECT_ROOT <- Sys.getenv("PROJECT_ROOT", unset = ".")  # repo root; see README
# ==============================================================================
# 00_create_train_test_splits.R
# Creates age-matched 80/20 train/test splits for EUR and AFR-Am pools
# Trims both to shared age range, then stratifies by age deciles
# ==============================================================================

library(dplyr)

cat("===========================================================\n")
cat("  Creating Age-Matched 80/20 Train/Test Splits\n")
cat("===========================================================\n\n")

set.seed(42)

# ---- Configuration ----
data_dir <- file.path(PROJECT_ROOT, "data/processed/learning_curve_data")

# ---- 1. Load metadata ----
cat("Loading metadata...\n")
eur_y <- read.csv(file.path(data_dir, "clock_combined_full_eur_y.csv"), stringsAsFactors = FALSE)
afr_y <- read.csv(file.path(data_dir, "clock_combined_full_afr_y.csv"), stringsAsFactors = FALSE)

cat(sprintf("  EUR pool: %d samples, age range: %.1f - %.1f\n", nrow(eur_y), min(eur_y$age_raw), max(eur_y$age_raw)))
cat(sprintf("  AFR pool: %d samples, age range: %.1f - %.1f\n", nrow(afr_y), min(afr_y$age_raw), max(afr_y$age_raw)))

# ---- 2. Trim to shared age range ----
shared_min <- max(min(eur_y$age_raw), min(afr_y$age_raw))
shared_max <- min(max(eur_y$age_raw), max(afr_y$age_raw))
cat(sprintf("\nShared age range: %.1f - %.1f\n", shared_min, shared_max))

eur_trimmed <- eur_y %>% filter(age_raw >= shared_min & age_raw <= shared_max)
afr_trimmed <- afr_y %>% filter(age_raw >= shared_min & age_raw <= shared_max)

cat(sprintf("  EUR after trimming: %d (lost %d)\n", nrow(eur_trimmed), nrow(eur_y) - nrow(eur_trimmed)))
cat(sprintf("  AFR after trimming: %d (lost %d)\n", nrow(afr_trimmed), nrow(afr_y) - nrow(afr_trimmed)))

# ---- 3. Create age decile bins for stratified splitting ----
# Use shared breakpoints from the combined age distribution
all_ages <- c(eur_trimmed$age_raw, afr_trimmed$age_raw)
decile_breaks <- quantile(all_ages, probs = seq(0, 1, by = 0.1))
# Ensure edges cover full range
decile_breaks[1] <- decile_breaks[1] - 0.01
decile_breaks[length(decile_breaks)] <- decile_breaks[length(decile_breaks)] + 0.01

eur_trimmed$age_bin <- cut(eur_trimmed$age_raw, breaks = decile_breaks, labels = FALSE, include.lowest = TRUE)
afr_trimmed$age_bin <- cut(afr_trimmed$age_raw, breaks = decile_breaks, labels = FALSE, include.lowest = TRUE)

# ---- 4. Stratified 80/20 split within each ancestry ----
stratified_split <- function(df, test_frac = 0.20, seed = 42) {
    set.seed(seed)
    test_ids <- c()
    train_ids <- c()
    
    for (bin in sort(unique(df$age_bin))) {
        bin_ids <- df$sample_id[df$age_bin == bin]
        n_test <- max(1, round(length(bin_ids) * test_frac))
        
        selected_test <- sample(bin_ids, size = n_test, replace = FALSE)
        selected_train <- setdiff(bin_ids, selected_test)
        
        test_ids <- c(test_ids, selected_test)
        train_ids <- c(train_ids, selected_train)
    }
    
    return(list(train = train_ids, test = test_ids))
}

eur_split <- stratified_split(eur_trimmed, test_frac = 0.20, seed = 42)
afr_split <- stratified_split(afr_trimmed, test_frac = 0.20, seed = 43)  # Different seed for independence

cat(sprintf("\n=== Split Results ===\n"))
cat(sprintf("  EUR train: %d, EUR test: %d\n", length(eur_split$train), length(eur_split$test)))
cat(sprintf("  AFR train: %d, AFR test: %d\n", length(afr_split$train), length(afr_split$test)))

# ---- 5. Verify age distribution matching ----
cat("\n=== Age Distribution Verification ===\n")

print_age_stats <- function(ages, label) {
    cat(sprintf("  %s: N=%d, Mean=%.1f, Median=%.1f, SD=%.1f, Range=[%.1f, %.1f]\n",
        label, length(ages), mean(ages), median(ages), sd(ages), min(ages), max(ages)))
}

eur_train_ages <- eur_trimmed$age_raw[eur_trimmed$sample_id %in% eur_split$train]
eur_test_ages  <- eur_trimmed$age_raw[eur_trimmed$sample_id %in% eur_split$test]
afr_train_ages <- afr_trimmed$age_raw[afr_trimmed$sample_id %in% afr_split$train]
afr_test_ages  <- afr_trimmed$age_raw[afr_trimmed$sample_id %in% afr_split$test]

cat("\nWithin-ancestry train vs test:\n")
print_age_stats(eur_train_ages, "EUR Train")
print_age_stats(eur_test_ages,  "EUR Test ")
ks_eur <- ks.test(eur_train_ages, eur_test_ages)
cat(sprintf("  KS test (EUR train vs test): D=%.4f, p=%.4f\n\n", ks_eur$statistic, ks_eur$p.value))

print_age_stats(afr_train_ages, "AFR Train")
print_age_stats(afr_test_ages,  "AFR Test ")
ks_afr <- ks.test(afr_train_ages, afr_test_ages)
cat(sprintf("  KS test (AFR train vs test): D=%.4f, p=%.4f\n\n", ks_afr$statistic, ks_afr$p.value))

cat("Cross-ancestry training pools:\n")
print_age_stats(eur_train_ages, "EUR Train")
print_age_stats(afr_train_ages, "AFR Train")
ks_cross <- ks.test(eur_train_ages, afr_train_ages)
cat(sprintf("  KS test (EUR train vs AFR train): D=%.4f, p=%.4f\n", ks_cross$statistic, ks_cross$p.value))

# ---- 6. Verify no overlap ----
cat("\n=== Overlap Checks ===\n")
cat(sprintf("  EUR train ∩ EUR test: %d (should be 0)\n", length(intersect(eur_split$train, eur_split$test))))
cat(sprintf("  AFR train ∩ AFR test: %d (should be 0)\n", length(intersect(afr_split$train, afr_split$test))))
cat(sprintf("  EUR train + EUR test = EUR total: %s\n", 
    length(eur_split$train) + length(eur_split$test) == nrow(eur_trimmed)))
cat(sprintf("  AFR train + AFR test = AFR total: %s\n",
    length(afr_split$train) + length(afr_split$test) == nrow(afr_trimmed)))

# ---- 7. Save split IDs ----
cat("\nSaving split files...\n")

# Save with row indices into the original y.csv files (needed for binary indexing)
# EUR: find 0-based indices in the original eur_y
eur_train_idx <- match(eur_split$train, eur_y$sample_id) - 1  # 0-based for Python
eur_test_idx  <- match(eur_split$test, eur_y$sample_id) - 1

afr_train_idx <- match(afr_split$train, afr_y$sample_id) - 1
afr_test_idx  <- match(afr_split$test, afr_y$sample_id) - 1

write.csv(data.frame(sample_id = eur_split$train, original_idx = eur_train_idx,
                     age_raw = eur_train_ages[match(eur_split$train, eur_trimmed$sample_id[eur_trimmed$sample_id %in% eur_split$train])]),
          file.path(data_dir, "split_eur_train.csv"), row.names = FALSE)

write.csv(data.frame(sample_id = eur_split$test, original_idx = eur_test_idx,
                     age_raw = eur_test_ages[match(eur_split$test, eur_trimmed$sample_id[eur_trimmed$sample_id %in% eur_split$test])]),
          file.path(data_dir, "split_eur_test.csv"), row.names = FALSE)

write.csv(data.frame(sample_id = afr_split$train, original_idx = afr_train_idx,
                     age_raw = afr_train_ages[match(afr_split$train, afr_trimmed$sample_id[afr_trimmed$sample_id %in% afr_split$train])]),
          file.path(data_dir, "split_afr_train.csv"), row.names = FALSE)

write.csv(data.frame(sample_id = afr_split$test, original_idx = afr_test_idx,
                     age_raw = afr_test_ages[match(afr_split$test, afr_trimmed$sample_id[afr_trimmed$sample_id %in% afr_split$test])]),
          file.path(data_dir, "split_afr_test.csv"), row.names = FALSE)

# Also save a simple index-only version for Python (0-based)
writeLines(as.character(sort(eur_train_idx)), file.path(data_dir, "split_eur_train_indices.txt"))
writeLines(as.character(sort(eur_test_idx)),  file.path(data_dir, "split_eur_test_indices.txt"))
writeLines(as.character(sort(afr_train_idx)), file.path(data_dir, "split_afr_train_indices.txt"))
writeLines(as.character(sort(afr_test_idx)),  file.path(data_dir, "split_afr_test_indices.txt"))

# Save the trimmed sample lists (for reference)
write.csv(eur_trimmed[, c("sample_id", "age_raw")], file.path(data_dir, "eur_trimmed_samples.csv"), row.names = FALSE)
write.csv(afr_trimmed[, c("sample_id", "age_raw")], file.path(data_dir, "afr_trimmed_samples.csv"), row.names = FALSE)

cat(sprintf("\nSaved all split files to: %s\n", data_dir))

# ---- 8. Summary for downstream scripts ----
cat("\n=== Summary for Downstream Use ===\n")
max_train <- min(length(eur_split$train), length(afr_split$train))
ns <- seq(200, max_train, by = 200)
if (tail(ns, 1) != max_train) ns <- c(ns, max_train)
cat(sprintf("  Min training pool size (caps both clocks): %d\n", max_train))
cat(sprintf("  N increments: %s\n", paste(ns, collapse = ", ")))
cat(sprintf("  K (bootstrap iterations): 50\n"))

cat("\nDone!\n")
