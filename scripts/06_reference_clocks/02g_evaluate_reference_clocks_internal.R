PROJECT_ROOT <- Sys.getenv("PROJECT_ROOT", unset = ".")  # repo root; see README
# ==============================================================================
# 02g_evaluate_reference_clocks_internal.R
# Evaluates reference clocks (Horvath, Hannum, Zhang EN) on EUR & AFR-Am test sets
# Saves predictions and summary metrics.
# ==============================================================================

library(dplyr)
library(tidyr)
library(methylclock)

cat("===========================================================\n")
# We use single h1 tag and clean hierarchy for documentation in general.
cat("  Evaluating Reference Clocks on Internal Test Sets\n")
cat("===========================================================\n\n")

proj_dir <- PROJECT_ROOT
data_dir <- file.path(proj_dir, "data/processed/learning_curve_data")
results_dir <- file.path(proj_dir, "results/evaluation")
dir.create(results_dir, showWarnings = FALSE, recursive = TRUE)

# ---- Helper Functions ----
load_binary_matrix <- function(prefix) {
    dim_lines <- readLines(paste0(prefix, "_X_dims.txt"))
    dim1 <- as.integer(dim_lines[1])
    dim2 <- as.integer(dim_lines[2])
    orientation <- ifelse(length(dim_lines) >= 3, dim_lines[3], "samples_cpgs")
    
    cpg_names <- readLines(paste0(prefix, "_cpg_names.txt"))
    cpg_names <- cpg_names[nchar(cpg_names) > 0]
    
    y_df <- read.csv(paste0(prefix, "_y.csv"), stringsAsFactors = FALSE)
    
    con <- file(paste0(prefix, "_X.bin"), "rb")
    raw_data <- readBin(con, what = "double", n = dim1 * dim2)
    close(con)
    
    if (orientation == "cpgs_samples") {
        mat <- matrix(raw_data, nrow = dim1, ncol = dim2, byrow = TRUE)
        mat <- t(mat)  # Now samples x cpgs
        rownames(mat) <- y_df$sample_id
        colnames(mat) <- cpg_names
    } else {
        mat <- matrix(raw_data, nrow = dim1, ncol = dim2, byrow = TRUE)
        rownames(mat) <- y_df$sample_id
        colnames(mat) <- cpg_names
    }
    
    return(list(X = mat, y = y_df$age_raw, sample_ids = y_df$sample_id))
}

# ---- 1. Load test set indices ----
cat("Loading test set indices...\n")
eur_test_df <- read.csv(file.path(data_dir, "split_eur_test.csv"), stringsAsFactors = FALSE)
afr_test_df <- read.csv(file.path(data_dir, "split_afr_test.csv"), stringsAsFactors = FALSE)

# ---- 2. Initialize results containers ----
predictions_list <- list()
metrics_list <- list()

# ---- 3. Process EUR Test Set ----
cat("\n--- Processing EUR Test Set ---\n")
cat("Loading EUR binary matrix...\n")
eur_data <- load_binary_matrix(file.path(data_dir, "clock_combined_full_eur"))
eur_test_mask <- eur_data$sample_ids %in% eur_test_df$sample_id
X_eur_test <- eur_data$X[eur_test_mask, , drop = FALSE]
y_eur_test <- eur_data$y[eur_test_mask]
eur_test_sample_ids <- eur_data$sample_ids[eur_test_mask]

cat(sprintf("EUR test subset: %d samples x %d CpGs\n", nrow(X_eur_test), ncol(X_eur_test)))

# Free full EUR matrix
rm(eur_data)
gc(verbose = FALSE)

# Transpose for methylclock (CpGs x samples)
cat("Transposing test matrix for DNAmAge...\n")
X_eur_test_t <- t(as.matrix(X_eur_test))

# Run reference clocks
cat("Running DNAmAge predictions (Horvath, Hannum, EN)...\n")
eur_preds <- DNAmAge(
    X_eur_test_t, 
    clocks = c("Horvath", "Hannum", "EN"), 
    cell.count = FALSE, 
    normalize = FALSE
)

# Free transposed matrix
rm(X_eur_test, X_eur_test_t)
gc(verbose = FALSE)

# Match predictions with actual age
# Columns of eur_preds: id, Horvath, Hannum, EN, age (from package or NA)
# We will join on the original metadata to be safe
eur_meta <- data.frame(
    sample_id = eur_test_sample_ids,
    actual_age = y_eur_test,
    stringsAsFactors = FALSE
)
eur_preds <- eur_preds %>%
    inner_join(eur_meta, by = c("id" = "sample_id"))

# ---- 4. Process AFR Test Set ----
cat("\n--- Processing AFR Test Set ---\n")
cat("Loading AFR binary matrix...\n")
afr_data <- load_binary_matrix(file.path(data_dir, "clock_combined_full_afr"))
afr_test_mask <- afr_data$sample_ids %in% afr_test_df$sample_id
X_afr_test <- afr_data$X[afr_test_mask, , drop = FALSE]
y_afr_test <- afr_data$y[afr_test_mask]
afr_test_sample_ids <- afr_data$sample_ids[afr_test_mask]

cat(sprintf("AFR test subset: %d samples x %d CpGs\n", nrow(X_afr_test), ncol(X_afr_test)))

# Free full AFR matrix
rm(afr_data)
gc(verbose = FALSE)

# Transpose for methylclock (CpGs x samples)
cat("Transposing test matrix for DNAmAge...\n")
X_afr_test_t <- t(as.matrix(X_afr_test))

# Run reference clocks
cat("Running DNAmAge predictions (Horvath, Hannum, EN)...\n")
afr_preds <- DNAmAge(
    X_afr_test_t, 
    clocks = c("Horvath", "Hannum", "EN"), 
    cell.count = FALSE, 
    normalize = FALSE
)

# Free transposed matrix
rm(X_afr_test, X_afr_test_t)
gc(verbose = FALSE)

# Match predictions with actual age
afr_meta <- data.frame(
    sample_id = afr_test_sample_ids,
    actual_age = y_afr_test,
    stringsAsFactors = FALSE
)
afr_preds <- afr_preds %>%
    inner_join(afr_meta, by = c("id" = "sample_id"))

# ---- 5. Compile Predictions and Compute Summary Metrics ----
cat("\nComputing metrics and structuring outputs...\n")

ref_clocks <- c("Horvath", "Hannum", "EN")
# Map "EN" to "Zhang EN" in output naming or keep "EN" for Clock_Type, we'll write EN to match predictions CSV but we can specify the clock name mapping
clock_types_mapping <- c("Horvath" = "Horvath", "Hannum" = "Hannum", "EN" = "Zhang EN")

all_preds_df <- data.frame()
metrics_df <- data.frame()

datasets_info <- list(
    list(name = "EUR_Test", preds = eur_preds),
    list(name = "AFR_Test", preds = afr_preds)
)

for (ds in datasets_info) {
    ds_name <- ds$name
    preds <- ds$preds
    
    for (clock in ref_clocks) {
        # Select predictions
        pred_age <- preds[[clock]]
        actual_age <- preds$actual_age
        sample_ids <- preds$id
        
        # Omit any NAs
        valid_idx <- !is.na(pred_age) & !is.na(actual_age)
        
        # Sub-select valid data
        p_val <- pred_age[valid_idx]
        a_val <- actual_age[valid_idx]
        ids_val <- sample_ids[valid_idx]
        
        # Add to predictions df
        all_preds_df <- rbind(all_preds_df, data.frame(
            Dataset = rep(ds_name, length(p_val)),
            Clock_Type = rep(clock_types_mapping[clock], length(p_val)),
            sample_id = ids_val,
            predicted_age = p_val,
            actual_age = a_val,
            stringsAsFactors = FALSE
        ))
        
        # Calculate summary metrics
        mae <- mean(abs(p_val - a_val))
        medae <- median(abs(p_val - a_val))
        pearson_r <- cor(p_val, a_val, use = "complete.obs")
        
        metrics_df <- rbind(metrics_df, data.frame(
            Dataset = ds_name,
            Clock_Type = clock_types_mapping[clock],
            MAE = mae,
            Median_AE = medae,
            Pearson_R = pearson_r,
            stringsAsFactors = FALSE
        ))
        
        cat(sprintf("  Dataset: %s | Clock: %s | MAE: %.4f | MedAE: %.4f | R: %.4f\n", 
                    ds_name, clock_types_mapping[clock], mae, medae, pearson_r))
    }
}

# ---- 6. Save outputs ----
pred_out_file <- file.path(results_dir, "reference_clocks_internal_predictions.csv")
write.csv(all_preds_df, pred_out_file, row.names = FALSE)
cat(sprintf("\nPredictions saved to: %s\n", pred_out_file))

metrics_out_file <- file.path(results_dir, "reference_clocks_internal_metrics.csv")
write.csv(metrics_df, metrics_out_file, row.names = FALSE)
cat(sprintf("Metrics saved to: %s\n", metrics_out_file))

cat("\nEvaluation complete!\n")
