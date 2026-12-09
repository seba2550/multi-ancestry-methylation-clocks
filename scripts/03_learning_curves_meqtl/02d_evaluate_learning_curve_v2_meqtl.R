PROJECT_ROOT <- Sys.getenv("PROJECT_ROOT", unset = ".")  # repo root; see README
# ==============================================================================
# 02d_evaluate_learning_curve_v2_meqtl.R
# Evaluates BOTH clocks on BOTH held-out test sets across all 5 meQTL filters
# Loads coefficients from learning_curve_v2_meqtl_coefs.csv
# ==============================================================================

library(dplyr)
library(tidyr)

cat("===========================================================\n")
cat("  Evaluating meQTL-Filtered Clocks: Cross-Ancestry Test Sets\n")
cat("===========================================================\n\n")

proj_dir <- PROJECT_ROOT
data_dir <- file.path(proj_dir, "data/processed/learning_curve_data")
results_dir <- file.path(proj_dir, "results/evaluation")
dir.create(results_dir, showWarnings = FALSE, recursive = TRUE)

# ---- Helper Functions ----
inverse_transform_age <- function(t_age, adult_age = 20) {
    ifelse(t_age <= 0, exp(t_age + log(adult_age + 1)) - 1,
        t_age * (adult_age + 1) + adult_age
    )
}

load_binary_matrix <- function(prefix) {
    # Read dimensions and orientation
    dim_lines <- readLines(paste0(prefix, "_X_dims.txt"))
    dim1 <- as.integer(dim_lines[1])
    dim2 <- as.integer(dim_lines[2])
    orientation <- ifelse(length(dim_lines) >= 3, dim_lines[3], "samples_cpgs")
    
    # Read CpG names
    cpg_names <- readLines(paste0(prefix, "_cpg_names.txt"))
    cpg_names <- cpg_names[nchar(cpg_names) > 0]
    
    # Read y metadata
    y_df <- read.csv(paste0(prefix, "_y.csv"), stringsAsFactors = FALSE)
    
    # Read binary matrix
    con <- file(paste0(prefix, "_X.bin"), "rb")
    raw_data <- readBin(con, what = "double", n = dim1 * dim2)
    close(con)
    
    if (orientation == "cpgs_samples") {
        # dim1 = n_cpgs, dim2 = n_samples
        # Data stored row-major CpG-by-CpG, so we load with byrow = TRUE
        mat <- matrix(raw_data, nrow = dim1, ncol = dim2, byrow = TRUE)
        # We want samples x cpgs for prediction
        mat <- t(mat)  # Now samples x cpgs
        rownames(mat) <- y_df$sample_id
        colnames(mat) <- cpg_names
    } else {
        # dim1 = n_samples, dim2 = n_cpgs
        mat <- matrix(raw_data, nrow = dim1, ncol = dim2, byrow = TRUE)
        rownames(mat) <- y_df$sample_id
        colnames(mat) <- cpg_names
    }
    
    return(list(X = mat, y = y_df$age_raw, sample_ids = y_df$sample_id))
}

# ---- 1. Load test set indices ----
cat("Loading test set indices...\n")
eur_test_ids <- read.csv(file.path(data_dir, "split_eur_test.csv"), stringsAsFactors = FALSE)$sample_id
afr_test_ids <- read.csv(file.path(data_dir, "split_afr_test.csv"), stringsAsFactors = FALSE)$sample_id
cat(sprintf("  EUR test set: %d samples\n", length(eur_test_ids)))
cat(sprintf("  AFR test set: %d samples\n\n", length(afr_test_ids)))

# ---- 2. Load test beta matrices ----
cat("Loading EUR binary matrix...\n")
eur_data <- load_binary_matrix(file.path(data_dir, "clock_combined_full_eur"))
eur_test_mask <- eur_data$sample_ids %in% eur_test_ids
X_eur_test <- eur_data$X[eur_test_mask, ]
y_eur_test <- eur_data$y[eur_test_mask]
eur_test_sample_ids <- eur_data$sample_ids[eur_test_mask]
cat(sprintf("  EUR test matrix: %d samples x %d CpGs\n", nrow(X_eur_test), ncol(X_eur_test)))

# Free full EUR matrix
rm(eur_data)
gc(verbose = FALSE)

cat("Loading AFR binary matrix...\n")
afr_data <- load_binary_matrix(file.path(data_dir, "clock_combined_full_afr"))
afr_test_mask <- afr_data$sample_ids %in% afr_test_ids
X_afr_test <- afr_data$X[afr_test_mask, ]
y_afr_test <- afr_data$y[afr_test_mask]
afr_test_sample_ids <- afr_data$sample_ids[afr_test_mask]
cat(sprintf("  AFR test matrix: %d samples x %d CpGs\n", nrow(X_afr_test), ncol(X_afr_test)))

# Free full AFR matrix
rm(afr_data)
gc(verbose = FALSE)

# ---- 3. Load coefficients ----
coefs_path <- file.path(proj_dir, "results/learning_curve_v2_meqtl_coefs.csv")
cat(sprintf("\nLoading coefficients from: %s\n", coefs_path))
coefs_df <- read.csv(coefs_path, stringsAsFactors = FALSE)

# Group by model (including the Filter column)
models <- coefs_df %>%
    group_by(Clock_Type, N, Iteration, Filter) %>%
    group_split()

cat(sprintf("Found %d trained models to evaluate.\n\n", length(models)))

# ---- 4. Evaluate each model on both test sets ----
test_sets <- list(
    list(name = "EUR_Test", X = X_eur_test, y = y_eur_test, ids = eur_test_sample_ids),
    list(name = "AFR_Test", X = X_afr_test, y = y_afr_test, ids = afr_test_sample_ids)
)

results_list <- vector("list", length(models) * length(test_sets))
result_idx <- 0

cat("Evaluating models...\n")
for (i in seq_along(models)) {
    mod <- models[[i]]
    c_type <- mod$Clock_Type[1]
    n_val <- mod$N[1]
    iter_val <- mod$Iteration[1]
    flt_val <- mod$Filter[1]
    
    # Extract intercept and CpG coefficients
    intercept <- mod$coefficient[mod$cpg == "(Intercept)"]
    if (length(intercept) == 0) intercept <- 0
    cpg_coefs <- mod[mod$cpg != "(Intercept)", ]
    model_cpgs <- cpg_coefs$cpg
    
    for (ts in test_sets) {
        # Find available CpGs
        available <- intersect(model_cpgs, colnames(ts$X))
        
        if (length(available) == 0) {
            result_idx <- result_idx + 1
            results_list[[result_idx]] <- data.frame(
                Clock_Type = c_type, N = n_val, Iteration = iter_val,
                Filter = flt_val,
                Test_Dataset = ts$name,
                MAE_Inv = NA, MedAE_Inv = NA, Pearson_R_Inv = NA,
                MAE_Raw = NA, Pearson_R_Raw = NA,
                Num_CpGs = nrow(cpg_coefs), Available_CpGs = 0,
                stringsAsFactors = FALSE
            )
            next
        }
        
        # Build prediction matrix (fill zeros for missing CpGs)
        X_pred <- matrix(0, nrow = nrow(ts$X), ncol = length(model_cpgs))
        colnames(X_pred) <- model_cpgs
        X_pred[, available] <- ts$X[, available]
        
        # Predict
        preds_raw <- as.numeric(X_pred %*% cpg_coefs$coefficient) + intercept
        preds_inv <- inverse_transform_age(preds_raw)
        
        actual <- ts$y
        
        # Compute metrics
        r_raw <- cor(preds_raw, actual, use = "complete.obs")
        mae_raw <- mean(abs(preds_raw - actual), na.rm = TRUE)
        
        r_inv <- cor(preds_inv, actual, use = "complete.obs")
        mae_inv <- mean(abs(preds_inv - actual), na.rm = TRUE)
        medae_inv <- median(abs(preds_inv - actual), na.rm = TRUE)
        
        result_idx <- result_idx + 1
        results_list[[result_idx]] <- data.frame(
            Clock_Type = c_type, N = n_val, Iteration = iter_val,
            Filter = flt_val,
            Test_Dataset = ts$name,
            MAE_Inv = mae_inv, MedAE_Inv = medae_inv, Pearson_R_Inv = r_inv,
            MAE_Raw = mae_raw, Pearson_R_Raw = r_raw,
            Num_CpGs = nrow(cpg_coefs), Available_CpGs = length(available),
            stringsAsFactors = FALSE
        )
    }
    
    if (i %% 50 == 0) cat(sprintf("  Evaluated %d / %d models\n", i, length(models)))
}

# ---- 5. Save results ----
results_df <- bind_rows(results_list[1:result_idx])

out_file <- file.path(results_dir, "learning_curve_v2_meqtl_metrics.csv")
write.csv(results_df, out_file, row.names = FALSE)
cat(sprintf("\nExported %d metric rows to: %s\n", nrow(results_df), out_file))

# ---- 6. Quick summary ----
cat("\n=== Performance at Max N (N=1650) ===\n")
summary_df <- results_df %>%
    group_by(Clock_Type, Filter, Test_Dataset) %>%
    summarise(
        mean_MAE = mean(MAE_Inv, na.rm = TRUE),
        mean_R = mean(Pearson_R_Inv, na.rm = TRUE),
        n_iters = n(),
        .groups = "drop"
    ) %>%
    arrange(Clock_Type, Test_Dataset, mean_MAE)

print(as.data.frame(summary_df), row.names = FALSE)

cat("\nEvaluation complete!\n")
