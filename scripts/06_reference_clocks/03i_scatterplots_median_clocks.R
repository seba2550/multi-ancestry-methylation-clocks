PROJECT_ROOT <- Sys.getenv("PROJECT_ROOT", unset = ".")  # repo root; see README
# ==============================================================================
# 03i_scatterplots_median_clocks.R
# Identifies the representative "median" bootstrap iteration for custom clocks
# Generates predictions on EUR and AFR test sets
# Combines with reference clock predictions
# Plots Predicted vs. Chronological age scatterplots in 3 grid figures
# ==============================================================================

library(dplyr)
library(tidyr)
library(ggplot2)
library(patchwork)

cat("===========================================================\n")
cat("  Generating Custom Clock Predictions & Scatterplots\n")
cat("===========================================================\n\n")

proj_dir <- PROJECT_ROOT
data_dir <- file.path(proj_dir, "data/processed/learning_curve_data")
results_dir <- file.path(proj_dir, "results")
eval_dir <- file.path(proj_dir, "results/evaluation")
fig_dir <- file.path(proj_dir, "results/figures/learning_curve_comparison")
dir.create(fig_dir, showWarnings = FALSE, recursive = TRUE)

# ---- Helper Functions ----
inverse_transform_age <- function(t_age, adult_age = 20) {
    ifelse(t_age <= 0, exp(t_age + log(adult_age + 1)) - 1,
        t_age * (adult_age + 1) + adult_age
    )
}

load_selected_cpgs <- function(prefix, selected_cpgs) {
    dim_lines <- readLines(paste0(prefix, "_X_dims.txt"))
    dim1 <- as.integer(dim_lines[1]) # n_cpgs
    dim2 <- as.integer(dim_lines[2]) # n_samples
    
    cpg_names <- readLines(paste0(prefix, "_cpg_names.txt"))
    cpg_names <- cpg_names[nchar(cpg_names) > 0]
    
    # Map selected CpGs to indices (0-based)
    cpg_to_idx <- setNames(seq_along(cpg_names) - 1, cpg_names)
    target_indices <- cpg_to_idx[selected_cpgs]
    # Remove NA (if any selected CpG is not in the file)
    target_indices <- target_indices[!is.na(target_indices)]
    
    y_df <- read.csv(paste0(prefix, "_y.csv"), stringsAsFactors = FALSE)
    
    # Initialize matrix: samples x selected_cpgs
    mat <- matrix(0, nrow = dim2, ncol = length(target_indices))
    colnames(mat) <- names(target_indices)
    rownames(mat) <- y_df$sample_id
    
    if (length(target_indices) > 0) {
        con <- file(paste0(prefix, "_X.bin"), "rb")
        for (j in seq_along(target_indices)) {
            idx <- target_indices[j]
            seek(con, where = idx * dim2 * 8, origin = "start")
            mat[, j] <- readBin(con, what = "double", n = dim2)
        }
        close(con)
    }
    
    return(list(X = mat, y = y_df$age_raw, sample_ids = y_df$sample_id))
}

# ---- 1. Identify Representative Iterations ----
cat("Loading evaluation metrics...\n")
lc_metrics <- read.csv(file.path(eval_dir, "learning_curve_v2_metrics.csv"), stringsAsFactors = FALSE)
comp_metrics <- read.csv(file.path(eval_dir, "composition_v2_metrics.csv"), stringsAsFactors = FALSE)

# 1a. EUR clock (N=1650, EUR_Test)
eur_lc <- lc_metrics %>% filter(Clock_Type == "EUR", N == 1650, Test_Dataset == "EUR_Test")
eur_median_mae <- median(eur_lc$MAE_Inv, na.rm = TRUE)
eur_best_row <- eur_lc %>% 
    mutate(diff = abs(MAE_Inv - eur_median_mae)) %>% 
    arrange(diff) %>% 
    slice(1)
eur_median_iter <- eur_best_row$Iteration
cat(sprintf("EUR clock (N=1650) Representative Iteration: %d (MAE = %.4f, target median = %.4f)\n", 
            eur_median_iter, eur_best_row$MAE_Inv, eur_median_mae))

# 1b. AFR clock (N=1650, AFR_Test)
afr_lc <- lc_metrics %>% filter(Clock_Type == "AFR-Am", N == 1650, Test_Dataset == "AFR_Test")
afr_median_mae <- median(afr_lc$MAE_Inv, na.rm = TRUE)
afr_best_row <- afr_lc %>% 
    mutate(diff = abs(MAE_Inv - afr_median_mae)) %>% 
    arrange(diff) %>% 
    slice(1)
afr_median_iter <- afr_best_row$Iteration
cat(sprintf("AFR clock (N=1650) Representative Iteration: %d (MAE = %.4f, target median = %.4f)\n", 
            afr_median_iter, afr_best_row$MAE_Inv, afr_median_mae))

# 1c. Combined clock (Ratio 50/50, Average across EUR_Test & AFR_Test)
comp_50 <- comp_metrics %>% 
    filter(Ratio == "50/50") %>%
    pivot_wider(id_cols = c(Ratio, Iteration), names_from = Test_Dataset, values_from = MAE_Inv) %>%
    mutate(avg_MAE = (EUR_Test + AFR_Test) / 2)

comp_median_avg_mae <- median(comp_50$avg_MAE, na.rm = TRUE)
comp_best_row <- comp_50 %>% 
    mutate(diff = abs(avg_MAE - comp_median_avg_mae)) %>% 
    arrange(diff) %>% 
    slice(1)
combined_median_iter <- comp_best_row$Iteration
cat(sprintf("Combined clock (Ratio 50/50) Representative Iteration: %d (Avg MAE = %.4f, target median = %.4f)\n", 
            combined_median_iter, comp_best_row$avg_MAE, comp_median_avg_mae))

# ---- 2. Load Selected Coefficients ----
cat("\nLoading coefficients...\n")
lc_coefs <- read.csv(file.path(results_dir, "learning_curve_v2_coefs.csv"), stringsAsFactors = FALSE)
comp_coefs <- read.csv(file.path(results_dir, "composition_v2_coefs.csv"), stringsAsFactors = FALSE)

# Filter for the chosen iterations
eur_coefs_df <- lc_coefs %>% filter(Clock_Type == "EUR", N == 1650, Iteration == eur_median_iter)
afr_coefs_df <- lc_coefs %>% filter(Clock_Type == "AFR-Am", N == 1650, Iteration == afr_median_iter)
combined_coefs_df <- comp_coefs %>% filter(Ratio == "50/50", Iteration == combined_median_iter)

# ---- 3. Predict on Held-Out Test Sets ----
cat("\nLoading test set indices...\n")
eur_test_df <- read.csv(file.path(data_dir, "split_eur_test.csv"), stringsAsFactors = FALSE)
afr_test_df <- read.csv(file.path(data_dir, "split_afr_test.csv"), stringsAsFactors = FALSE)

custom_preds_list <- list()
custom_idx <- 0

# Find all unique CpGs across the three selected models to load only those
all_model_cpgs <- unique(c(
    eur_coefs_df$cpg[eur_coefs_df$cpg != "(Intercept)"],
    afr_coefs_df$cpg[afr_coefs_df$cpg != "(Intercept)"],
    combined_coefs_df$cpg[combined_coefs_df$cpg != "(Intercept)"]
))

# 3a. Predict on EUR Test Set
cat("Loading selected CpGs from EUR binary matrix...\n")
eur_data <- load_selected_cpgs(file.path(data_dir, "clock_combined_full_eur"), all_model_cpgs)
eur_test_mask <- eur_data$sample_ids %in% eur_test_df$sample_id
X_eur_test <- eur_data$X[eur_test_mask, , drop = FALSE]
y_eur_test <- eur_data$y[eur_test_mask]
eur_test_sample_ids <- eur_data$sample_ids[eur_test_mask]

# Free EUR data
rm(eur_data)
gc(verbose = FALSE)

# Generate predictions for all 3 custom clocks on EUR Test set
predict_custom <- function(coefs_df, X_test, y_test, ids, clock_name, test_dataset) {
    intercept <- coefs_df$coefficient[coefs_df$cpg == "(Intercept)"]
    if (length(intercept) == 0) intercept <- 0
    cpg_coefs <- coefs_df %>% filter(cpg != "(Intercept)")
    model_cpgs <- cpg_coefs$cpg
    
    # Match names (prevent ordering issues)
    available <- intersect(model_cpgs, colnames(X_test))
    
    X_pred <- matrix(0, nrow = nrow(X_test), ncol = length(model_cpgs))
    colnames(X_pred) <- model_cpgs
    if (length(available) > 0) {
        X_pred[, available] <- X_test[, available]
    }
    
    preds_raw <- as.numeric(X_pred %*% cpg_coefs$coefficient) + intercept
    preds_inv <- inverse_transform_age(preds_raw)
    
    # Calculate metrics
    mae <- mean(abs(preds_inv - y_test))
    r_val <- cor(preds_inv, y_test, use = "complete.obs")
    cat(sprintf("  %s clock on %s -> MAE: %.4f, R: %.4f\n", clock_name, test_dataset, mae, r_val))
    
    return(data.frame(
        Dataset = rep(test_dataset, length(preds_inv)),
        Clock_Type = rep(clock_name, length(preds_inv)),
        sample_id = ids,
        predicted_age = preds_inv,
        actual_age = y_test,
        stringsAsFactors = FALSE
    ))
}

cat("Generating predictions on EUR Test set...\n")
custom_preds_list[[1]] <- predict_custom(eur_coefs_df, X_eur_test, y_eur_test, eur_test_sample_ids, "EUR", "EUR_Test")
custom_preds_list[[2]] <- predict_custom(afr_coefs_df, X_eur_test, y_eur_test, eur_test_sample_ids, "AFR-Am", "EUR_Test")
custom_preds_list[[3]] <- predict_custom(combined_coefs_df, X_eur_test, y_eur_test, eur_test_sample_ids, "Combined", "EUR_Test")

# Free EUR test matrix
rm(X_eur_test)
gc(verbose = FALSE)

# 3b. Predict on AFR Test Set
cat("Loading selected CpGs from AFR binary matrix...\n")
afr_data <- load_selected_cpgs(file.path(data_dir, "clock_combined_full_afr"), all_model_cpgs)
afr_test_mask <- afr_data$sample_ids %in% afr_test_df$sample_id
X_afr_test <- afr_data$X[afr_test_mask, , drop = FALSE]
y_afr_test <- afr_data$y[afr_test_mask]
afr_test_sample_ids <- afr_data$sample_ids[afr_test_mask]

# Free AFR data
rm(afr_data)
gc(verbose = FALSE)

cat("Generating predictions on AFR Test set...\n")
custom_preds_list[[4]] <- predict_custom(eur_coefs_df, X_afr_test, y_afr_test, afr_test_sample_ids, "EUR", "AFR_Test")
custom_preds_list[[5]] <- predict_custom(afr_coefs_df, X_afr_test, y_afr_test, afr_test_sample_ids, "AFR-Am", "AFR_Test")
custom_preds_list[[6]] <- predict_custom(combined_coefs_df, X_afr_test, y_afr_test, afr_test_sample_ids, "Combined", "AFR_Test")

# Free AFR test matrix
rm(X_afr_test)
gc(verbose = FALSE)

custom_preds_df <- bind_rows(custom_preds_list)

# ---- 4. Combine Custom & Reference Predictions ----
cat("\nCombining with reference clock predictions...\n")
ref_preds_path <- file.path(eval_dir, "reference_clocks_internal_predictions.csv")
if (!file.exists(ref_preds_path)) {
    stop("ERROR: Reference clock predictions file not found. Ensure Phase 1 runs successfully first.")
}
ref_preds_df <- read.csv(ref_preds_path, stringsAsFactors = FALSE)

all_preds_df <- bind_rows(custom_preds_df, ref_preds_df)

# Save combined predictions for convenience
write.csv(all_preds_df, file.path(eval_dir, "all_clocks_predictions.csv"), row.names = FALSE)

# ---- 5. Generate Grid Scatterplots ----

clock_colors <- c(
    "EUR" = "#4DBBD5",
    "AFR-Am" = "#F39B7F",
    "Combined" = "#00A087",
    "Horvath" = "#7C5299",
    "Hannum" = "#C71585",
    "Zhang EN" = "#2E8B57"
)

# Helper function to create a single scatterplot panel
create_panel <- function(df, clock, test_ds) {
    sub_df <- df %>% filter(Clock_Type == clock, Dataset == test_ds)
    
    # Calculate performance metrics for annotation
    mae <- mean(abs(sub_df$predicted_age - sub_df$actual_age))
    r_val <- cor(sub_df$predicted_age, sub_df$actual_age, use = "complete.obs")
    
    label_text <- sprintf("R = %.3f\nMAE = %.2f yrs", r_val, mae)
    
    # Determine titles
    ds_title <- ifelse(test_ds == "EUR_Test", "EUR Test Set", "AFR-Am Test Set")
    panel_title <- sprintf("%s → %s", clock, ds_title)
    
    color_val <- clock_colors[clock]
    
    p <- ggplot(sub_df, aes(x = actual_age, y = predicted_age)) +
        geom_point(color = color_val, alpha = 0.5, size = 1.5) +
        geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "gray50", linewidth = 0.8) +
        # Annotate top left (chronological age ranges from ~24 to ~75, so placing at x=28, y=70 is perfect)
        annotate("text", x = 28, y = 70, label = label_text, hjust = 0, vjust = 1, 
                 size = 3.5, fontface = "bold", color = "black") +
        theme_classic() +
        xlim(20, 80) +
        ylim(20, 80) +
        labs(
            title = panel_title,
            x = "Chronological Age",
            y = "Predicted DNAm Age"
        ) +
        theme(
            panel.border = element_rect(color = "black", fill = NA),
            plot.title = element_text(face = "bold", size = 10, hjust = 0.5),
            axis.title = element_text(size = 9)
        )
    return(p)
}

# Helper function to assemble and save a grid
save_grid <- function(df, clocks, filename, layout_design, width_val, height_val) {
    panels <- list()
    idx <- 0
    for (clock in clocks) {
        idx <- idx + 1
        panels[[idx]] <- create_panel(df, clock, "EUR_Test")
        idx <- idx + 1
        panels[[idx]] <- create_panel(df, clock, "AFR_Test")
    }
    
    # Wrap panels using patchwork
    grid_plot <- wrap_plots(panels, ncol = 2) + 
        plot_layout(design = layout_design)
    
    ggsave(file.path(fig_dir, filename), grid_plot, width = width_val, height = height_val, dpi = 300)
    cat(sprintf("Saved grid to: %s\n", file.path(fig_dir, filename)))
}

cat("\nGenerating scatterplot grids...\n")

# Figure 5: Custom clocks grid (3x2)
save_grid(
    all_preds_df, 
    clocks = c("EUR", "AFR-Am", "Combined"), 
    filename = "Fig5_scatterplots_custom_clocks.pdf", 
    layout_design = NULL, 
    width_val = 8.5, 
    height_val = 11
)

# Figure 6: Reference clocks grid (3x2)
save_grid(
    all_preds_df, 
    clocks = c("Horvath", "Hannum", "Zhang EN"), 
    filename = "Fig6_scatterplots_reference_clocks.pdf", 
    layout_design = NULL, 
    width_val = 8.5, 
    height_val = 11
)

# Figure 7: All clocks combined grid (horizontal landscape layout, 2 rows x 6 columns)
# Row 1: EUR Test Set (for all 6 clocks)
# Row 2: AFR-Am Test Set (for all 6 clocks)
clocks_list <- c("EUR", "AFR-Am", "Combined", "Horvath", "Hannum", "Zhang EN")
panels_horiz <- list()
idx <- 0
for (test_ds in c("EUR_Test", "AFR_Test")) {
    for (clock in clocks_list) {
        idx <- idx + 1
        panels_horiz[[idx]] <- create_panel(all_preds_df, clock, test_ds)
    }
}
grid_plot_horiz <- wrap_plots(panels_horiz, ncol = 6)
ggsave(file.path(fig_dir, "Fig7_scatterplots_all_clocks.pdf"), grid_plot_horiz, width = 20, height = 7, dpi = 300)
ggsave(file.path(fig_dir, "Fig7_scatterplots_all_clocks.png"), grid_plot_horiz, width = 20, height = 7, dpi = 300)
cat("Saved horizontal Fig7 grid to:", file.path(fig_dir, "Fig7_scatterplots_all_clocks.pdf"), "\n")

cat("\nScatterplot generation complete!\n")
