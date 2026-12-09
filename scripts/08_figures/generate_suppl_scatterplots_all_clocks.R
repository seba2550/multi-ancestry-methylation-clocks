PROJECT_ROOT <- Sys.getenv("PROJECT_ROOT", unset = ".")  # repo root; see README
# ==============================================================================
# generate_suppl_scatterplots_all_clocks.R
# Generates Supplementary Figure: Predicted DNAm Age vs. Chronological Age
# scatterplots for representative iterations of European, African, and 50/50 clocks,
# plus published reference clocks (Horvath 2013, Hannum 2013, Zhang EN 2019),
# evaluated on held-out European (N = 541) and African (N = 413) test sets.
# Also generates corresponding Supplementary Table of accuracy metrics.
# ==============================================================================

library(dplyr)
library(tidyr)
library(ggplot2)
library(patchwork)

proj_dir <- PROJECT_ROOT
manuscript_dir <- file.path(proj_dir, "Manuscript_Aims_2_3/Generalizable_Methylation_Clocks_Manuscript")
eval_dir <- file.path(proj_dir, "results/evaluation")
suppl_fig_dir <- file.path(manuscript_dir, "supplement/suppl_figs")
suppl_tab_dir <- file.path(manuscript_dir, "supplement/suppl_tabs")
results_fig_dir <- file.path(proj_dir, "results/figures/learning_curve_comparison")

dir.create(suppl_fig_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(suppl_tab_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(results_fig_dir, showWarnings = FALSE, recursive = TRUE)

# ---- Load Empirical Predictions ----
preds_path <- file.path(eval_dir, "all_clocks_predictions.csv")
if (!file.exists(preds_path)) {
  stop(sprintf("ERROR: Predictions file not found: %s", preds_path))
}
all_preds_df <- read.csv(preds_path, stringsAsFactors = FALSE)

# Standardize clock names and dataset labels
clock_order <- c("EUR", "AFR-Am", "Combined", "Horvath", "Hannum", "Zhang EN")
clock_display_names <- c(
  "EUR"      = "European Clock",
  "AFR-Am"   = "African Clock",
  "Combined" = "Combined (50/50) Clock",
  "Horvath"  = "Horvath (2013)",
  "Hannum"   = "Hannum (2013)",
  "Zhang EN" = "Zhang EN (2019)"
)

# Colors matching the manuscript palette
clock_colors <- c(
  "EUR"      = "#3C5488",  # Deep Slate Blue / EUR Clock
  "AFR-Am"   = "#E64B35",  # Coral Red / AFR Clock
  "Combined" = "#00A087",  # Sea Green / Teal 50/50 Clock
  "Horvath"  = "#7C5299",  # Purple Horvath
  "Hannum"   = "#C71585",  # Magenta Hannum
  "Zhang EN" = "#2E8B57"   # Forest Green Zhang EN
)

# Helper function to compute 95% CI for Pearson r using Fisher z-transformation
calc_r_ci <- function(r_val, n) {
  z <- 0.5 * log((1 + r_val) / (1 - r_val))
  se_z <- 1 / sqrt(n - 3)
  z_low <- z - 1.96 * se_z
  z_high <- z + 1.96 * se_z
  r_low <- (exp(2 * z_low) - 1) / (exp(2 * z_low) + 1)
  r_high <- (exp(2 * z_high) - 1) / (exp(2 * z_high) + 1)
  return(c(r_low, r_high))
}

# Helper function to create an individual publication-grade scatterplot panel
create_panel <- function(df, clock_key, test_ds, show_x_title = TRUE, show_y_title = TRUE) {
  sub_df <- df %>% filter(Clock_Type == clock_key, Dataset == test_ds)
  
  n_pts <- nrow(sub_df)
  mae <- mean(abs(sub_df$predicted_age - sub_df$actual_age))
  medae <- median(abs(sub_df$predicted_age - sub_df$actual_age))
  r_val <- cor(sub_df$predicted_age, sub_df$actual_age, use = "complete.obs")
  
  # Format annotation text
  label_text <- sprintf("Pearson r = %.2f\nMAE = %.2f yrs", r_val, mae)
  
  clock_name <- clock_display_names[clock_key]
  ds_title <- ifelse(test_ds == "EUR_Test", "European Test Set", "African Test Set")
  panel_title <- sprintf("%s → %s", clock_name, ds_title)
  
  color_val <- clock_colors[clock_key]
  
  p <- ggplot(sub_df, aes(x = actual_age, y = predicted_age)) +
    # Identity line (y = x)
    geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "gray40", linewidth = 0.7) +
    # Fitted regression line
    geom_smooth(method = "lm", formula = y ~ x, se = FALSE, color = color_val, linewidth = 0.8, alpha = 0.8) +
    # Scatter points
    geom_point(color = color_val, fill = color_val, alpha = 0.45, size = 1.6, stroke = 0.2) +
    # Annotation box top left
    annotate(
      "label", x = 20.5, y = 78.5, label = label_text,
      hjust = 0, vjust = 1, size = 3.2, fontface = "bold",
      color = "black", fill = alpha("white", 0.85), label.size = 0.3, label.padding = unit(0.25, "lines")
    ) +
    coord_fixed(ratio = 1, xlim = c(18, 80), ylim = c(18, 80)) +
    scale_x_continuous(breaks = seq(20, 80, by = 20), limits = c(18, 80)) +
    scale_y_continuous(breaks = seq(20, 80, by = 20), limits = c(18, 80)) +
    theme_classic(base_size = 11) +
    labs(
      title = panel_title,
      x = if (show_x_title) "Chronological Age (Years)" else NULL,
      y = if (show_y_title) "Predicted DNAm Age (Years)" else NULL
    ) +
    theme(
      panel.border = element_rect(color = "black", fill = NA, linewidth = 0.8),
      plot.title = element_text(face = "bold", size = 10, hjust = 0.5, color = "#0F172A", margin = margin(b = 4)),
      axis.text = element_text(size = 9, color = "black"),
      axis.title = element_text(size = 10, face = "bold", color = "black"),
      plot.margin = margin(t = 4, r = 4, b = 4, l = 4)
    )
  return(p)
}

# ==============================================================================
# Layout 1: 6 Rows x 2 Columns Portrait Grid (Best for full vertical page)
# ==============================================================================
cat("\nGenerating 6x2 Portrait Grid...\n")
panels_6x2 <- list()
idx <- 0
for (clock in clock_order) {
  idx <- idx + 1
  panels_6x2[[idx]] <- create_panel(all_preds_df, clock, "EUR_Test", show_x_title = (clock == "Zhang EN"), show_y_title = TRUE)
  idx <- idx + 1
  panels_6x2[[idx]] <- create_panel(all_preds_df, clock, "AFR_Test", show_x_title = (clock == "Zhang EN"), show_y_title = FALSE)
}

grid_6x2 <- wrap_plots(panels_6x2, ncol = 2) +
  plot_annotation(
    title = NULL,
    tag_levels = 'A'
  ) &
  theme(plot.tag = element_text(face = "bold", size = 12))

ggsave(file.path(suppl_fig_dir, "suppl_fig_scatterplots_all_clocks_6x2.pdf"), grid_6x2, width = 8.5, height = 15.5, dpi = 300)
ggsave(file.path(suppl_fig_dir, "suppl_fig_scatterplots_all_clocks_6x2.png"), grid_6x2, width = 8.5, height = 15.5, dpi = 300)

# ==============================================================================
# Layout 2: 3 Rows x 4 Columns Rectangular Grid (Standard publication spread)
# ==============================================================================
cat("Generating 3x4 Rectangular Grid...\n")
# Column 1 & 2: Custom Clocks | Column 3 & 4: Reference Clocks
# Row 1: EUR Clock (EUR Test, AFR Test) | Horvath (EUR Test, AFR Test)
# Row 2: AFR Clock (EUR Test, AFR Test) | Hannum (EUR Test, AFR Test)
# Row 3: Combined Clock (EUR Test, AFR Test) | Zhang EN (EUR Test, AFR Test)

panels_3x4 <- list(
  create_panel(all_preds_df, "EUR", "EUR_Test", show_x_title = FALSE, show_y_title = TRUE),
  create_panel(all_preds_df, "EUR", "AFR_Test", show_x_title = FALSE, show_y_title = FALSE),
  create_panel(all_preds_df, "Horvath", "EUR_Test", show_x_title = FALSE, show_y_title = FALSE),
  create_panel(all_preds_df, "Horvath", "AFR_Test", show_x_title = FALSE, show_y_title = FALSE),
  
  create_panel(all_preds_df, "AFR-Am", "EUR_Test", show_x_title = FALSE, show_y_title = TRUE),
  create_panel(all_preds_df, "AFR-Am", "AFR_Test", show_x_title = FALSE, show_y_title = FALSE),
  create_panel(all_preds_df, "Hannum", "EUR_Test", show_x_title = FALSE, show_y_title = FALSE),
  create_panel(all_preds_df, "Hannum", "AFR_Test", show_x_title = FALSE, show_y_title = FALSE),
  
  create_panel(all_preds_df, "Combined", "EUR_Test", show_x_title = TRUE, show_y_title = TRUE),
  create_panel(all_preds_df, "Combined", "AFR_Test", show_x_title = TRUE, show_y_title = FALSE),
  create_panel(all_preds_df, "Zhang EN", "EUR_Test", show_x_title = TRUE, show_y_title = FALSE),
  create_panel(all_preds_df, "Zhang EN", "AFR_Test", show_x_title = TRUE, show_y_title = FALSE)
)

grid_3x4 <- wrap_plots(panels_3x4, ncol = 4) +
  plot_annotation(
    title = NULL,
    tag_levels = 'A'
  ) &
  theme(plot.tag = element_text(face = "bold", size = 11))

# Default primary supplementary figure
ggsave(file.path(suppl_fig_dir, "suppl_fig_scatterplots_all_clocks.pdf"), grid_3x4, width = 13.5, height = 10.5, dpi = 300)
ggsave(file.path(suppl_fig_dir, "suppl_fig_scatterplots_all_clocks.png"), grid_3x4, width = 13.5, height = 10.5, dpi = 300)
ggsave(file.path(results_fig_dir, "suppl_fig_scatterplots_all_clocks.pdf"), grid_3x4, width = 13.5, height = 10.5, dpi = 300)
ggsave(file.path(results_fig_dir, "suppl_fig_scatterplots_all_clocks.png"), grid_3x4, width = 13.5, height = 10.5, dpi = 300)

# ==============================================================================
# Layout 3: 2 Rows x 6 Columns Landscape Grid
# ==============================================================================
cat("Generating 2x6 Landscape Grid...\n")
panels_2x6 <- list()
idx <- 0
for (test_ds in c("EUR_Test", "AFR_Test")) {
  for (clock in clock_order) {
    idx <- idx + 1
    panels_2x6[[idx]] <- create_panel(
      all_preds_df, clock, test_ds,
      show_x_title = (test_ds == "AFR_Test"),
      show_y_title = (clock == "EUR")
    )
  }
}

grid_2x6 <- wrap_plots(panels_2x6, ncol = 6) +
  plot_annotation(
    title = NULL,
    tag_levels = 'A'
  ) &
  theme(plot.tag = element_text(face = "bold", size = 11))

ggsave(file.path(suppl_fig_dir, "suppl_fig_scatterplots_all_clocks_2x6.pdf"), grid_2x6, width = 19.5, height = 7.2, dpi = 300)
ggsave(file.path(suppl_fig_dir, "suppl_fig_scatterplots_all_clocks_2x6.png"), grid_2x6, width = 19.5, height = 7.2, dpi = 300)

# ==============================================================================
# Layout 4: 2 Rows x 4 Columns Landscape Grid (Subpanels C, D, E, F, I, J, K, L)
# Combined (50/50) + Published Reference Clocks (Horvath, Hannum, Zhang EN)
# ==============================================================================
cat("Generating 2x4 Landscape Grid (Combined + Reference Clocks: C,D,E,F,I,J,K,L)...\n")
subset_clocks <- c("Combined", "Horvath", "Hannum", "Zhang EN")
panels_2x4 <- list()
idx <- 0
for (test_ds in c("EUR_Test", "AFR_Test")) {
  for (clock in subset_clocks) {
    idx <- idx + 1
    panels_2x4[[idx]] <- create_panel(
      all_preds_df, clock, test_ds,
      show_x_title = (test_ds == "AFR_Test"),
      show_y_title = (clock == "Combined")
    )
  }
}

grid_2x4 <- wrap_plots(panels_2x4, ncol = 4) +
  plot_annotation(
    title = NULL,
    tag_levels = 'A'
  ) &
  theme(plot.tag = element_text(face = "bold", size = 11))

# Save 2x4 outputs under standard names in suppl_fig_dir and results_fig_dir
out_2x4_names <- c(
  "suppl_fig_scatterplots_all_clocks_2x4",
  "suppl_fig_scatterplots_2x4",
  "suppl_fig_scatterplots_combined_and_reference_2x4"
)

for (stem in out_2x4_names) {
  ggsave(file.path(suppl_fig_dir, paste0(stem, ".pdf")), grid_2x4, width = 13.2, height = 7.2, dpi = 300)
  ggsave(file.path(suppl_fig_dir, paste0(stem, ".png")), grid_2x4, width = 13.2, height = 7.2, dpi = 300)
  ggsave(file.path(results_fig_dir, paste0(stem, ".pdf")), grid_2x4, width = 13.2, height = 7.2, dpi = 300)
  ggsave(file.path(results_fig_dir, paste0(stem, ".png")), grid_2x4, width = 13.2, height = 7.2, dpi = 300)
}

cat("Saved 2x4 Supplementary Figure assets (.pdf and .png) to supplement/suppl_figs/\n")
cat("Saved Supplementary Figure assets (.pdf and .png) to supplement/suppl_figs/\n")

# ==============================================================================
# Generate Comprehensive Summary Table (LaTeX & CSV)
# ==============================================================================
cat("\nGenerating Accuracy Summary Table...\n")

summary_table_df <- all_preds_df %>%
  group_by(Clock_Type, Dataset) %>%
  summarise(
    N = n(),
    MAE = mean(abs(predicted_age - actual_age)),
    MedAE = median(abs(predicted_age - actual_age)),
    RMSE = sqrt(mean((predicted_age - actual_age)^2)),
    Pearson_R = cor(predicted_age, actual_age),
    Spearman_Rho = cor(predicted_age, actual_age, method = "spearman"),
    Slope = coef(lm(predicted_age ~ actual_age))[2],
    Intercept = coef(lm(predicted_age ~ actual_age))[1],
    .groups = "drop"
  ) %>%
  rowwise() %>%
  mutate(
    R_CI_Low = calc_r_ci(Pearson_R, N)[1],
    R_CI_High = calc_r_ci(Pearson_R, N)[2],
    Clock_Name = clock_display_names[Clock_Type],
    Test_Set_Name = ifelse(Dataset == "EUR_Test", "European Test Set", "African Test Set")
  ) %>%
  ungroup()

# Order by Clock Order then Test Set
summary_table_df$Clock_Type <- factor(summary_table_df$Clock_Type, levels = clock_order)
summary_table_df$Dataset <- factor(summary_table_df$Dataset, levels = c("EUR_Test", "AFR_Test"))
summary_table_df <- summary_table_df %>% arrange(Clock_Type, Dataset)

# Save CSV
csv_tab_path <- file.path(suppl_tab_dir, "suppl_table_representative_clocks_accuracy.csv")
write.csv(summary_table_df, csv_tab_path, row.names = FALSE)
cat("Saved table CSV to:", csv_tab_path, "\n")

# Generate LaTeX booktabs snippet
tex_tab_path <- file.path(suppl_tab_dir, "tabSupplClockAccuracyAll.tex")
tex_content <- paste0(
"\\begin{tabular}{llcccccc}\n",
"\\toprule\n",
"\\textbf{Clock Model} & \\textbf{Evaluation Test Set} & \\textbf{$N$} & \\textbf{Pearson $r$ [95\\% CI]} & \\textbf{Spearman $\\rho$} & \\textbf{MAE (yrs)} & \\textbf{MedAE (yrs)} & \\textbf{RMSE (yrs)} \\\\\n",
"\\midrule\n"
)

curr_clock <- ""
for (i in 1:nrow(summary_table_df)) {
  row <- summary_table_df[i, ]
  clock_lbl <- if (row$Clock_Name != curr_clock) {
    curr_clock <- row$Clock_Name
    paste0("\\multirow{2}{*}{", row$Clock_Name, "}")
  } else {
    ""
  }
  
  tex_content <- paste0(
    tex_content,
    sprintf("%s & %s & %d & %.3f [%.3f, %.3f] & %.3f & %.2f & %.2f & %.2f \\\\\n",
            clock_lbl, row$Test_Set_Name, row$N, row$Pearson_R, row$R_CI_Low, row$R_CI_High,
            row$Spearman_Rho, row$MAE, row$MedAE, row$RMSE)
  )
  
  if (i %% 2 == 0 && i < nrow(summary_table_df)) {
    tex_content <- paste0(tex_content, "\\midrule\n")
  }
}

tex_content <- paste0(tex_content, "\\bottomrule\n\\end{tabular}\n")
writeLines(tex_content, tex_tab_path)
cat("Saved LaTeX table snippet to:", tex_tab_path, "\n")

cat("\n===========================================================\n")
cat("  Scatterplot Figures & Accuracy Table Complete!\n")
cat("===========================================================\n")
