PROJECT_ROOT <- Sys.getenv("PROJECT_ROOT", unset = ".")  # repo root; see README
# ==============================================================================
# 03c_plot_learning_curve_v2.R
# Plots cross-ancestry learning curves (European & African clocks × European & African test sets)
# ==============================================================================

library(ggplot2)
library(dplyr)
library(tidyr)
library(patchwork)

cat("===========================================================\n")
cat("  Plotting Learning Curve v2: Cross-Ancestry Evaluation\n")
cat("===========================================================\n\n")

proj_dir <- PROJECT_ROOT
results_dir <- file.path(proj_dir, "results/evaluation")
fig_dir <- file.path(proj_dir, "results/figures/learning_curve_v2")
manuscript_fig_dir <- file.path(proj_dir, "Manuscript_Aims_2_3/Generalizable_Methylation_Clocks_Manuscript/main_figs")

dir.create(fig_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(manuscript_fig_dir, showWarnings = FALSE, recursive = TRUE)

# ---- Load metrics ----
metrics <- read.csv(file.path(results_dir, "learning_curve_v2_metrics.csv"), stringsAsFactors = FALSE)

# Rename ancestry labels
metrics$Clock_Type <- ifelse(metrics$Clock_Type %in% c("EUR", "European"), "European", "African")
metrics$Clock_Type <- factor(metrics$Clock_Type, levels = c("European", "African"))

metrics$Test_Dataset <- ifelse(metrics$Test_Dataset %in% c("EUR_Test", "EUR Test Set", "European"), "European", "African")
metrics$Test_Dataset <- factor(metrics$Test_Dataset, levels = c("European", "African"))

cat(sprintf("Loaded %d metric rows\n", nrow(metrics)))

# ---- Summarize across bootstrap iterations ----
summary_df <- metrics %>%
    group_by(Clock_Type, Test_Dataset, N) %>%
    summarise(
        mean_MAE = mean(MAE_Inv, na.rm = TRUE),
        se_MAE = sd(MAE_Inv, na.rm = TRUE) / sqrt(n()),
        lower_MAE = quantile(MAE_Inv, 0.025, na.rm = TRUE),
        upper_MAE = quantile(MAE_Inv, 0.975, na.rm = TRUE),
        mean_R = mean(Pearson_R_Inv, na.rm = TRUE),
        se_R = sd(Pearson_R_Inv, na.rm = TRUE) / sqrt(n()),
        lower_R = quantile(Pearson_R_Inv, 0.025, na.rm = TRUE),
        upper_R = quantile(Pearson_R_Inv, 0.975, na.rm = TRUE),
        n_iters = n(),
        .groups = "drop"
    )

# ---- Color scheme: Blue for European trained clock, Red for African trained clock ----
clock_colors <- c(
    "European" = "#377EB8",
    "African" = "#E41A1C"
)

# ---- Y-axis Limits for Pairs ----
mae_ylim <- c(2.0, 12.0)
mae_breaks <- seq(2, 12, by = 2)

r_ylim <- c(0.86, 0.97)
r_breaks <- seq(0.86, 0.96, by = 0.02)

# Custom theme with bold column titles and panel tags
theme_figure2 <- function() {
    theme_classic() +
    theme(
        panel.border = element_rect(color = "black", fill = NA, linewidth = 0.8),
        plot.title = element_text(hjust = 0.5, size = 13, face = "bold"),
        plot.tag = element_text(size = 18, face = "bold"),
        axis.title = element_text(size = 12),
        axis.text.x = element_text(angle = 45, hjust = 1, size = 10),
        axis.text.y = element_text(size = 10),
        legend.title = element_text(size = 12),
        legend.text = element_text(size = 11)
    )
}

# ==============================================================================
# Panel A: MAE Learning Curves (Row 1 - Top of columns get titles)
# ==============================================================================
cat("Generating MAE learning curves...\n")

p1_eur_test <- ggplot(summary_df %>% filter(Test_Dataset == "European"),
       aes(x = N, y = mean_MAE, color = Clock_Type, fill = Clock_Type)) +
    geom_ribbon(aes(ymin = lower_MAE, ymax = upper_MAE), alpha = 0.15, color = NA) +
    geom_line(linewidth = 1.3) +
    geom_point(size = 3.0) +
    scale_color_manual(values = clock_colors) +
    scale_fill_manual(values = clock_colors) +
    scale_x_continuous(breaks = unique(summary_df$N)) +
    scale_y_continuous(limits = mae_ylim, breaks = mae_breaks) +
    theme_figure2() +
    labs(
        title = "Evaluated on European population",
        tag = "A",
        x = "Training Sample Size (N)",
        y = "Mean Absolute Error (Years)",
        color = "Training Population",
        fill = "Training Population"
    )

p1_afr_test <- ggplot(summary_df %>% filter(Test_Dataset == "African"),
       aes(x = N, y = mean_MAE, color = Clock_Type, fill = Clock_Type)) +
    geom_ribbon(aes(ymin = lower_MAE, ymax = upper_MAE), alpha = 0.15, color = NA) +
    geom_line(linewidth = 1.3) +
    geom_point(size = 3.0) +
    scale_color_manual(values = clock_colors) +
    scale_fill_manual(values = clock_colors) +
    scale_x_continuous(breaks = unique(summary_df$N)) +
    scale_y_continuous(limits = mae_ylim, breaks = mae_breaks) +
    theme_figure2() +
    labs(
        title = "Evaluated on African population",
        x = "Training Sample Size (N)",
        y = "Mean Absolute Error (Years)",
        color = "Training Population",
        fill = "Training Population"
    )

p1_combined <- p1_eur_test + p1_afr_test + 
    plot_layout(guides = "collect") &
    theme(legend.position = "bottom")

ggsave(file.path(fig_dir, "Fig1_MAE_overlay.pdf"), p1_combined, width = 14, height = 6.5, dpi = 300)
ggsave(file.path(manuscript_fig_dir, "Fig1_MAE_overlay.pdf"), p1_combined, width = 14, height = 6.5, dpi = 300)

# ==============================================================================
# Panel B: Pearson R Learning Curves (Row 2 - No column titles repeated)
# ==============================================================================
cat("Generating Pearson R learning curves...\n")

p2_eur_test <- ggplot(summary_df %>% filter(Test_Dataset == "European"),
       aes(x = N, y = mean_R, color = Clock_Type, fill = Clock_Type)) +
    geom_ribbon(aes(ymin = lower_R, ymax = upper_R), alpha = 0.15, color = NA) +
    geom_line(linewidth = 1.3) +
    geom_point(size = 3.0) +
    scale_color_manual(values = clock_colors) +
    scale_fill_manual(values = clock_colors) +
    scale_x_continuous(breaks = unique(summary_df$N)) +
    scale_y_continuous(limits = r_ylim, breaks = r_breaks) +
    theme_figure2() +
    labs(
        title = NULL,
        tag = "B",
        x = "Training Sample Size (N)",
        y = "Pearson Correlation (r)",
        color = "Training Population",
        fill = "Training Population"
    )

p2_afr_test <- ggplot(summary_df %>% filter(Test_Dataset == "African"),
       aes(x = N, y = mean_R, color = Clock_Type, fill = Clock_Type)) +
    geom_ribbon(aes(ymin = lower_R, ymax = upper_R), alpha = 0.15, color = NA) +
    geom_line(linewidth = 1.3) +
    geom_point(size = 3.0) +
    scale_color_manual(values = clock_colors) +
    scale_fill_manual(values = clock_colors) +
    scale_x_continuous(breaks = unique(summary_df$N)) +
    scale_y_continuous(limits = r_ylim, breaks = r_breaks) +
    theme_figure2() +
    labs(
        title = NULL,
        x = "Training Sample Size (N)",
        y = "Pearson Correlation (r)",
        color = "Training Population",
        fill = "Training Population"
    )

p2_combined <- p2_eur_test + p2_afr_test + 
    plot_layout(guides = "collect") &
    theme(legend.position = "bottom")

ggsave(file.path(fig_dir, "Fig2_PearsonR_overlay.pdf"), p2_combined, width = 14, height = 6.5, dpi = 300)
ggsave(file.path(manuscript_fig_dir, "Fig2_PearsonR_overlay.pdf"), p2_combined, width = 14, height = 6.5, dpi = 300)

# ==============================================================================
# Combined Figure 2: Single 2x2 multi-panel layout with ONE legend at bottom
# ==============================================================================
cat("Generating Combined Figure 2 (4-panel with single bottom legend)...\n")

p_fig2_combined <- (p1_eur_test + p1_afr_test) / (p2_eur_test + p2_afr_test) +
    plot_layout(guides = "collect") &
    theme(
        legend.position = "bottom",
        legend.direction = "horizontal"
    )

ggsave(file.path(fig_dir, "Fig2_learning_curves_combined.pdf"), p_fig2_combined, width = 14, height = 11, dpi = 300)
ggsave(file.path(fig_dir, "Fig2_learning_curves_combined.png"), p_fig2_combined, width = 14, height = 11, dpi = 300)
ggsave(file.path(manuscript_fig_dir, "Fig2_learning_curves_combined.pdf"), p_fig2_combined, width = 14, height = 11, dpi = 300)
ggsave(file.path(manuscript_fig_dir, "Fig2_learning_curves_combined.png"), p_fig2_combined, width = 14, height = 11, dpi = 300)

# ---- Violin plots (MAE & Pearson R) ----
metrics$N_factor <- as.factor(metrics$N)

p3 <- ggplot(metrics, aes(x = N_factor, y = MAE_Inv, fill = Clock_Type)) +
    geom_violin(position = position_dodge(width = 0.8), alpha = 0.7, color = "black", linewidth = 0.3) +
    geom_boxplot(position = position_dodge(width = 0.8), width = 0.15, alpha = 0.9,
                 outlier.size = 0.5, linewidth = 0.3) +
    facet_wrap(~ Test_Dataset, ncol = 2) +
    scale_fill_manual(values = clock_colors) +
    theme_figure2() +
    labs(
        x = "Training Sample Size (N)",
        y = "Mean Absolute Error (Years)",
        fill = "Training Population"
    ) +
    theme(
        legend.position = "bottom",
        strip.background = element_blank(),
        strip.text = element_text(size = 12)
    )

ggsave(file.path(fig_dir, "Fig3_MAE_violins.pdf"), p3, width = 14, height = 7, dpi = 300)

p4 <- ggplot(metrics, aes(x = N_factor, y = Pearson_R_Inv, fill = Clock_Type)) +
    geom_violin(position = position_dodge(width = 0.8), alpha = 0.7, color = "black", linewidth = 0.3) +
    geom_boxplot(position = position_dodge(width = 0.8), width = 0.15, alpha = 0.9,
                 outlier.size = 0.5, linewidth = 0.3) +
    facet_wrap(~ Test_Dataset, ncol = 2) +
    scale_fill_manual(values = clock_colors) +
    theme_figure2() +
    labs(
        x = "Training Sample Size (N)",
        y = "Pearson Correlation (r)",
        fill = "Training Population"
    ) +
    theme(
        legend.position = "bottom",
        strip.background = element_blank(),
        strip.text = element_text(size = 12)
    )

ggsave(file.path(fig_dir, "Fig4_PearsonR_violins.pdf"), p4, width = 14, height = 7, dpi = 300)

# Save summary metrics table
write.csv(summary_df, file.path(fig_dir, "learning_curve_v2_summary.csv"), row.names = FALSE)

cat(sprintf("\nAll figures saved to: %s\nand %s\n", fig_dir, manuscript_fig_dir))
cat("Plotting complete!\n")
