PROJECT_ROOT <- Sys.getenv("PROJECT_ROOT", unset = ".")  # repo root; see README
# ==============================================================================
# 03c_plot_learning_curve_v2_meqtl.R
# Plots results of meQTL-filtered clocks at N=1650
# ==============================================================================

library(ggplot2)
library(dplyr)
library(tidyr)
library(patchwork)

cat("===========================================================\n")
cat("  Plotting meQTL-Filtered Clocks at N=1650\n")
cat("===========================================================\n\n")

proj_dir <- PROJECT_ROOT
results_dir <- file.path(proj_dir, "results/evaluation")
fig_dir <- file.path(proj_dir, "results/figures/learning_curve_v2_meqtl")
dir.create(fig_dir, showWarnings = FALSE, recursive = TRUE)

# ---- Load metrics ----
metrics <- read.csv(file.path(results_dir, "learning_curve_v2_meqtl_metrics.csv"), stringsAsFactors = FALSE)
metrics$Clock_Type <- factor(metrics$Clock_Type, levels = c("EUR", "AFR-Am"))
metrics$Filter <- factor(metrics$Filter, levels = c("baseline", "uk", "cosmo", "genoa", "union_any"))
metrics$Test_Dataset <- factor(metrics$Test_Dataset, levels = c("EUR_Test", "AFR_Test"),
                                labels = c("EUR Test Set", "AFR-Am Test Set"))

cat(sprintf("Loaded %d metric rows\n", nrow(metrics)))

# ---- Summarize across bootstrap iterations ----
summary_df <- metrics %>%
    group_by(Clock_Type, Filter, Test_Dataset) %>%
    summarise(
        mean_MAE = mean(MAE_Inv, na.rm = TRUE),
        se_MAE = sd(MAE_Inv, na.rm = TRUE) / sqrt(n()),
        lower_MAE = ifelse(n() > 1, quantile(MAE_Inv, 0.025, na.rm = TRUE), MAE_Inv),
        upper_MAE = ifelse(n() > 1, quantile(MAE_Inv, 0.975, na.rm = TRUE), MAE_Inv),
        mean_R = mean(Pearson_R_Inv, na.rm = TRUE),
        se_R = sd(Pearson_R_Inv, na.rm = TRUE) / sqrt(n()),
        lower_R = ifelse(n() > 1, quantile(Pearson_R_Inv, 0.025, na.rm = TRUE), Pearson_R_Inv),
        upper_R = ifelse(n() > 1, quantile(Pearson_R_Inv, 0.975, na.rm = TRUE), Pearson_R_Inv),
        n_iters = n(),
        .groups = "drop"
    )

# ---- Color scheme ----
clock_colors <- c("EUR" = "#4DBBD5", "AFR-Am" = "#F39B7F")

# ==============================================================================
# Figure 1: Filter Comparison at N=1650 (MAE)
# ==============================================================================
cat("Generating Figure 1: MAE comparison across filters...\n")

p1 <- ggplot(summary_df, aes(x = Filter, y = mean_MAE, color = Clock_Type, shape = Clock_Type)) +
    geom_point(position = position_dodge(width = 0.5), size = 3.5, stroke = 1) +
    geom_errorbar(aes(ymin = lower_MAE, ymax = upper_MAE), position = position_dodge(width = 0.5), width = 0.25, linewidth = 0.8) +
    facet_wrap(~ Test_Dataset, ncol = 2) +
    scale_color_manual(values = clock_colors) +
    scale_shape_manual(values = c("EUR" = 16, "AFR-Am" = 17)) +
    theme_classic() +
    labs(
        title = "Epigenetic Age Prediction Error (MAE) at N=1650",
        subtitle = "Comparison of 5 meQTL filter conditions (Mean & 95% bootstrap CI)",
        x = "meQTL Filter Condition",
        y = "Mean Absolute Error (Years)",
        color = "Training Clock",
        shape = "Training Clock"
    ) +
    theme(
        legend.position = "bottom",
        panel.border = element_rect(color = "black", fill = NA, linewidth = 0.8),
        plot.title = element_text(face = "bold", size = 12, hjust = 0.5),
        plot.subtitle = element_text(size = 9, hjust = 0.5),
        axis.text.x = element_text(angle = 45, hjust = 1, face = "bold"),
        strip.background = element_rect(fill = "grey95", color = "black"),
        strip.text = element_text(face = "bold", size = 10)
    )

ggsave(file.path(fig_dir, "Fig1_meqtl_filter_comparison.pdf"), p1, width = 10, height = 5.5, dpi = 300)

# ==============================================================================
# Figure 2: Delta MAE from Baseline (Paired comparison)
# ==============================================================================
cat("Generating Figure 2: Delta MAE from baseline...\n")

# Calculate paired difference per bootstrap iteration
baseline_metrics <- metrics %>%
    filter(Filter == "baseline") %>%
    select(Clock_Type, Iteration, Test_Dataset, MAE_baseline = MAE_Inv, R_baseline = Pearson_R_Inv)

deltas <- metrics %>%
    filter(Filter != "baseline") %>%
    left_join(baseline_metrics, by = c("Clock_Type", "Iteration", "Test_Dataset")) %>%
    mutate(
        delta_MAE = MAE_Inv - MAE_baseline,
        delta_R = Pearson_R_Inv - R_baseline
    )

# Summarize deltas
delta_summary <- deltas %>%
    group_by(Clock_Type, Filter, Test_Dataset) %>%
    summarise(
        mean_delta_MAE = mean(delta_MAE, na.rm = TRUE),
        lower_delta = ifelse(n() > 1, quantile(delta_MAE, 0.025, na.rm = TRUE), delta_MAE),
        upper_delta = ifelse(n() > 1, quantile(delta_MAE, 0.975, na.rm = TRUE), delta_MAE),
        .groups = "drop"
    )

p2 <- ggplot(delta_summary, aes(x = Filter, y = mean_delta_MAE, fill = Clock_Type)) +
    geom_bar(stat = "identity", position = position_dodge(width = 0.8), color = "black", linewidth = 0.3, width = 0.7) +
    geom_errorbar(aes(ymin = lower_delta, ymax = upper_delta), position = position_dodge(width = 0.8), width = 0.2, linewidth = 0.7) +
    geom_hline(yintercept = 0, linetype = "dashed", color = "grey40") +
    facet_wrap(~ Test_Dataset, ncol = 2) +
    scale_fill_manual(values = clock_colors) +
    theme_classic() +
    labs(
        title = "Impact of meQTL CpG Removal on Performance (ΔMAE)",
        subtitle = "Difference in MAE relative to baseline clock (negative values = performance improvement)",
        x = "meQTL Filter Condition",
        y = "Change in MAE (Years)",
        fill = "Training Clock"
    ) +
    theme(
        legend.position = "bottom",
        panel.border = element_rect(color = "black", fill = NA, linewidth = 0.8),
        plot.title = element_text(face = "bold", size = 12, hjust = 0.5),
        plot.subtitle = element_text(size = 9, hjust = 0.5),
        axis.text.x = element_text(angle = 45, hjust = 1, face = "bold"),
        strip.background = element_rect(fill = "grey95", color = "black"),
        strip.text = element_text(face = "bold", size = 10)
    )

ggsave(file.path(fig_dir, "Fig2_meqtl_delta_from_baseline.pdf"), p2, width = 10, height = 5.5, dpi = 300)

# ==============================================================================
# ==============================================================================
# Figure 3: Summary Heatmap of Relative Change in MAE vs Baseline
# ==============================================================================
cat("Generating Figure 3: Summary Heatmaps (Relative to Baseline)...\n")

main_fig_dir <- file.path(proj_dir, "Manuscript_Aims_2_3/Generalizable_Methylation_Clocks_Manuscript/main_figs")

# Load established representative baseline from all_clocks_predictions.csv (Figure 1 heuristic)
all_clocks_pred_file <- file.path(results_dir, "all_clocks_predictions.csv")
if (file.exists(all_clocks_pred_file)) {
    rep_preds <- read.csv(all_clocks_pred_file, stringsAsFactors = FALSE)
    baseline_df <- rep_preds %>%
        filter(Clock_Type %in% c("EUR", "AFR-Am")) %>%
        mutate(
            Test_Dataset = factor(Dataset, levels = c("EUR_Test", "AFR_Test"), labels = c("EUR Test Set", "AFR-Am Test Set")),
            Clock_Type = factor(Clock_Type, levels = c("EUR", "AFR-Am"))
        ) %>%
        group_by(Clock_Type, Test_Dataset) %>%
        summarise(
            baseline_MAE = mean(abs(predicted_age - actual_age)),
            baseline_R = cor(predicted_age, actual_age),
            .groups = "drop"
        )
} else {
    baseline_df <- summary_df %>%
        filter(Filter == "baseline") %>%
        select(Clock_Type, Test_Dataset, baseline_MAE = mean_MAE, baseline_R = mean_R)
}

summary_heatmap_df <- summary_df %>%
    left_join(baseline_df, by = c("Clock_Type", "Test_Dataset")) %>%
    mutate(
        delta_MAE = ifelse(Filter == "baseline", 0, mean_MAE - baseline_MAE),
        Ancestry_Type = case_when(
            (Clock_Type == "EUR" & Test_Dataset == "EUR Test Set") | (Clock_Type == "AFR-Am" & Test_Dataset == "AFR-Am Test Set") ~ "Within Ancestry",
            TRUE ~ "Cross Ancestry"
        ),
        Scenario = case_when(
            Clock_Type == "EUR" & Test_Dataset == "EUR Test Set" ~ "European Clock\n-> European Test",
            Clock_Type == "AFR-Am" & Test_Dataset == "AFR-Am Test Set" ~ "African Clock\n-> African Test",
            Clock_Type == "EUR" & Test_Dataset == "AFR-Am Test Set" ~ "European Clock\n-> African Test",
            Clock_Type == "AFR-Am" & Test_Dataset == "EUR Test Set" ~ "African Clock\n-> European Test"
        )
    )

filter_map <- c(
    "union_any" = "Union Filter",
    "genoa"     = "GENOA Filter",
    "cosmo"     = "COSMO Filter",
    "uk"        = "EPIGEN Filter",
    "baseline"  = "Baseline (No Filter)"
)

# Insert empty factor level between EPIGEN Filter and Baseline (No Filter) to add whitespace separation
y_levels <- c("Union Filter", "GENOA Filter", "COSMO Filter", "EPIGEN Filter", " ", "Baseline (No Filter)")

summary_heatmap_df$Filter_Label <- factor(filter_map[as.character(summary_heatmap_df$Filter)], levels = y_levels)
summary_heatmap_df$Ancestry_Type <- factor(summary_heatmap_df$Ancestry_Type, levels = c("Within Ancestry", "Cross Ancestry"))
summary_heatmap_df$Scenario <- factor(summary_heatmap_df$Scenario, levels = c(
    "European Clock\n-> European Test",
    "African Clock\n-> African Test",
    "European Clock\n-> African Test",
    "African Clock\n-> European Test"
))

summary_heatmap_df <- summary_heatmap_df %>%
    mutate(
        cell_label = ifelse(
            Filter == "baseline",
            sprintf("Baseline MAE: %.2f\n(r = %.2f)", baseline_MAE, baseline_R),
            sprintf("%+.2f yrs\n(r = %.2f)", delta_MAE, mean_R)
        )
    )

# Version 1: Single-Color Relative Gradient (White = Baseline 0, Red = Error Increase)
p3_v1 <- ggplot(summary_heatmap_df, aes(x = Scenario, y = Filter_Label, fill = pmax(0, delta_MAE))) +
    geom_tile(color = "grey80", linewidth = 0.6) +
    geom_text(aes(label = cell_label),
              color = ifelse(summary_heatmap_df$delta_MAE > 5.0, "white", "black"), fontface = "bold", size = 3.5) +
    scale_fill_gradient(low = "#FFFFFF", high = "#B2182B", name = expression(paste(Delta, "MAE vs Baseline (Yrs)"))) +
    scale_y_discrete(drop = FALSE) +
    facet_grid(. ~ Ancestry_Type, scales = "free_x", space = "free_x") +
    theme_minimal(base_size = 12) +
    labs(
        title = NULL,
        subtitle = NULL,
        x = NULL,
        y = "meQTL Filter Condition"
    ) +
    theme(
        panel.grid = element_blank(),
        panel.spacing.x = unit(1.8, "lines"),
        axis.text.x = element_text(face = "bold", size = 9.5, color = "black"),
        axis.text.y = element_text(face = "bold", size = 10, color = "black"),
        axis.title.y = element_text(face = "bold", size = 11, margin = margin(r = 10)),
        strip.background = element_rect(fill = "#E2E8F0", color = "#94A3B8", linewidth = 1),
        strip.text = element_text(face = "bold", size = 13, color = "#0F172A", margin = margin(t = 6, b = 6)),
        legend.title = element_text(face = "bold", size = 10),
        legend.position = "right"
    )

# Version 2: Diverging Relative Gradient (Blue = Error Reduction, White = Baseline, Red = Error Increase)
p3_v2 <- ggplot(summary_heatmap_df, aes(x = Scenario, y = Filter_Label, fill = delta_MAE)) +
    geom_tile(color = "grey80", linewidth = 0.6) +
    geom_text(aes(label = cell_label),
              color = ifelse(abs(summary_heatmap_df$delta_MAE) > 5.0, "white", "black"), fontface = "bold", size = 3.5) +
    scale_fill_gradient2(low = "#2166AC", mid = "#FFFFFF", high = "#B2182B", midpoint = 0,
                         name = expression(paste(Delta, "MAE vs Baseline (Yrs)"))) +
    scale_y_discrete(drop = FALSE) +
    facet_grid(. ~ Ancestry_Type, scales = "free_x", space = "free_x") +
    theme_minimal(base_size = 12) +
    labs(
        title = NULL,
        subtitle = NULL,
        x = NULL,
        y = "meQTL Filter Condition"
    ) +
    theme(
        panel.grid = element_blank(),
        panel.spacing.x = unit(1.8, "lines"),
        axis.text.x = element_text(face = "bold", size = 9.5, color = "black"),
        axis.text.y = element_text(face = "bold", size = 10, color = "black"),
        axis.title.y = element_text(face = "bold", size = 11, margin = margin(r = 10)),
        strip.background = element_rect(fill = "#E2E8F0", color = "#94A3B8", linewidth = 1),
        strip.text = element_text(face = "bold", size = 13, color = "#0F172A", margin = margin(t = 6, b = 6)),
        legend.title = element_text(face = "bold", size = 10),
        legend.position = "right"
    )

ggsave(file.path(fig_dir, "Fig3_meqtl_heatmap.pdf"), p3_v1, width = 10.5, height = 5.5, dpi = 300)
ggsave(file.path(fig_dir, "Fig3_meqtl_heatmap.png"), p3_v1, width = 10.5, height = 5.5, dpi = 300)
ggsave(file.path(fig_dir, "Fig3_meqtl_heatmap_diverging.pdf"), p3_v2, width = 10.5, height = 5.5, dpi = 300)
ggsave(file.path(fig_dir, "Fig3_meqtl_heatmap_diverging.png"), p3_v2, width = 10.5, height = 5.5, dpi = 300)

ggsave(file.path(main_fig_dir, "Fig3_meqtl_heatmap.pdf"), p3_v1, width = 10.5, height = 5.5, dpi = 300)
ggsave(file.path(main_fig_dir, "Fig3_meqtl_heatmap.png"), p3_v1, width = 10.5, height = 5.5, dpi = 300)
ggsave(file.path(main_fig_dir, "Fig3_meqtl_heatmap_diverging.pdf"), p3_v2, width = 10.5, height = 5.5, dpi = 300)
ggsave(file.path(main_fig_dir, "Fig3_meqtl_heatmap_diverging.png"), p3_v2, width = 10.5, height = 5.5, dpi = 300)

# ==============================================================================
# Figure 4: Cross-Ancestry Performance Gap
# Shows MAE(cross-ancestry) - MAE(within-ancestry) for each clock and filter
# ==============================================================================
cat("Generating Figure 4: Cross-ancestry performance gap...\n")

# For each clock + filter + iteration, compute the cross-ancestry gap
# EUR clock: gap = MAE on AFR Test - MAE on EUR Test
# AFR-Am clock: gap = MAE on EUR Test - MAE on AFR Test
gap_eur <- metrics %>%
    filter(Clock_Type == "EUR") %>%
    select(Clock_Type, Filter, Iteration, Test_Dataset, MAE_Inv) %>%
    pivot_wider(names_from = Test_Dataset, values_from = MAE_Inv) %>%
    mutate(cross_gap = `AFR-Am Test Set` - `EUR Test Set`)

gap_afr <- metrics %>%
    filter(Clock_Type == "AFR-Am") %>%
    select(Clock_Type, Filter, Iteration, Test_Dataset, MAE_Inv) %>%
    pivot_wider(names_from = Test_Dataset, values_from = MAE_Inv) %>%
    mutate(cross_gap = `EUR Test Set` - `AFR-Am Test Set`)

gap_all <- bind_rows(gap_eur, gap_afr)

gap_summary <- gap_all %>%
    group_by(Clock_Type, Filter) %>%
    summarise(
        mean_gap = mean(cross_gap, na.rm = TRUE),
        lower_gap = ifelse(n() > 1, quantile(cross_gap, 0.025, na.rm = TRUE), cross_gap),
        upper_gap = ifelse(n() > 1, quantile(cross_gap, 0.975, na.rm = TRUE), cross_gap),
        .groups = "drop"
    )

p4 <- ggplot(gap_summary, aes(x = Filter, y = mean_gap, fill = Clock_Type)) +
    geom_bar(stat = "identity", position = position_dodge(width = 0.8),
             color = "black", linewidth = 0.3, width = 0.7) +
    geom_errorbar(aes(ymin = lower_gap, ymax = upper_gap),
                  position = position_dodge(width = 0.8), width = 0.2, linewidth = 0.7) +
    geom_hline(yintercept = 0, linetype = "dashed", color = "grey40") +
    scale_fill_manual(values = clock_colors) +
    theme_classic() +
    labs(
        title = "Cross-Ancestry Performance Gap at N=1650",
        subtitle = "MAE(cross-ancestry test) − MAE(within-ancestry test), per clock",
        x = "meQTL Filter Condition",
        y = "Cross-Ancestry MAE Gap (Years)",
        fill = "Training Clock"
    ) +
    theme(
        legend.position = "bottom",
        panel.border = element_rect(color = "black", fill = NA, linewidth = 0.8),
        plot.title = element_text(face = "bold", size = 12, hjust = 0.5),
        plot.subtitle = element_text(size = 9, hjust = 0.5),
        axis.text.x = element_text(angle = 45, hjust = 1, face = "bold"),
        strip.text = element_text(face = "bold", size = 10)
    )

ggsave(file.path(fig_dir, "Fig4_cross_ancestry_gap.pdf"), p4, width = 8, height = 5.5, dpi = 300)

# ==============================================================================
# Figure 5: Comprehensive Panel — Absolute MAE by Clock × Test Ancestry
# Grouped by Filter with baseline highlighted, showing all 4 scenarios
# ==============================================================================
cat("Generating Figure 5: Combined performance across ancestries and filters...\n")

# Reshape summary_df to show Clock → Test combinations on x-axis, grouped by filter
combined_df <- summary_df %>%
    mutate(
        Scenario = case_when(
            Clock_Type == "EUR" & Test_Dataset == "EUR Test Set" ~ "EUR→EUR",
            Clock_Type == "EUR" & Test_Dataset == "AFR-Am Test Set" ~ "EUR→AFR",
            Clock_Type == "AFR-Am" & Test_Dataset == "EUR Test Set" ~ "AFR→EUR",
            Clock_Type == "AFR-Am" & Test_Dataset == "AFR-Am Test Set" ~ "AFR→AFR"
        ),
        is_within = case_when(
            Clock_Type == "EUR" & Test_Dataset == "EUR Test Set" ~ "Within-Ancestry",
            Clock_Type == "AFR-Am" & Test_Dataset == "AFR-Am Test Set" ~ "Within-Ancestry",
            TRUE ~ "Cross-Ancestry"
        )
    )

combined_df$Scenario <- factor(combined_df$Scenario,
                                levels = c("EUR→EUR", "EUR→AFR", "AFR→AFR", "AFR→EUR"))

filter_colors <- c(
    "baseline" = "#2C3E50",
    "uk" = "#3498DB",
    "cosmo" = "#27AE60",
    "genoa" = "#E67E22",
    "union_any" = "#E74C3C"
)

p5 <- ggplot(combined_df, aes(x = Scenario, y = mean_MAE, fill = Filter)) +
    geom_bar(stat = "identity", position = position_dodge(width = 0.8),
             color = "black", linewidth = 0.3, width = 0.7) +
    geom_errorbar(aes(ymin = lower_MAE, ymax = upper_MAE),
                  position = position_dodge(width = 0.8), width = 0.15, linewidth = 0.5) +
    scale_fill_manual(values = filter_colors,
                      labels = c("baseline" = "Baseline (no filter)",
                                 "uk" = "UK meQTL filter",
                                 "cosmo" = "COSMO meQTL filter",
                                 "genoa" = "GENOA meQTL filter",
                                 "union_any" = "Union (any) filter")) +
    theme_classic() +
    labs(
        title = "Clock Performance Across Ancestries and meQTL Filters (N=1650)",
        subtitle = "Mean Absolute Error (MAE) for each Clock → Test Set scenario",
        x = "Clock → Test Set",
        y = "Mean Absolute Error (Years)",
        fill = "Filter Condition"
    ) +
    theme(
        legend.position = "bottom",
        legend.text = element_text(size = 8),
        panel.border = element_rect(color = "black", fill = NA, linewidth = 0.8),
        plot.title = element_text(face = "bold", size = 12, hjust = 0.5),
        plot.subtitle = element_text(size = 9, hjust = 0.5),
        axis.text.x = element_text(face = "bold", size = 10),
        strip.text = element_text(face = "bold", size = 10)
    ) +
    # Add vertical separator between within- and cross-ancestry pairs
    annotate("segment", x = 2.5, xend = 2.5, y = -Inf, yend = Inf,
             linetype = "dotted", color = "grey60", linewidth = 0.5)

ggsave(file.path(fig_dir, "Fig5_combined_ancestry_filter.pdf"), p5, width = 12, height = 6, dpi = 300)

# Write summary metrics to CSV
write.csv(summary_df, file.path(fig_dir, "learning_curve_v2_meqtl_summary.csv"), row.names = FALSE)

cat(sprintf("\nAll figures saved to: %s\n", fig_dir))
cat("Plotting complete!\n")
