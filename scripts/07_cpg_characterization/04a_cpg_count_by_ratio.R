PROJECT_ROOT <- Sys.getenv("PROJECT_ROOT", unset = ".")  # repo root; see README
# ==============================================================================
# 04a_cpg_count_by_ratio.R
# Counts and plots non-zero CpG count distributions by EUR:AFR ratio
# Supports both ratio-only and ratio + LC clock comparison versions
# ==============================================================================

library(ggplot2)
library(dplyr)
library(tidyr)

cat("===========================================================\n")
cat("  Analysis 1: Non-Zero CpG Count Distributions by Ratio\n")
cat("===========================================================\n\n")

proj_dir <- PROJECT_ROOT
results_dir <- file.path(proj_dir, "results")
fig_dir <- file.path(proj_dir, "results/figures/cpg_characterization")
dir.create(fig_dir, showWarnings = FALSE, recursive = TRUE)

# ---- 1. Load composition coefficients ----
cat("Loading composition v2 coefficients...\n")
comp_coefs <- read.csv(file.path(results_dir, "composition_v2_coefs.csv"), stringsAsFactors = FALSE)

# Filter out intercept and count non-zero CpGs
comp_cpgs <- comp_coefs %>%
    filter(cpg != "(Intercept)") %>%
    group_by(Ratio, Iteration) %>%
    summarise(
        Count = sum(coefficient != 0),
        .groups = "drop"
    ) %>%
    mutate(
        Source = "Composition",
        # Map Ratio to EUR Proportion
        EUR_Proportion = case_when(
            Ratio == "100/0" ~ "1.00",
            Ratio == "75/25" ~ "0.75",
            Ratio == "50/50" ~ "0.50",
            Ratio == "25/75" ~ "0.25",
            Ratio == "0/100" ~ "0.00",
            TRUE ~ Ratio
        )
    )

# ---- 2. Load learning curve coefficients for comparison ----
cat("Loading learning curve v2 coefficients...\n")
lc_coefs <- read.csv(file.path(results_dir, "learning_curve_v2_coefs.csv"), stringsAsFactors = FALSE)

# Filter to EUR and AFR-Am at N=1650
lc_cpgs <- lc_coefs %>%
    filter(cpg != "(Intercept)", N == 1650, Clock_Type %in% c("EUR", "AFR-Am")) %>%
    group_by(Clock_Type, Iteration) %>%
    summarise(
        Count = sum(coefficient != 0),
        .groups = "drop"
    ) %>%
    mutate(
        Source = "Learning Curve",
        EUR_Proportion = ifelse(Clock_Type == "EUR", "EUR Clock\n(N=1650)", "AFR-Am Clock\n(N=1650)")
    )

# ---- 3. Create Version 1: Ratios Only (Matches User's Plot) ----
cat("Generating Version 1: Ratios Only...\n")
ratios_only <- comp_cpgs %>% select(EUR_Proportion, Iteration, Count)
ratios_only$EUR_Proportion <- factor(ratios_only$EUR_Proportion, levels = c("1.00", "0.75", "0.50", "0.25", "0.00"))

# Lavender color for the violins (matching the user's plot)
lavender_color <- "#CAB2D6"

p_ratios <- ggplot(ratios_only, aes(x = EUR_Proportion, y = Count)) +
    geom_violin(fill = lavender_color, color = "black", alpha = 0.8, linewidth = 0.5) +
    geom_boxplot(width = 0.15, fill = "white", color = "black", outlier.size = 0.5, alpha = 0.9) +
    theme_bw() +
    labs(
        title = "Number of Active CpGs Selected by ElasticNet",
        subtitle = "X-axis = Proportion of EUR in N=1650 Pool (K=50 bootstraps)",
        x = "EUR Proportion",
        y = "Number of Non-zero CpGs"
    ) +
    theme(
        plot.title = element_text(face = "bold", size = 13, color = "black", hjust = 0),
        plot.subtitle = element_text(size = 11, color = "black", hjust = 0, margin = margin(b = 10)),
        axis.title = element_text(face = "bold", size = 11, color = "black"),
        axis.text = element_text(size = 10, color = "black"),
        panel.grid.minor = element_blank(),
        panel.grid.major = element_line(color = "gray92"),
        panel.border = element_rect(color = "black", fill = NA)
    )

# Save Ratios Only version as cpg_count_by_ratio_violin.pdf
ggsave(file.path(fig_dir, "cpg_count_by_ratio_violin.pdf"), p_ratios, width = 8, height = 5, dpi = 300)
ggsave(file.path(fig_dir, "cpg_count_by_ratio_violin.png"), p_ratios, width = 8, height = 5, dpi = 300)

# ---- 4. Create Version 2: Ratios + LC Clocks Comparison ----
cat("Generating Version 2: Ratios + LC Clocks Comparison...\n")
combined_all <- bind_rows(
    ratios_only %>% mutate(Type = "Composition"),
    lc_cpgs %>% select(EUR_Proportion, Iteration, Count) %>% mutate(Type = "Learning Curve")
)

# Set levels to order logically from EUR-only to AFR-only
combined_all$EUR_Proportion <- factor(combined_all$EUR_Proportion, levels = c(
    "EUR Clock\n(N=1650)",
    "1.00",
    "0.75",
    "0.50",
    "0.25",
    "0.00",
    "AFR-Am Clock\n(N=1650)"
))

p_combined <- ggplot(combined_all, aes(x = EUR_Proportion, y = Count)) +
    geom_violin(fill = lavender_color, color = "black", alpha = 0.8, linewidth = 0.5) +
    geom_boxplot(width = 0.15, fill = "white", color = "black", outlier.size = 0.5, alpha = 0.9) +
    theme_bw() +
    labs(
        title = "Number of Active CpGs Selected by ElasticNet",
        subtitle = "Comparison of custom clocks and composition ratios at N=1650",
        x = "EUR Proportion / Learning Curve Clock",
        y = "Number of Non-zero CpGs"
    ) +
    theme(
        plot.title = element_text(face = "bold", size = 13, color = "black", hjust = 0),
        plot.subtitle = element_text(size = 11, color = "black", hjust = 0, margin = margin(b = 10)),
        axis.title = element_text(face = "bold", size = 11, color = "black"),
        axis.text = element_text(size = 10, color = "black"),
        panel.grid.minor = element_blank(),
        panel.grid.major = element_line(color = "gray92"),
        panel.border = element_rect(color = "black", fill = NA),
        axis.text.x = element_text(angle = 45, hjust = 1)
    )

# Save Comparison version as cpg_count_by_ratio_violin_with_lc.pdf
ggsave(file.path(fig_dir, "cpg_count_by_ratio_violin_with_lc.pdf"), p_combined, width = 9.5, height = 5.5, dpi = 300)
ggsave(file.path(fig_dir, "cpg_count_by_ratio_violin_with_lc.png"), p_combined, width = 9.5, height = 5.5, dpi = 300)

# ---- 5. Generate summary table CSV ----
cat("Generating summary table CSV...\n")
summary_table <- combined_all %>%
    group_by(EUR_Proportion) %>%
    summarise(
        Mean_CpGs = mean(Count),
        SD_CpGs = ifelse(n() > 1, sd(Count), 0),
        Min_CpGs = min(Count),
        Max_CpGs = max(Count),
        .groups = "drop"
    ) %>%
    rename(Ratio = EUR_Proportion)

write.csv(summary_table, file.path(proj_dir, "results/evaluation/cpg_count_by_ratio_summary.csv"), row.names = FALSE)

cat("Analysis 1 completed successfully!\n")
