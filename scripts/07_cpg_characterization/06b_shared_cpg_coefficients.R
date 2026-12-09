#!/usr/bin/env Rscript
PROJECT_ROOT <- Sys.getenv("PROJECT_ROOT", unset = ".")  # repo root; see README
# ==============================================================================
# 06b_shared_cpg_coefficients.R
#
# Compares non-zero CpG coefficients across EUR, AFR-Am, and Combined 50/50
# representative clocks. Produces:
#   1. Pairwise scatter plots of shared coefficients
#   2. Heatmap of core CpGs shared across all three clocks
#   3. Direction concordance summary table
#   4. Grouped barplot for core CpGs
#
# Author: S. Gonzalez
# Date:   June 2026
# ==============================================================================

suppressPackageStartupMessages({
  library(tidyverse)
  library(pheatmap)
  library(RColorBrewer)
})

cat("=============================================================\n")
cat("  06b: Shared CpG Coefficient Analysis\n")
cat("=============================================================\n\n")

# --- Paths -------------------------------------------------------------------
base_dir   <- PROJECT_ROOT
comp_file  <- file.path(base_dir, "results", "composition_v2_coefs.csv")
lc_file    <- file.path(base_dir, "results", "learning_curve_v2_coefs.csv")
fig_dir    <- file.path(base_dir, "results", "figures", "cpg_characterization")
csv_dir    <- file.path(base_dir, "results", "evaluation")

dir.create(fig_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(csv_dir, showWarnings = FALSE, recursive = TRUE)

# --- Color palette ------------------------------------------------------------
pal <- c(
  "EUR"          = "#3C5488FF",
  "Combined"     = "#F39B7FFF",
  "AFR-Am"       = "#E64B35FF",
  "Concordant"   = "#00A087FF",
  "Discordant"   = "#B09C85FF"
)

# --- Load data ----------------------------------------------------------------
cat("[1/6] Loading coefficient files ...\n")
comp_df <- read_csv(comp_file, show_col_types = FALSE)
lc_df   <- read_csv(lc_file,   show_col_types = FALSE)

# --- Extract representative iterations ---------------------------------------
cat("[2/6] Extracting representative iterations ...\n")

# EUR: Clock_Type=="EUR", N==1650, Iteration==29
eur_coefs <- lc_df %>%
  filter(Clock_Type == "EUR", N == 1650, Iteration == 29,
         cpg != "(Intercept)", coefficient != 0) %>%
  select(cpg, coefficient) %>%
  rename(coef_EUR = coefficient)

# AFR-Am: Clock_Type=="AFR-Am", N==1650, Iteration==1
afr_coefs <- lc_df %>%
  filter(Clock_Type == "AFR-Am", N == 1650, Iteration == 1,
         cpg != "(Intercept)", coefficient != 0) %>%
  select(cpg, coefficient) %>%
  rename(coef_AFR = coefficient)

# Combined 50/50: Ratio=="50/50", Iteration==3
comb_coefs <- comp_df %>%
  filter(Ratio == "50/50", Iteration == 3,
         cpg != "(Intercept)", coefficient != 0) %>%
  select(cpg, coefficient) %>%
  rename(coef_Combined = coefficient)

cat("   EUR non-zero CpGs:      ", nrow(eur_coefs), "\n")
cat("   AFR-Am non-zero CpGs:   ", nrow(afr_coefs), "\n")
cat("   Combined non-zero CpGs: ", nrow(comb_coefs), "\n\n")

# --- Compute overlaps ---------------------------------------------------------
cat("[3/6] Computing overlaps ...\n")

eur_afr  <- inner_join(eur_coefs, afr_coefs,  by = "cpg")
eur_comb <- inner_join(eur_coefs, comb_coefs, by = "cpg")
afr_comb <- inner_join(afr_coefs, comb_coefs, by = "cpg")
all_three <- reduce(list(eur_coefs, afr_coefs, comb_coefs),
                    inner_join, by = "cpg")

cat("   EUR ∩ AFR-Am:    ", nrow(eur_afr),  " CpGs\n")
cat("   EUR ∩ Combined:  ", nrow(eur_comb), " CpGs\n")
cat("   AFR-Am ∩ Combined:", nrow(afr_comb), " CpGs\n")
cat("   All three:        ", nrow(all_three), " CpGs\n\n")

# ==============================================================================
# 1. PAIRWISE SCATTER PLOTS
# ==============================================================================
cat("[4/6] Creating pairwise scatter plots ...\n")

scatter_theme <- theme_classic() +
  theme(
    panel.border   = element_rect(colour = "black", fill = NA, linewidth = 0.8),
    plot.title      = element_text(hjust = 0.5, face = "bold", size = 13),
    plot.subtitle   = element_text(hjust = 0.5, size = 10, color = "grey30"),
    legend.position = "bottom"
  )

make_scatter <- function(df, xvar, yvar, label_a, label_b, n_shared, fname) {

  df <- df %>%
    mutate(direction = ifelse(sign(.data[[xvar]]) == sign(.data[[yvar]]),
                              "Concordant", "Discordant"))

  r_val   <- cor(df[[xvar]], df[[yvar]], method = "pearson")
  rho_val <- cor(df[[xvar]], df[[yvar]], method = "spearman")

  p <- ggplot(df, aes(x = .data[[xvar]], y = .data[[yvar]],
                       color = direction)) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "grey60") +
    geom_smooth(aes(group = 1), method = "lm", se = TRUE,
                color = "grey30", linewidth = 0.7, alpha = 0.2) +
    geom_point(size = 2.5, alpha = 0.85) +
    scale_color_manual(values = c("Concordant" = unname(pal["Concordant"]),
                                  "Discordant" = unname(pal["Discordant"])),
                       name = "Direction") +
    labs(
      title    = paste0("Shared CpG Coefficients: ", label_a, " vs. ", label_b,
                         " (N=", n_shared, ")"),
      subtitle = sprintf("Pearson r = %.3f | Spearman rho = %.3f", r_val, rho_val),
      x = paste0("Coefficient (", label_a, ")"),
      y = paste0("Coefficient (", label_b, ")")
    ) +
    scatter_theme

  ggsave(file.path(fig_dir, paste0(fname, ".pdf")), p, width = 7, height = 6)
  ggsave(file.path(fig_dir, paste0(fname, ".png")), p, width = 7, height = 6, dpi = 300)
  cat("   Saved:", fname, ".pdf/.png\n")
}

make_scatter(eur_afr,  "coef_EUR", "coef_AFR",
             "EUR", "AFR-Am", nrow(eur_afr),
             "shared_cpg_scatter_eur_vs_afr")

make_scatter(eur_comb, "coef_EUR", "coef_Combined",
             "EUR", "Combined 50/50", nrow(eur_comb),
             "shared_cpg_scatter_eur_vs_combined")

make_scatter(afr_comb, "coef_AFR", "coef_Combined",
             "AFR-Am", "Combined 50/50", nrow(afr_comb),
             "shared_cpg_scatter_afr_vs_combined")

cat("\n")

# ==============================================================================
# 2. CORE CpGs HEATMAP
# ==============================================================================
cat("[5/6] Creating core CpG coefficient heatmap ...\n")

n_core <- nrow(all_three)

# Build matrix for pheatmap
heat_mat <- all_three %>%
  column_to_rownames("cpg") %>%
  as.matrix()
colnames(heat_mat) <- c("EUR", "AFR-Am", "Combined")

# Determine symmetric color scale limits
max_abs <- max(abs(heat_mat))

# Annotation colors for columns
ann_col <- data.frame(Clock = colnames(heat_mat), row.names = colnames(heat_mat))
ann_colors <- list(Clock = c("EUR"      = unname(pal["EUR"]),
                             "AFR-Am"   = unname(pal["AFR-Am"]),
                             "Combined" = unname(pal["Combined"])))

# Generate heatmap
pdf(file.path(fig_dir, "core34_coefficient_heatmap.pdf"), width = 7, height = 10)
pheatmap(
  heat_mat,
  clustering_distance_rows = "euclidean",
  clustering_method        = "complete",
  cluster_cols             = FALSE,
  color       = colorRampPalette(rev(brewer.pal(11, "RdBu")))(100),
  breaks      = seq(-max_abs, max_abs, length.out = 101),
  border_color = "grey80",
  annotation_col = ann_col,
  annotation_colors = ann_colors,
  main = paste0("Coefficient Comparison for ", n_core, " Core CpGs"),
  fontsize_row = 7,
  fontsize_col = 11
)
dev.off()

png(file.path(fig_dir, "core34_coefficient_heatmap.png"),
    width = 7, height = 10, units = "in", res = 300)
pheatmap(
  heat_mat,
  clustering_distance_rows = "euclidean",
  clustering_method        = "complete",
  cluster_cols             = FALSE,
  color       = colorRampPalette(rev(brewer.pal(11, "RdBu")))(100),
  breaks      = seq(-max_abs, max_abs, length.out = 101),
  border_color = "grey80",
  annotation_col = ann_col,
  annotation_colors = ann_colors,
  main = paste0("Coefficient Comparison for ", n_core, " Core CpGs"),
  fontsize_row = 7,
  fontsize_col = 11
)
dev.off()
cat("   Saved: core34_coefficient_heatmap.pdf/.png\n\n")

# ==============================================================================
# 3. DIRECTION CONCORDANCE SUMMARY TABLE
# ==============================================================================
cat("[6/6] Building concordance summary table ...\n")

concordance_row <- function(df, colA, colB, label) {
  conc <- sum(sign(df[[colA]]) == sign(df[[colB]]))
  disc <- sum(sign(df[[colA]]) != sign(df[[colB]]))
  n    <- nrow(df)

  r_val   <- cor(df[[colA]], df[[colB]], method = "pearson")
  rho_val <- cor(df[[colA]], df[[colB]], method = "spearman")

  # Wilcoxon signed-rank test: do magnitudes differ?
  w_test <- wilcox.test(abs(df[[colA]]), abs(df[[colB]]), paired = TRUE)

  tibble(
    Comparison     = label,
    N_shared       = n,
    N_concordant   = conc,
    N_discordant   = disc,
    Pct_concordant = round(100 * conc / n, 1),
    Pearson_r      = round(r_val, 4),
    Spearman_rho   = round(rho_val, 4),
    Wilcoxon_p     = signif(w_test$p.value, 4)
  )
}

# For all-three we report pairwise stats for each pair within the core set
core_eur_afr  <- all_three %>% select(cpg, coef_EUR, coef_AFR)
core_eur_comb <- all_three %>% select(cpg, coef_EUR, coef_Combined)
core_afr_comb <- all_three %>% select(cpg, coef_AFR, coef_Combined)

concordance_tbl <- bind_rows(
  concordance_row(eur_afr,  "coef_EUR", "coef_AFR",      "EUR ∩ AFR-Am"),
  concordance_row(eur_comb, "coef_EUR", "coef_Combined",  "EUR ∩ Combined"),
  concordance_row(afr_comb, "coef_AFR", "coef_Combined",  "AFR-Am ∩ Combined"),
  concordance_row(core_eur_afr,  "coef_EUR", "coef_AFR",      "All-three (EUR vs AFR-Am)"),
  concordance_row(core_eur_comb, "coef_EUR", "coef_Combined",  "All-three (EUR vs Combined)"),
  concordance_row(core_afr_comb, "coef_AFR", "coef_Combined",  "All-three (AFR-Am vs Combined)")
)

write_csv(concordance_tbl, file.path(csv_dir, "shared_cpg_concordance.csv"))
cat("   Saved: shared_cpg_concordance.csv\n\n")

cat("--- Concordance Table ---\n")
print(as.data.frame(concordance_tbl), row.names = FALSE)
cat("\n")

# ==============================================================================
# 4. PAIRED COEFFICIENT BARPLOT FOR CORE CpGs
# ==============================================================================
cat("Creating core CpG grouped barplot ...\n")

bar_df <- all_three %>%
  pivot_longer(cols = starts_with("coef_"),
               names_to = "Clock", values_to = "coefficient") %>%
  mutate(Clock = recode(Clock,
                        "coef_EUR"      = "EUR",
                        "coef_AFR"      = "AFR-Am",
                        "coef_Combined" = "Combined")) %>%
  mutate(Clock = factor(Clock, levels = c("EUR", "Combined", "AFR-Am")))

# Order CpGs by EUR coefficient
cpg_order <- all_three %>% arrange(coef_EUR) %>% pull(cpg)
bar_df <- bar_df %>% mutate(cpg = factor(cpg, levels = cpg_order))

p_bar <- ggplot(bar_df, aes(x = coefficient, y = cpg, fill = Clock)) +
  geom_col(position = position_dodge(width = 0.75), width = 0.7, alpha = 0.9) +
  geom_vline(xintercept = 0, linetype = "solid", color = "grey40", linewidth = 0.4) +
  scale_fill_manual(values = c("EUR"      = unname(pal["EUR"]),
                                "Combined" = unname(pal["Combined"]),
                                "AFR-Am"   = unname(pal["AFR-Am"]))) +
  labs(
    title = paste0("Coefficient Comparison for ", n_core, " Core CpGs"),
    x     = "Elastic-Net Coefficient",
    y     = NULL,
    fill  = "Clock"
  ) +
  theme_classic() +
  theme(
    panel.border  = element_rect(colour = "black", fill = NA, linewidth = 0.8),
    plot.title    = element_text(hjust = 0.5, face = "bold", size = 13),
    axis.text.y   = element_text(size = 7),
    legend.position = "bottom"
  )

ggsave(file.path(fig_dir, "core34_coefficient_barplot.pdf"),
       p_bar, width = 8, height = 12)
ggsave(file.path(fig_dir, "core34_coefficient_barplot.png"),
       p_bar, width = 8, height = 12, dpi = 300)
cat("   Saved: core34_coefficient_barplot.pdf/.png\n\n")

cat("=============================================================\n")
cat("  06b complete. All figures and tables saved.\n")
cat("=============================================================\n")
