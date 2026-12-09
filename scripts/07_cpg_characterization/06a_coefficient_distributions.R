#!/usr/bin/env Rscript
PROJECT_ROOT <- Sys.getenv("PROJECT_ROOT", unset = ".")  # repo root; see README
# =============================================================================
# 06a_coefficient_distributions.R
#
# Characterize the distribution of Elastic Net coefficients across custom
# epigenetic clocks (EUR, AFR-Am, Combined 50/50).
#
# Inputs:
#   results/composition_v2_coefs.csv
#   results/learning_curve_v2_coefs.csv
#
# Outputs:
#   results/figures/cpg_characterization/coefficient_density_overlay.{pdf,png}
#   results/figures/cpg_characterization/coefficient_top20_lollipop.{pdf,png}
#   results/evaluation/coefficient_summary_stats.csv
# =============================================================================

library(tidyverse)

# ── Paths ────────────────────────────────────────────────────────────────────
base_dir <- PROJECT_ROOT
fig_dir  <- file.path(base_dir, "results/figures/cpg_characterization")
csv_dir  <- file.path(base_dir, "results/evaluation")
dir.create(fig_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(csv_dir, showWarnings = FALSE, recursive = TRUE)

# ── Color palette ────────────────────────────────────────────────────────────
clock_colors <- c(
  "EUR"            = "#3C5488FF",
  "Combined 50/50" = "#F39B7FFF",
  "AFR-Am"         = "#E64B35FF"
)

# ── Load data ────────────────────────────────────────────────────────────────
cat("Loading coefficient data...\n")

comp_coefs <- read_csv(
  file.path(base_dir, "results/composition_v2_coefs.csv"),
  show_col_types = FALSE
)
lc_coefs <- read_csv(
  file.path(base_dir, "results/learning_curve_v2_coefs.csv"),
  show_col_types = FALSE
)

cat("  composition_v2_coefs.csv :", nrow(comp_coefs), "rows\n")
cat("  learning_curve_v2_coefs.csv:", nrow(lc_coefs), "rows\n")

# ── Extract representative iterations ────────────────────────────────────────
cat("\nExtracting representative iterations...\n")

eur_coefs <- lc_coefs %>%
  filter(Clock_Type == "EUR", N == 1650, Iteration == 29) %>%
  filter(cpg != "(Intercept)", coefficient != 0) %>%
  mutate(Clock = "EUR") %>%
  select(Clock, cpg, coefficient)

afram_coefs <- lc_coefs %>%
  filter(Clock_Type == "AFR-Am", N == 1650, Iteration == 1) %>%
  filter(cpg != "(Intercept)", coefficient != 0) %>%
  mutate(Clock = "AFR-Am") %>%
  select(Clock, cpg, coefficient)

combined_coefs <- comp_coefs %>%
  filter(Ratio == "50/50", Iteration == 3) %>%
  filter(cpg != "(Intercept)", coefficient != 0) %>%
  mutate(Clock = "Combined 50/50") %>%
  select(Clock, cpg, coefficient)

cat("  EUR:            ", nrow(eur_coefs), "non-zero CpGs\n")
cat("  AFR-Am:         ", nrow(afram_coefs), "non-zero CpGs\n")
cat("  Combined 50/50: ", nrow(combined_coefs), "non-zero CpGs\n")

# Combine
all_coefs <- bind_rows(eur_coefs, afram_coefs, combined_coefs) %>%
  mutate(Clock = factor(Clock, levels = c("EUR", "Combined 50/50", "AFR-Am")))

cat("\nTotal combined rows:", nrow(all_coefs), "\n")

# ── Shared theme ─────────────────────────────────────────────────────────────
theme_coef <- theme_classic() +
  theme(
    panel.border    = element_rect(colour = "black", fill = NA, linewidth = 0.5),
    plot.title      = element_text(face = "bold", hjust = 0.5, size = 14),
    plot.subtitle   = element_text(hjust = 0.5, size = 10, colour = "grey40"),
    strip.background = element_rect(fill = "grey95", colour = "black"),
    strip.text       = element_text(face = "bold", size = 11)
  )

# =============================================================================
# 1. Density Overlay Plot
# =============================================================================
cat("\n── Creating density overlay plot ──\n")

clock_means <- all_coefs %>%
  group_by(Clock) %>%
  summarise(mean_coef = mean(coefficient), .groups = "drop")

cat("  Clock means:\n")
print(clock_means)

p_density <- ggplot(all_coefs, aes(x = coefficient, fill = Clock, colour = Clock)) +
  geom_density(alpha = 0.35, linewidth = 0.6) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "black", linewidth = 0.5) +
  geom_vline(
    data = clock_means,
    aes(xintercept = mean_coef, colour = Clock),
    linetype = "dashed", linewidth = 0.7
  ) +
  scale_fill_manual(values = clock_colors) +
  scale_colour_manual(values = clock_colors) +
  labs(
    title = "Distribution of Elastic Net Coefficients Across Custom Clocks",
    x     = "Coefficient Value",
    y     = "Density",
    fill  = "Clock",
    colour = "Clock"
  ) +
  theme_coef

ggsave(file.path(fig_dir, "coefficient_density_overlay.pdf"),
       p_density, width = 8, height = 5.5)
ggsave(file.path(fig_dir, "coefficient_density_overlay.png"),
       p_density, width = 8, height = 5.5, dpi = 300)

cat("  Saved coefficient_density_overlay.pdf/.png\n")

# =============================================================================
# 2. Top-20 Ranked Lollipop Plots
# =============================================================================
cat("\n── Creating top-20 lollipop plots ──\n")

sign_colors <- c("Positive" = "#00A087FF", "Negative" = "#7E6148FF")

top20 <- all_coefs %>%
  mutate(abs_coef = abs(coefficient)) %>%
  group_by(Clock) %>%
  slice_max(order_by = abs_coef, n = 20) %>%
  ungroup() %>%
  mutate(
    sign  = ifelse(coefficient > 0, "Positive", "Negative"),
    # Create a unique label for ordering within each facet
    cpg_clock = paste(Clock, cpg, sep = "___")
  ) %>%
  arrange(Clock, abs_coef) %>%
  mutate(cpg_clock = factor(cpg_clock, levels = cpg_clock))

p_lollipop <- ggplot(top20, aes(x = abs_coef, y = cpg_clock, colour = sign)) +
  geom_segment(aes(x = 0, xend = abs_coef, y = cpg_clock, yend = cpg_clock),
               colour = "grey60", linewidth = 0.4) +
  geom_point(size = 2.5) +
  facet_wrap(~ Clock, ncol = 1, scales = "free_y") +
  scale_colour_manual(values = sign_colors, name = "Coefficient Sign") +
  scale_y_discrete(labels = function(x) gsub("^.*___", "", x)) +
  labs(
    title = "Top 20 CpGs by Absolute Coefficient Magnitude",
    x     = "Absolute Coefficient",
    y     = NULL
  ) +
  theme_coef +
  theme(
    axis.text.y = element_text(size = 7)
  )

ggsave(file.path(fig_dir, "coefficient_top20_lollipop.pdf"),
       p_lollipop, width = 10, height = 10)
ggsave(file.path(fig_dir, "coefficient_top20_lollipop.png"),
       p_lollipop, width = 10, height = 10, dpi = 300)

cat("  Saved coefficient_top20_lollipop.pdf/.png\n")

# =============================================================================
# 3. Summary Statistics Table
# =============================================================================
cat("\n── Computing summary statistics ──\n")

summary_stats <- all_coefs %>%
  group_by(Clock) %>%
  summarise(
    N_CpGs       = n(),
    mean         = mean(coefficient),
    median       = median(coefficient),
    SD           = sd(coefficient),
    min          = min(coefficient),
    max          = max(coefficient),
    n_positive   = sum(coefficient > 0),
    n_negative   = sum(coefficient < 0),
    pct_positive = round(100 * sum(coefficient > 0) / n(), 2),
    .groups      = "drop"
  )

write_csv(summary_stats, file.path(csv_dir, "coefficient_summary_stats.csv"))
cat("  Saved coefficient_summary_stats.csv\n\n")

cat("── Summary Statistics ──\n")
print(as.data.frame(summary_stats), row.names = FALSE)

cat("\n✓ 06a_coefficient_distributions.R complete.\n")
