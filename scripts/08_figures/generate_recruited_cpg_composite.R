#!/usr/bin/env Rscript
PROJECT_ROOT <- Sys.getenv("PROJECT_ROOT", unset = ".")  # repo root; see README
# ==============================================================================
# generate_recruited_cpg_composite.R
# 3-panel figure, fixed-N AFR composition experiment (0 -> 1 and 0 -> 5 AFR, 50 iterations)
#   Panel A: Ensemble mean change in predicted age from the 0-AFR clock vs. chronological age
#            (same as Panel B of generate_retooling_composite_with_baseline.R)
#   Panel B: Exact Shapley attribution of the change in predicted age by CpG set
#            (retained reweighting, recruited, dropped; total) for EUR and AFR test sets
#            Source: scripts/15_recruited_cpg_shift_attribution.py
#   Panel C: Ancestry alignment of each CpG set's weights: z of 21*sum(w * (AFR - EUR mean))
#            vs. the same weights on 10,000 random CpG sets matched for EUR SD and |r with age|
#            Source: scripts/16_recruited_cpg_ancestry_enrichment.py
# ==============================================================================

suppressPackageStartupMessages({
  library(ggplot2); library(dplyr); library(tidyr); library(patchwork)
})

proj_dir    <- PROJECT_ROOT
results_dir <- file.path(proj_dir, "results/afr_composition_fixed_n")
attr_dir    <- file.path(results_dir, "recruited_attribution")
figs_dir    <- file.path(proj_dir, "Manuscript_Aims_2_3/Generalizable_Methylation_Clocks_Manuscript/main_figs")
dir.create(figs_dir, showWarnings = FALSE, recursive = TRUE)

cohort_cols <- c("EUR Test" = "#3C5488FF", "AFR Test" = "#E64B35FF")
cohort_map  <- c(EUR_Test = "EUR Test", AFR_Test = "AFR Test", EUR = "EUR Test", AFR = "AFR Test")
cond_lab    <- function(k) factor(paste0(k, " AFR Added"), levels = c("1 AFR Added", "5 AFR Added"))

theme_ms <- theme_classic(base_size = 11.5) +
  theme(
    legend.position = "top",
    legend.title = element_text(face = "bold", size = 10),
    legend.text = element_text(size = 9.5),
    legend.margin = margin(b = 2, t = 0),
    strip.background = element_rect(fill = "#F0F2F5", color = NA),
    strip.text = element_text(face = "bold", size = 11),
    axis.text = element_text(size = 10, color = "black"),
    axis.title = element_text(face = "bold", size = 10.5),
    panel.border = element_rect(color = "black", fill = NA, linewidth = 0.5),
    plot.margin = margin(t = 4, r = 10, b = 6, l = 10)
  )

# ------------------------------------------------------------------------------
# Panel A: individual net shift vs. chronological age
# ------------------------------------------------------------------------------
df_indiv <- read.csv(file.path(results_dir, "cpg_net_age_effects_individual_summary.csv"),
                     stringsAsFactors = FALSE)
df_indiv$Cohort <- factor(cohort_map[df_indiv$test_dataset], levels = names(cohort_cols))
df_indiv$afr_factor <- cond_lab(df_indiv$afr_n)

p_a <- ggplot(df_indiv, aes(actual_age, mean_delta_age_from_base, color = Cohort)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey40", linewidth = 0.6) +
  geom_point(alpha = 0.50, size = 1.4) +
  geom_smooth(method = "lm", formula = y ~ x, se = TRUE, linewidth = 0.95, alpha = 0.20) +
  facet_wrap(~ afr_factor, nrow = 1) +
  scale_color_manual(values = cohort_cols) +
  scale_x_continuous(limits = c(18, 82), breaks = seq(20, 80, 20)) +
  scale_y_continuous(limits = c(-6, 14), breaks = seq(-5, 10, 5)) +
  labs(x = "Chronological Age (Years)",
       y = expression(bold("Ensemble Mean "*Delta*"Age from Baseline (Years)")),
       color = "Held-Out Cohort") +
  theme_ms

# ------------------------------------------------------------------------------
# Panel B: Shapley attribution (intercept omitted; |phi_intercept| < 0.02 yr in every iteration)
# ------------------------------------------------------------------------------
comp_lab <- c(phi_retained = "Retained\nCpGs", phi_recruited = "Recruited\nCpGs",
              phi_dropped = "Dropped\nCpGs", delta_pred = "Total\nshift")
it <- read.csv(file.path(attr_dir, "shift_attribution_by_iteration.csv"), stringsAsFactors = FALSE)
stopifnot(max(abs(c(it$EUR_phi_intercept, it$AFR_phi_intercept))) < 0.02)

b_df <- it %>%
  select(iteration, afr_n, matches("^(EUR|AFR)_(phi_(retained|recruited|dropped)|delta_pred)$")) %>%
  pivot_longer(-c(iteration, afr_n), names_to = c("anc", "comp"), names_pattern = "^(EUR|AFR)_(.*)$") %>%
  mutate(comp = factor(comp_lab[comp], levels = comp_lab),
         Cohort = factor(cohort_map[anc], levels = names(cohort_cols)),
         afr_factor = cond_lab(afr_n))
b_sum <- b_df %>% group_by(afr_factor, comp, Cohort) %>%
  summarise(m = mean(value), lo = quantile(value, .025), hi = quantile(value, .975), .groups = "drop")

p_b <- ggplot(b_df, aes(comp, value, color = Cohort)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey40", linewidth = 0.6) +
  geom_vline(xintercept = 3.5, color = "grey80", linewidth = 0.4) +
  geom_point(position = position_jitterdodge(jitter.width = 0.15, dodge.width = 0.65, seed = 1),
             size = 1.0, alpha = 0.35) +
  geom_pointrange(data = b_sum, aes(y = m, ymin = lo, ymax = hi),
                  position = position_dodge(0.65), size = 0.45, linewidth = 0.8) +
  facet_wrap(~ afr_factor, nrow = 1) +
  scale_color_manual(values = cohort_cols) +
  labs(x = NULL, y = expression(bold("Shapley Contribution to "*Delta*"Age (Years)")),
       color = "Held-Out Cohort") +
  theme_ms + theme(legend.position = "none")

# ------------------------------------------------------------------------------
# Panel C: ancestry alignment vs. matched-CpG null
# ------------------------------------------------------------------------------
set_lab <- c(retained = "Retained\nCpGs", recruited = "Recruited\nCpGs", dropped = "Dropped\nCpGs")
enr <- read.csv(file.path(attr_dir, "ancestry_enrichment_vs_background.csv"), stringsAsFactors = FALSE) %>%
  filter(cpg_set %in% names(set_lab)) %>%
  mutate(cpg_set = factor(set_lab[cpg_set], levels = set_lab), afr_factor = cond_lab(afr_n))

p_c <- ggplot(enr, aes(cpg_set, z_shift_matched)) +
  geom_hline(yintercept = 0, color = "grey40", linewidth = 0.4) +
  geom_hline(yintercept = qnorm(.95), linetype = "dashed", color = "grey40", linewidth = 0.6) +
  geom_boxplot(outlier.shape = NA, width = 0.5, linewidth = 0.45, fill = "grey92") +
  annotate("text", x = 3.45, y = qnorm(.95), label = "p = 0.05", vjust = -0.5, hjust = 1, size = 3, color = "grey30") +
  geom_jitter(width = 0.12, height = 0, size = 1.3, pch = 21, color = "black",
              fill = "white", stroke = 0.3, alpha = 0.7) +
  facet_wrap(~ afr_factor, nrow = 1) +
  labs(x = NULL, y = "AFR-Alignment z-Score\n(vs. Matched CpGs)") +
  theme_ms

# ------------------------------------------------------------------------------
# Assemble
# ------------------------------------------------------------------------------
fig <- (p_a / p_b / p_c) +
  plot_layout(ncol = 1, heights = c(1.05, 1, 1)) +
  plot_annotation(tag_levels = "A") &
  theme(plot.tag = element_text(face = "bold", size = 15))

pdf_out <- file.path(figs_dir, "Fig_recruited_cpg_composite.pdf")
png_out <- file.path(figs_dir, "Fig_recruited_cpg_composite.png")
ggsave(pdf_out, fig, width = 8.5, height = 11.5, device = "pdf")
ggsave(png_out, fig, width = 8.5, height = 11.5, dpi = 300)
cat(sprintf("Saved:\n  %s\n  %s\n", pdf_out, png_out))
