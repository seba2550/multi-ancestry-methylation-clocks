PROJECT_ROOT <- Sys.getenv("PROJECT_ROOT", unset = ".")  # repo root; see README
# ==============================================================================
# generate_fig_training_composition.R
# Training-set ancestry composition experiments (fixed N = 1,650).
#   Main figure (combined, MAE):
#     (A) five-ratio experiment, 100% European -> 100% African
#     (B) African ancestry titration, 0 to 200 African individuals. The 825 AFR
#         and 1,650 AFR titration compositions are not drawn in (B): balanced and
#         African-only training are already shown in (A).
#   Supplement: five-ratio experiment (Pearson r); titration, all ten compositions
#               including 825 and 1,650 AFR ((A) MAE, (B) Pearson r)
#
# Violin colours, main figure: each panel has its own continuous colour scale and
# colour bar. (A) by % African (0 = blue, 50 = grey, 100 = red); (B) by number of
# African individuals (log scale), running only from blue (0) to the grey-purple
# midpoint of the scale (200), since (B) covers <= 12% African. Chosen 2026-11-25
# after lab feedback. Two alternatives are also written to v2/_archive/:
#   *_shared_scale.pdf   one scale (% African) for both panels, so (B) is all blue;
#                        each panel still has a colour bar: (A) 0-100% African,
#                        (B) 0-200 African individuals (linear), showing only the
#                        blue end of the shared scale that (B) covers (<= 12%)
#   *_colorbars_full.pdf as the main figure, but (B) runs the full scale
#                        (0 = blue, 200 = red)
# Supplement (Pearson r) keeps one % African scale with no colour bar.
#
# Titration x-axis labels give only the number of African individuals; the rest
# of the 1,650 are European (stated in the axis title).
#
# Brackets in the five-ratio panels: pairwise Wilcoxon rank-sum tests with Holm
# correction (within test set), shown for significant adjacent pairs.
#
# Sources: results/evaluation/composition_v2_metrics.csv   (scripts/02e_evaluate_composition_v2.R)
#          results/afr_composition_fixed_n/metrics.csv     (scripts/02g_run_afr_composition_fixed_n.py)
# Output:  Generalizable_Methylation_Clocks_Manuscript_v2/{main_figs,supplement/suppl_figs}
# Replaces generate_fig_composition_five_ratios.R and the MAE / Pearson r panels
# of scripts/03l_plot_afr_composition_fixed_n.R for the manuscript.
# ==============================================================================

suppressPackageStartupMessages({
  library(ggplot2); library(dplyr); library(rstatix); library(ggpubr); library(patchwork)
})

proj_dir <- PROJECT_ROOT
ms_dir   <- file.path(proj_dir, "Manuscript_Aims_2_3/Generalizable_Methylation_Clocks_Manuscript_v2")
total_n  <- 1650
test_levels <- c("EUR_Test", "AFR_Test")
test_labels <- c("European Test Set", "African Test Set")

# Shared colour scale: fraction African in training -> blue / grey / red
afr_fraction_color <- function(frac) {
  rgb(colorRamp(c("#4DBBD5", "#9D9DB3", "#F39B7F"))(frac), maxColorValue = 255)
}

# ---- Five-ratio experiment ---------------------------------------------------
ratio_levels <- c("100/0", "75/25", "50/50", "25/75", "0/100")   # EUR/AFR
ratio_afr    <- c(0, 0.25, 0.50, 0.75, 1)
ratio_labels <- c("100% European\n0% African", "75% European\n25% African", "50% European\n50% African",
                  "25% European\n75% African", "0% European\n100% African")

ratios <- read.csv(file.path(proj_dir, "results/evaluation/composition_v2_metrics.csv"), stringsAsFactors = FALSE) %>%
  transmute(Composition = factor(Ratio, levels = ratio_levels, labels = ratio_labels),
            Test_Set = factor(Test_Dataset, levels = test_levels, labels = test_labels),
            MAE = MAE_Inv, Pearson_R = Pearson_R_Inv)
stopifnot(!any(is.na(ratios$Composition)), all(table(ratios$Composition, ratios$Test_Set) == 50))
ratio_colors <- setNames(afr_fraction_color(ratio_afr), ratio_labels)

# ---- Titration ---------------------------------------------------------------
titration <- read.csv(file.path(proj_dir, "results/afr_composition_fixed_n/metrics.csv"), stringsAsFactors = FALSE)
stopifnot(all(titration$AFR_N + titration$EUR_N == total_n))
afr_counts <- sort(unique(titration$AFR_N))
count_labels <- format(afr_counts, big.mark = ",", trim = TRUE)
titration_xlab <- "African Individuals in Training (of N = 1,650; Remainder European)"
flat_x <- theme(axis.text.x = element_text(angle = 0, hjust = 0.5, vjust = 1, size = 10.5, color = "black"))
titration <- titration %>%
  mutate(Composition = factor(AFR_N, levels = afr_counts, labels = count_labels),
         Test_Set = factor(Test_Dataset, levels = test_levels, labels = test_labels))
titration_colors <- setNames(afr_fraction_color(afr_counts / total_n), count_labels)

# Titration compositions left out of the main MAE panel (shown in the five-ratio panel)
main_excluded_afr <- c(825, 1650)
stopifnot(all(main_excluded_afr %in% afr_counts))

# ---- Plotting ----------------------------------------------------------------
theme_fig <- theme_classic(base_size = 12) +
  theme(legend.position = "none",
        panel.border = element_rect(color = "black", fill = NA, linewidth = 0.8),
        strip.background = element_rect(fill = "#E2E8F0", color = "#94A3B8", linewidth = 0.8),
        strip.text = element_text(face = "bold", size = 11, color = "#0F172A", margin = margin(t = 5, b = 5)),
        axis.text.x = element_text(angle = 30, hjust = 1, vjust = 1, size = 10, color = "black", lineheight = 0.9),
        axis.text.y = element_text(size = 10, color = "black"),
        axis.title = element_text(size = 11.5, face = "bold"),
        panel.spacing = unit(1.5, "lines"),
        plot.margin = margin(t = 10, r = 15, b = 10, l = 10),
        plot.tag = element_text(face = "bold", size = 16))

adjacent_brackets <- function(df, metric) {
  lv <- setNames(seq_along(levels(df$Composition)), levels(df$Composition))
  df %>% group_by(Test_Set) %>%
    wilcox_test(as.formula(paste(metric, "~ Composition")), p.adjust.method = "holm") %>%
    add_significance() %>%
    mutate(xmin = lv[group1], xmax = lv[group2]) %>%
    filter(p.adj < 0.05, abs(xmax - xmin) == 1) %>%
    rowwise() %>%
    mutate(y.position = {
      d <- df[df$Test_Set == Test_Set, ]
      max(d[[metric]][d$Composition %in% c(group1, group2)]) + 0.04 * diff(range(d[[metric]]))
    }) %>% ungroup()
}

# Violin + box for compositions with more than one clock; every clock drawn as a point
# colors: named vector for a discrete fill, or a continuous fill scale (with fill_var)
composition_plot <- function(df, metric, ylab, colors, brackets = FALSE, fill_var = "Composition",
                             xlab = "Training Set Composition (of N = 1,650)") {
  df <- droplevels(df)
  dist_df <- df %>% group_by(Composition, Test_Set) %>% filter(n() > 1) %>% ungroup()
  fill_scale <- if (inherits(colors, "Scale")) colors else scale_fill_manual(values = colors)
  p <- ggplot(df, aes(Composition, .data[[metric]], fill = .data[[fill_var]])) +
    geom_violin(data = dist_df, alpha = 0.75, color = "black", linewidth = 0.4, scale = "width", width = 0.75) +
    geom_boxplot(data = dist_df, width = 0.18, alpha = 0.9, outlier.shape = NA, linewidth = 0.4,
                 fill = "white", color = "black") +
    geom_point(position = position_jitter(width = 0.08, height = 0, seed = 1),
               shape = 21, size = 1.7, stroke = 0.3, alpha = 0.78, color = "black") +
    facet_wrap(~ Test_Set, ncol = 2, scales = "free_y") +
    scale_x_discrete(drop = FALSE) +
    fill_scale +
    labs(x = xlab, y = ylab) + theme_fig
  if (brackets) {
    br <- adjacent_brackets(df, metric)
    if (nrow(br) > 0)
      p <- p + stat_pvalue_manual(br, label = "p.adj.signif", tip.length = 0.01, step.increase = 0,
                                  size = 3.5, bracket.size = 0.4, hide.ns = TRUE)
  }
  p
}

mae_lab <- "Mean Absolute Error (Years)"
r_lab   <- "Pearson Correlation (r)"

# ---- Main figure: (A) five ratios, (B) titration 0-200 AFR -------------------
scale_cols <- c("#4DBBD5", "#9D9DB3", "#F39B7F")
bar <- guide_colourbar(frame.colour = "black", ticks.colour = "black",
                       barheight = unit(5.5, "cm"), barwidth = unit(0.5, "cm"))
legend_theme <- theme(legend.position = "right", legend.title = element_text(size = 10, face = "bold"),
                      legend.text = element_text(size = 9))
ratios_pct <- mutate(ratios, AFR_Pct = 100 * ratio_afr[as.integer(Composition)])
titration_main <- filter(titration, !AFR_N %in% main_excluded_afr)
b_counts <- sort(unique(titration_main$AFR_N))

scale_a <- scale_fill_gradientn(colours = scale_cols, limits = c(0, 100), breaks = seq(0, 100, 25),
                                name = "African\nindividuals\nin training\n(%)", guide = bar)
scale_b <- function(cols) scale_fill_gradientn(colours = cols, limits = range(b_counts), breaks = b_counts,
                                               transform = "log1p",
                                               name = "African\nindividuals\nin training\n(N)", guide = bar)
p_a_bar <- composition_plot(ratios_pct, "MAE", mae_lab, scale_a, brackets = TRUE, fill_var = "AFR_Pct") + legend_theme
make_b  <- function(colors, fill_var) composition_plot(titration_main, "MAE", mae_lab, colors,
                                                       fill_var = fill_var, xlab = titration_xlab) + flat_x
two_panel <- function(top, bottom) (top / bottom) + plot_annotation(tag_levels = "A")

p_main       <- two_panel(p_a_bar, make_b(scale_b(scale_cols[1:2]), "AFR_N") + legend_theme)
p_alt_full   <- two_panel(p_a_bar, make_b(scale_b(scale_cols), "AFR_N") + legend_theme)
# Shared-scale colour bar for (B): N African mapped onto the same % African scale as (A)
scale_b_shared <- scale_fill_gradientn(colours = afr_fraction_color(seq(0, max(b_counts), length.out = 50) / total_n),
                                       limits = c(0, max(b_counts)), breaks = seq(0, max(b_counts), 50),
                                       name = "African\nindividuals\nin training\n(N)", guide = bar)
p_alt_shared <- two_panel(p_a_bar, make_b(scale_b_shared, "AFR_N") + legend_theme)

out_main   <- file.path(ms_dir, "main_figs/fig_training_composition_mae.pdf")
out_supp_r <- file.path(ms_dir, "supplement/suppl_figs/suppl_fig_composition_five_ratios_pearson_r.pdf")
out_supp_t <- file.path(ms_dir, "supplement/suppl_figs/suppl_fig_afr_titration_mae_pearson_r.pdf")

ggsave(out_main, p_main, width = 12, height = 11)
ggsave(file.path(ms_dir, "_archive/fig_training_composition_mae_colorbars_full.pdf"), p_alt_full, width = 12, height = 11)
ggsave(file.path(ms_dir, "_archive/fig_training_composition_mae_shared_scale.pdf"), p_alt_shared, width = 12, height = 11)
ggsave(out_supp_r, composition_plot(ratios, "Pearson_R", r_lab, ratio_colors, brackets = TRUE),
       width = 11, height = 5.8)
supp_t <- function(metric, ylab) composition_plot(titration, metric, ylab, titration_colors, xlab = titration_xlab) + flat_x
ggsave(out_supp_t, two_panel(supp_t("MAE", mae_lab), supp_t("Pearson_R", r_lab)), width = 14, height = 12)
cat("Saved:\n ", out_main, "\n ", out_supp_r, "\n ", out_supp_t, "\n")
