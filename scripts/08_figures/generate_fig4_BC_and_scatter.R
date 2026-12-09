PROJECT_ROOT <- Sys.getenv("PROJECT_ROOT", unset = ".")  # repo root; see README
# ==============================================================================
# generate_fig4_BC_and_scatter.R
#
# Generates revised Figure 4 Panels B & C:
#   Panel B: MAE comparison (50/50 Combined vs reference clocks) — y-axis cut at 15,
#            with asterisk for off-chart Hannum on Admixed Replication Set,
#            and a proper legend for dot shapes/colors replacing text-repel arrows.
#   Panel C: Pearson R comparison — same legend treatment.
#
# Also generates: full_combined_vs_external_scatter_controls.pdf
#   Scatterplots of predicted vs chronological age for all 4 clocks on MAGENTA controls.
#
# Data sources (all real empirical data):
#   - composition_v2_metrics.csv        (50/50 violin distributions)
#   - reference_clocks_internal_metrics.csv  (EUR + AFR reference clock single points)
#   - magenta_evaluation_metrics.csv    (MAGENTA controls metrics for all clocks)
# ==============================================================================

suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(patchwork)
  library(readxl)
  library(methylclock)
  library(methylclockData)
})

cat("===========================================================\n")
cat("  Generating revised Fig 4 Panels B & C + Scatter Controls\n")
cat("===========================================================\n\n")

proj_dir     <- PROJECT_ROOT
results_dir  <- file.path(proj_dir, "results/evaluation")
fig_dir      <- file.path(proj_dir, "results/figures/composition_v2")
main_fig_dir <- file.path(proj_dir, "Manuscript_Aims_2_3/Generalizable_Methylation_Clocks_Manuscript/main_figs")

dir.create(fig_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(main_fig_dir, showWarnings = FALSE, recursive = TRUE)

# ==============================================================================
# 1. LOAD DATA
# ==============================================================================

# ---- 1a. 50/50 composition metrics (violin data) ----
metrics_path <- file.path(results_dir, "composition_v2_metrics.csv")
if (!file.exists(metrics_path)) stop("composition_v2_metrics.csv not found at: ", metrics_path)
metrics <- read.csv(metrics_path, stringsAsFactors = FALSE)

# Define 3-level Test_Dataset factor
test_dataset_levels <- c("European Test Set", "African Test Set", "Admixed Replication Set")

# Filter to only 50/50 for panels B & C
metrics_5050 <- metrics %>%
  filter(Ratio == "50/50") %>%
  mutate(
    Test_Dataset = factor(
      ifelse(Test_Dataset == "EUR_Test", "European Test Set", "African Test Set"),
      levels = test_dataset_levels
    )
  )

cat(sprintf("  50/50 violin data: %d rows\n", nrow(metrics_5050)))

# ---- 1b. Internal reference clock metrics (EUR + AFR test sets) ----
ref_metrics_path <- file.path(results_dir, "reference_clocks_internal_metrics.csv")
ref_metrics <- read.csv(ref_metrics_path, stringsAsFactors = FALSE)
ref_metrics <- ref_metrics %>%
  mutate(
    Test_Dataset = factor(
      ifelse(Dataset == "EUR_Test", "European Test Set", "African Test Set"),
      levels = test_dataset_levels
    ),
    Clock_Label = case_when(
      Clock_Type %in% c("Zhang EN", "EN") ~ "Zhang EN (2019)",
      Clock_Type == "Horvath"              ~ "Horvath (2013)",
      Clock_Type == "Hannum"               ~ "Hannum (2013)",
      TRUE                                 ~ Clock_Type
    )
  ) %>%
  rename(Pearson_R = Pearson_R)

cat(sprintf("  Internal reference metrics: %d rows\n", nrow(ref_metrics)))

# ---- 1c. MAGENTA controls metrics (Admixed Replication Set) ----
magenta_metrics_path <- file.path(
  proj_dir, "Aim_2_v2/two_clock_methylation/full_dataset_analysis/results/magenta_evaluation_metrics.csv"
)
magenta_df <- read.csv(magenta_metrics_path, stringsAsFactors = FALSE)

magenta_controls <- magenta_df %>%
  filter(Dataset == "Controls Only") %>%
  mutate(
    Test_Dataset = factor("Admixed Replication Set", levels = test_dataset_levels),
    Clock_Label = case_when(
      Clock == "Zhang EN"  ~ "Zhang EN (2019)",
      Clock == "Horvath"   ~ "Horvath (2013)",
      Clock == "Hannum"    ~ "Hannum (2013)",
      Clock == "Combined"  ~ "Combined 50/50",
      TRUE                 ~ Clock
    )
  )

cat(sprintf("  MAGENTA Controls: %d clocks\n", nrow(magenta_controls)))

# Separate reference clocks from combined clock on MAGENTA
magenta_ref <- magenta_controls %>%
  filter(Clock_Label != "Combined 50/50") %>%
  select(Test_Dataset, Clock_Label, MAE, Pearson_r) %>%
  rename(Pearson_R = Pearson_r)

magenta_combined <- magenta_controls %>%
  filter(Clock_Label == "Combined 50/50")

# Append MAGENTA reference clocks to ref_metrics
ref_metrics <- bind_rows(
  ref_metrics %>% select(Test_Dataset, Clock_Label, MAE, Pearson_R),
  magenta_ref
)

# MAGENTA Combined point (diamond shape)
magenta_combined_point <- data.frame(
  Test_Dataset = factor("Admixed Replication Set", levels = test_dataset_levels),
  MAE = magenta_combined$MAE,
  Pearson_R = magenta_combined$Pearson_r,
  Clock_Label = "Combined 50/50",
  stringsAsFactors = FALSE
)

# ---- Summary of 50/50 clock across EUR + AFR ----
summary_5050 <- metrics_5050 %>%
  group_by(Test_Dataset) %>%
  summarise(
    MAE = mean(MAE_Inv, na.rm = TRUE),
    Pearson_R = mean(Pearson_R_Inv, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  mutate(Clock_Label = "Combined 50/50")


# ==============================================================================
# 2. BUILD PANELS B & C
# ==============================================================================

# ---- Color and shape maps ----
clock_label_levels <- c("Combined 50/50", "Zhang EN (2019)", "Horvath (2013)", "Hannum (2013)")

ref_colors_map <- c(
  "Combined 50/50"  = "#707080",
  "Zhang EN (2019)" = "#2E8B57",
  "Horvath (2013)"  = "#7C5299",
  "Hannum (2013)"   = "#C71585"
)

# Shape map: diamonds for Combined 50/50, circles for references
ref_shapes_map <- c(
  "Combined 50/50"  = 18,   # diamond
  "Zhang EN (2019)" = 16,   # filled circle
  "Horvath (2013)"  = 16,   # filled circle
  "Hannum (2013)"   = 16    # filled circle
)

# 50/50 medians on EUR and AFR test sets for diamond overlay
median_5050_mae <- metrics_5050 %>%
  group_by(Test_Dataset) %>%
  summarise(MAE = median(MAE_Inv, na.rm = TRUE), .groups = "drop") %>%
  mutate(Clock_Label = factor("Combined 50/50", levels = clock_label_levels))

median_5050_r <- metrics_5050 %>%
  group_by(Test_Dataset) %>%
  summarise(Pearson_R = median(Pearson_R_Inv, na.rm = TRUE), .groups = "drop") %>%
  mutate(Clock_Label = factor("Combined 50/50", levels = clock_label_levels))

# Complete set of Combined 50/50 diamonds across all 3 cohorts
diamonds_mae <- bind_rows(
  median_5050_mae,
  magenta_combined_point %>% select(Test_Dataset, Clock_Label, MAE)
) %>%
  mutate(Clock_Label = factor(Clock_Label, levels = clock_label_levels))

diamonds_r <- bind_rows(
  median_5050_r,
  magenta_combined_point %>% select(Test_Dataset, Clock_Label, Pearson_R)
) %>%
  mutate(Clock_Label = factor(Clock_Label, levels = clock_label_levels))

# Reference clock dots (circles)
ref_dots_mae <- ref_metrics %>%
  select(Test_Dataset, Clock_Label, MAE) %>%
  mutate(Clock_Label = factor(Clock_Label, levels = clock_label_levels))

ref_dots_r <- ref_metrics %>%
  select(Test_Dataset, Clock_Label, Pearson_R) %>%
  mutate(Clock_Label = factor(Clock_Label, levels = clock_label_levels))


# ==============================================================================
# Panel A: MAE — Y-axis capped at 13.8, Hannum dot on top line with asterisk
# ==============================================================================
cat("\nBuilding Panel A (MAE)...\n")

mae_ylim <- c(1.8, 13.8)

# On-chart reference clock dots
ref_dots_mae_visible <- ref_dots_mae %>% filter(MAE <= mae_ylim[2])

# Off-chart Hannum point placed right on top horizontal line (y = 13.8)
hannum_top_dot <- data.frame(
  Test_Dataset = factor("Admixed Replication Set", levels = test_dataset_levels),
  Clock_Label = factor("Hannum (2013)", levels = clock_label_levels),
  MAE = mae_ylim[2],
  stringsAsFactors = FALSE
)

# Combined dataset for plotting dots in Panel A
all_points_mae <- bind_rows(
  ref_dots_mae_visible,
  diamonds_mae,
  hannum_top_dot
) %>%
  mutate(Clock_Label = factor(Clock_Label, levels = clock_label_levels))

# Combined dataset for plotting dots in Panel B
all_points_r <- bind_rows(
  ref_dots_r,
  diamonds_r
) %>%
  mutate(Clock_Label = factor(Clock_Label, levels = clock_label_levels))

clock_sizes_map <- c(
  "Combined 50/50"  = 6.0,
  "Zhang EN (2019)" = 5.0,
  "Horvath (2013)"  = 5.0,
  "Hannum (2013)"   = 5.0
)

p_ref_mae <- ggplot() +
  # 50/50 violin + boxplot (EUR + AFR) - enlarged width to fill space
  geom_violin(
    data = metrics_5050,
    aes(x = Test_Dataset, y = MAE_Inv),
    fill = "#9D9DB3", alpha = 0.75, color = "black", linewidth = 0.5, width = 0.75
  ) +
  geom_boxplot(
    data = metrics_5050,
    aes(x = Test_Dataset, y = MAE_Inv),
    width = 0.28, alpha = 0.9, fill = "white", color = "black", outlier.size = 1.0, linewidth = 0.6
  ) +
  # All clock dots (circles & diamonds)
  geom_point(
    data = all_points_mae,
    aes(x = Test_Dataset, y = MAE, color = Clock_Label, shape = Clock_Label, size = Clock_Label)
  ) +
  # Upward arrow right next to Hannum top dot
  geom_segment(
    aes(x = 3.09, xend = 3.09, y = 13.35, yend = 13.75),
    arrow = arrow(length = unit(0.16, "cm"), type = "closed"),
    color = "#C71585", linewidth = 1.0
  ) +
  # Asterisk text annotation for Hannum right next to arrow and dot
  geom_text(
    aes(x = 3.15, y = 13.55, label = "* MAE = 33.2 yrs"),
    color = "#C71585", fontface = "bold", size = 3.8, hjust = 0
  ) +
  scale_color_manual(values = ref_colors_map, breaks = clock_label_levels, name = "Clock") +
  scale_shape_manual(values = ref_shapes_map, breaks = clock_label_levels, name = "Clock") +
  scale_size_manual(values = clock_sizes_map, breaks = clock_label_levels, name = "Clock") +
  scale_x_discrete(
    limits = test_dataset_levels,
    labels = c("European\nTest Set", "African\nTest Set", "Admixed\nReplication Set"),
    drop = FALSE
  ) +
  scale_y_continuous(
    limits = mae_ylim,
    expand = c(0, 0),
    breaks = seq(2, 12, by = 2)
  ) +
  coord_cartesian(ylim = mae_ylim, xlim = c(0.45, 3.65), clip = "off") +
  theme_classic(base_size = 12) +
  labs(
    title = NULL,
    subtitle = NULL,
    x = "Evaluation Cohort",
    y = "Mean Absolute Error (Years)"
  ) +
  guides(
    color = guide_legend(
      title = "Clock",
      override.aes = list(
        shape = c(18, 16, 16, 16),
        color = c("#707080", "#2E8B57", "#7C5299", "#C71585"),
        size = c(6.0, 5.0, 5.0, 5.0)
      )
    ),
    shape = guide_legend(title = "Clock"),
    size = guide_legend(title = "Clock")
  ) +
  theme(
    legend.position = "bottom",
    legend.title = element_text(face = "bold", size = 10),
    legend.text = element_text(size = 9),
    legend.box.margin = margin(t = -5),
    panel.border = element_rect(color = "black", fill = NA, linewidth = 0.8),
    axis.text.x = element_text(size = 10, color = "black", lineheight = 0.9),
    axis.text.y = element_text(size = 10, color = "black"),
    axis.title.x = element_text(size = 11, margin = margin(t = 10)),
    axis.title.y = element_text(size = 11)
  )


# ==============================================================================
# Panel B: Pearson R — enlarged violins, dots, and diamonds at medians
# ==============================================================================
cat("Building Panel B (Pearson R)...\n")

r_ylim <- c(0.55, 0.985)

p_ref_r <- ggplot() +
  # 50/50 violin + boxplot (EUR + AFR) - enlarged width to fill space
  geom_violin(
    data = metrics_5050,
    aes(x = Test_Dataset, y = Pearson_R_Inv),
    fill = "#9D9DB3", alpha = 0.75, color = "black", linewidth = 0.5, width = 0.75
  ) +
  geom_boxplot(
    data = metrics_5050,
    aes(x = Test_Dataset, y = Pearson_R_Inv),
    width = 0.28, alpha = 0.9, fill = "white", color = "black", outlier.size = 1.0, linewidth = 0.6
  ) +
  # All clock dots (circles & diamonds)
  geom_point(
    data = all_points_r,
    aes(x = Test_Dataset, y = Pearson_R, color = Clock_Label, shape = Clock_Label, size = Clock_Label)
  ) +
  scale_color_manual(values = ref_colors_map, breaks = clock_label_levels, name = "Clock") +
  scale_shape_manual(values = ref_shapes_map, breaks = clock_label_levels, name = "Clock") +
  scale_size_manual(values = clock_sizes_map, breaks = clock_label_levels, name = "Clock") +
  scale_x_discrete(
    limits = test_dataset_levels,
    labels = c("European\nTest Set", "African\nTest Set", "Admixed\nReplication Set"),
    drop = FALSE
  ) +
  coord_cartesian(ylim = r_ylim, xlim = c(0.45, 3.65)) +
  theme_classic(base_size = 12) +
  labs(
    title = NULL,
    subtitle = NULL,
    x = "Evaluation Cohort",
    y = "Pearson correlation (r)"
  ) +
  guides(
    color = guide_legend(
      title = "Clock",
      override.aes = list(
        shape = c(18, 16, 16, 16),
        color = c("#707080", "#2E8B57", "#7C5299", "#C71585"),
        size = c(6.0, 5.0, 5.0, 5.0)
      )
    ),
    shape = guide_legend(title = "Clock"),
    size = guide_legend(title = "Clock")
  ) +
  theme(
    legend.position = "bottom",
    legend.title = element_text(face = "bold", size = 10),
    legend.text = element_text(size = 9),
    legend.box.margin = margin(t = -5),
    panel.border = element_rect(color = "black", fill = NA, linewidth = 0.8),
    axis.text.x = element_text(size = 10, color = "black", lineheight = 0.9),
    axis.text.y = element_text(size = 10, color = "black"),
    axis.title.x = element_text(size = 11, margin = margin(t = 10)),
    axis.title.y = element_text(size = 11)
  )


# ==============================================================================
# 3. COMBINE AND SAVE PANELS B & C
# ==============================================================================
cat("Combining Panels B & C...\n")

fig_bc_combined <- (p_ref_mae | p_ref_r) +
  plot_layout(guides = "collect") +
  plot_annotation(tag_levels = 'A') &
  theme(
    plot.tag = element_text(face = "bold", size = 16),
    legend.position = "bottom"
  )

# Save to results figures directory
ggsave(file.path(fig_dir, "Fig4_BC_ref_comparison_combined.pdf"), fig_bc_combined, width = 13, height = 5.2, dpi = 300)
ggsave(file.path(fig_dir, "Fig4_BC_ref_comparison_combined.png"), fig_bc_combined, width = 13, height = 5.2, dpi = 300)

# Save to manuscript main figures directory
ggsave(file.path(main_fig_dir, "Fig4_BC_ref_comparison_combined.pdf"), fig_bc_combined, width = 13, height = 5.2, dpi = 300)
ggsave(file.path(main_fig_dir, "Fig4_BC_ref_comparison_combined.png"), fig_bc_combined, width = 13, height = 5.2, dpi = 300)

cat(sprintf("  Saved Fig4_BC_ref_comparison_combined to:\n    %s\n    %s\n",
            file.path(fig_dir, "Fig4_BC_ref_comparison_combined.pdf"),
            file.path(main_fig_dir, "Fig4_BC_ref_comparison_combined.pdf")))


# ==============================================================================
# 4. SCATTERPLOTS: full_combined_vs_external_scatter_controls.pdf
# ==============================================================================
cat("\n--- Generating scatterplots for Controls Only ---\n")

# Re-use the same MAGENTA evaluation pipeline from evaluate_full_clock.R
# Load test data (MAGENTA)
aim1_dir <- file.path(proj_dir, "Aim_1")
beta_MG <- readRDS(file.path(aim1_dir, "betaMatrices/normalizedBetas/beta_QGCDPB_combined.rds"))
meta_MG <- read_xlsx(file.path(aim1_dir, "ADmethy_pheno.xlsx"))

# Filter to valid samples
meta_MG <- meta_MG %>% filter(Beta_ID %in% colnames(beta_MG), !is.na(AGE_OF_EXAM))

# Format rownames for beta
rownames(beta_MG) <- gsub("_.*", "", rownames(beta_MG))
beta_MG <- beta_MG[, meta_MG$Beta_ID]

cohort_labels <- c("CuADI" = "Cuban", "NHW" = "Non-Hisp. White",
                   "PERUVIAN" = "Peruvian", "PRADI" = "Puerto Rican",
                   "REAAADI" = "African American")
meta_MG$Cohort_Label <- cohort_labels[meta_MG$COHORT]

# Controls only
meta_ctrl <- meta_MG %>% filter(STATUS == "CONTROL")
beta_ctrl <- beta_MG[, meta_ctrl$Beta_ID]

cat(sprintf("  MAGENTA Controls: N = %d\n", ncol(beta_ctrl)))

# Helper functions
anti_transform_age <- function(x, adult_age = 20) {
  ifelse(x <= 0, exp(x + log(adult_age + 1)) - 1,
         x * (adult_age + 1) + adult_age)
}

predict_from_coefs <- function(coefs, beta_matrix, cpg_col, coef_col, intercept_val = 0, needs_anti_trafo = FALSE) {
  shared <- intersect(coefs[[cpg_col]], rownames(beta_matrix))
  coefs_sub <- coefs[coefs[[cpg_col]] %in% shared, , drop = FALSE]
  beta_sub <- beta_matrix[coefs_sub[[cpg_col]], , drop = FALSE]
  pred_t <- as.vector(t(coefs_sub[[coef_col]]) %*% as.matrix(beta_sub)) + intercept_val
  if (needs_anti_trafo) return(anti_transform_age(pred_t)) else return(pred_t)
}

# Load clocks
options(ExperimentHub.ask = FALSE)
options(AnnotationHub.ask = FALSE)
load_DNAm_Clocks_data()

format_external <- function(coef_df, needs_anti_trafo) {
  if ("Intercept" %in% coef_df$CpGmarker) {
    intercept <- coef_df$CoefficientTraining[coef_df$CpGmarker == "Intercept"]
    cpgs <- coef_df[coef_df$CpGmarker != "Intercept", ]
  } else {
    intercept <- 0
    cpgs <- coef_df
  }
  cpgs <- data.frame(cpg = cpgs$CpGmarker, coefficient = cpgs$CoefficientTraining, stringsAsFactors = FALSE)
  list(cpgs = cpgs, intercept = intercept, needs_anti_trafo = needs_anti_trafo)
}

clocks <- list(
  "Horvath"  = format_external(coefHorvath, TRUE),
  "Hannum"   = format_external(coefHannum, FALSE),
  "Zhang EN" = format_external(coefEN, FALSE)
)

# Local Combined clock
model_dir <- file.path(proj_dir, "Aim_2_v2/two_clock_methylation/full_dataset_analysis/models")
local_coef_file <- file.path(model_dir, "Combined_Full_coef.csv")
local_df <- read.csv(local_coef_file, stringsAsFactors = FALSE)
loc_int <- local_df$coefficient[local_df$cpg == "(Intercept)"]
loc_cpg <- local_df[local_df$cpg != "(Intercept)", ]
clocks[["Combined"]] <- list(cpgs = loc_cpg, intercept = loc_int, needs_anti_trafo = TRUE)

# Generate predictions
preds_list <- list()
for (clock_name in names(clocks)) {
  model <- clocks[[clock_name]]
  preds <- predict_from_coefs(
    model$cpgs, beta_ctrl, "cpg", "coefficient",
    model$intercept, model$needs_anti_trafo
  )
  preds_list[[length(preds_list) + 1]] <- data.frame(
    Clock = clock_name,
    Chronological_Age = meta_ctrl$AGE_OF_EXAM,
    Predicted_Age = preds,
    Cohort = meta_ctrl$Cohort_Label,
    stringsAsFactors = FALSE
  )
}

preds_df <- bind_rows(preds_list)
preds_df$Clock <- factor(preds_df$Clock, levels = c("Horvath", "Hannum", "Zhang EN", "Combined"))
preds_df$Cohort[is.na(preds_df$Cohort)] <- "Unknown"

# Compute global axis limits for square scatter
min_val <- floor(min(c(preds_df$Chronological_Age, preds_df$Predicted_Age), na.rm = TRUE))
max_val <- ceiling(max(c(preds_df$Chronological_Age, preds_df$Predicted_Age), na.rm = TRUE))

# Per-clock stats
stats_df <- preds_df %>%
  group_by(Clock) %>%
  summarise(
    r = cor(Chronological_Age, Predicted_Age),
    mae = mean(abs(Predicted_Age - Chronological_Age)),
    .groups = "drop"
  ) %>%
  mutate(
    label = sprintf("r = %.2f\nMAE = %.2f yrs", r, mae)
  )

clock_scatter_colors <- c(
  "Horvath" = "#7570B3", "Hannum" = "#E7298A",
  "Zhang EN" = "#66A61E", "Combined" = "#D95F02"
)

p_scatter <- ggplot(preds_df, aes(x = Chronological_Age, y = Predicted_Age)) +
  geom_point(alpha = 0.6, aes(color = Cohort), size = 1.5) +
  geom_abline(intercept = 0, slope = 1, linetype = "dashed", color = "red", linewidth = 1) +
  geom_text(
    data = stats_df,
    aes(x = min_val + (max_val - min_val) * 0.05,
        y = max_val - (max_val - min_val) * 0.05,
        label = label),
    inherit.aes = FALSE,
    hjust = 0, vjust = 1, size = 3.5, fontface = "bold"
  ) +
  facet_wrap(~Clock, nrow = 1) +
  scale_x_continuous(limits = c(min_val, max_val)) +
  scale_y_continuous(limits = c(min_val, max_val)) +
  coord_fixed() +
  labs(x = "Chronological Age (years)", y = "Predicted DNAm Age (years)") +
  theme_classic(base_size = 11) +
  theme(
    legend.position = "bottom",
    legend.title = element_text(face = "bold", size = 10),
    legend.text = element_text(size = 9),
    panel.border = element_rect(color = "black", fill = NA, linewidth = 0.6),
    strip.text = element_text(face = "bold", size = 10),
    strip.background = element_rect(fill = "gray92", color = "gray70")
  )

scatter_fig_dir <- file.path(proj_dir, "Aim_2_v2/two_clock_methylation/full_dataset_analysis/figures")
dir.create(scatter_fig_dir, showWarnings = FALSE, recursive = TRUE)

ggsave(file.path(scatter_fig_dir, "full_combined_vs_external_scatter_controls.pdf"), p_scatter, width = 16, height = 5, dpi = 300)
ggsave(file.path(scatter_fig_dir, "full_combined_vs_external_scatter_controls.png"), p_scatter, width = 16, height = 5, dpi = 300)

cat(sprintf("  Saved scatter controls to:\n    %s\n",
            file.path(scatter_fig_dir, "full_combined_vs_external_scatter_controls.pdf")))

# ==============================================================================
# 5. COMBINED FIGURE: Panels A + B (top row) + Clock Legend + Panel C + Cohort Legend
# ==============================================================================
cat("\n--- Assembling combined 3-panel figure ---\n")

library(cowplot)

# Panel A & B with tags
p_mae_tagged <- p_ref_mae +
  labs(tag = "A") +
  theme(legend.position = "none", plot.tag = element_text(face = "bold", size = 16))

p_r_tagged <- p_ref_r +
  labs(tag = "B") +
  theme(legend.position = "none", plot.tag = element_text(face = "bold", size = 16))

top_row <- cowplot::plot_grid(p_mae_tagged, p_r_tagged, ncol = 2)

# Clock legend (pertains to A & B)
clock_legend <- cowplot::get_legend(
  p_ref_mae + theme(
    legend.position = "bottom",
    legend.title = element_text(face = "bold", size = 10),
    legend.text = element_text(size = 9),
    legend.margin = margin(t = 2, b = 6)
  )
)

# Panel C with tag
p_scatter_tagged <- p_scatter +
  labs(tag = "C") +
  theme(legend.position = "none", plot.tag = element_text(face = "bold", size = 16))

# Cohort legend (pertains to C)
cohort_legend <- cowplot::get_legend(
  p_scatter + theme(
    legend.position = "bottom",
    legend.title = element_text(face = "bold", size = 10),
    legend.text = element_text(size = 9),
    legend.margin = margin(t = 2, b = 4)
  )
)

# Assemble vertically: Top Row -> Clock Legend -> Panel C -> Cohort Legend
fig_full <- cowplot::plot_grid(
  top_row,
  clock_legend,
  p_scatter_tagged,
  cohort_legend,
  ncol = 1,
  rel_heights = c(1.0, 0.08, 0.85, 0.08)
)

# Save combined figure
ggsave(file.path(fig_dir, "Fig4_ABC_combined.pdf"), fig_full, width = 16, height = 11.2, dpi = 300)
ggsave(file.path(fig_dir, "Fig4_ABC_combined.png"), fig_full, width = 16, height = 11.2, dpi = 300)
ggsave(file.path(main_fig_dir, "Fig4_ABC_combined.pdf"), fig_full, width = 16, height = 11.2, dpi = 300)
ggsave(file.path(main_fig_dir, "Fig4_ABC_combined.png"), fig_full, width = 16, height = 11.2, dpi = 300)

cat(sprintf("  Saved Fig4_ABC_combined to:\n    %s\n    %s\n",
            file.path(fig_dir, "Fig4_ABC_combined.pdf"),
            file.path(main_fig_dir, "Fig4_ABC_combined.pdf")))

# Also save individual panel figures
ggsave(file.path(fig_dir, "Fig4_ref_comparison_MAE.pdf"), p_ref_mae, width = 7.5, height = 5.5, dpi = 300)
ggsave(file.path(fig_dir, "Fig4_ref_comparison_MAE.png"), p_ref_mae, width = 7.5, height = 5.5, dpi = 300)
ggsave(file.path(fig_dir, "Fig4_ref_comparison_PearsonR.pdf"), p_ref_r, width = 7.5, height = 5.5, dpi = 300)
ggsave(file.path(fig_dir, "Fig4_ref_comparison_PearsonR.png"), p_ref_r, width = 7.5, height = 5.5, dpi = 300)

rm(beta_MG, beta_ctrl)
gc(verbose = FALSE)

cat("\n===========================================================\n")
cat("  Done! All figures generated successfully.\n")
cat("===========================================================\n")
