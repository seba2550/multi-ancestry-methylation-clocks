#!/usr/bin/env Rscript
PROJECT_ROOT <- Sys.getenv("PROJECT_ROOT", unset = ".")  # repo root; see README

# ==============================================================================
# Script: generate_cross_pop_clock_schematic.R
# Purpose: Master Figure 1: Horizontal Side-by-Side Panel Layout
# Description: Panel A (Left): Conceptual overview of cross-population clock generalizability
#              Panel B (Right): 2x2 Empirical scatterplot grid (EUR/AFR clocks & test sets)
# Author: Capra Lab / Antigravity
# ==============================================================================

# ------------------------------------------------------------------------------
# Global Setup
# ------------------------------------------------------------------------------
suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
  library(dplyr)
})

# Figure Output Configuration (Wide Horizontal Aspect Ratio)
FIG_WIDTH  <- 18.0
FIG_HEIGHT <- 9.0
FIG_DPI    <- 300

# Color Palette Definitions (Green & Purple)
GREEN        <- "#27AE60"  # Population A / European Clock / European Test Set / Within-Population
PURPLE       <- "#8E44AD"  # Population B / African Clock / African Test Set / Cross-Population
COLOR_BG_BOX <- "#F8FAFC"
COLOR_TEXT   <- "#1E293B"
COLOR_MUTED  <- "#64748B"
COLOR_LINE   <- "#334155"

set.seed(42)

# Helper function to draw stick figure
draw_person <- function(x_center, y_center, color_val, head_size = 4.2) {
  list(
    # Head
    geom_point(aes(x = x_center, y = y_center + 0.20), color = color_val, size = head_size),
    # Torso
    geom_segment(aes(x = x_center, xend = x_center, y = y_center + 0.12, yend = y_center - 0.10), color = color_val, linewidth = 1.1),
    # Arms
    geom_segment(aes(x = x_center - 0.18, xend = x_center + 0.18, y = y_center + 0.05, yend = y_center + 0.05), color = color_val, linewidth = 1.1),
    # Left Leg
    geom_segment(aes(x = x_center, xend = x_center - 0.14, y = y_center - 0.10, yend = y_center - 0.26), color = color_val, linewidth = 1.1),
    # Right Leg
    geom_segment(aes(x = x_center, xend = x_center + 0.14, y = y_center - 0.10, yend = y_center - 0.26), color = color_val, linewidth = 1.1)
  )
}

# ==============================================================================
# PANEL A: CONCEPTUAL SCHEMATIC OVERVIEW (LEFT PANEL)
# ==============================================================================

p_canvas <- ggplot() +
  coord_cartesian(xlim = c(0, 12), ylim = c(0, 16.5), expand = FALSE) +
  theme_void() +
  scale_color_identity() +
  scale_fill_identity()

## Panel A Canvas (No Panel Tag / Title Header)
# Panel A Tag & Header: TRAIN POPULATION (text above continuous horizontal line)
p_canvas <- p_canvas +
  geom_text(aes(x = 0.2, y = 16.3, label = "A"), fontface = "bold", size = 7.5, color = COLOR_TEXT, hjust = 0) +
  geom_text(aes(x = 6.0, y = 15.9, label = "TRAIN POPULATION"), fontface = "bold", size = 4.4, color = COLOR_TEXT) +
  geom_segment(aes(x = 1.2, xend = 11.2, y = 15.6, yend = 15.6), linewidth = 0.9, color = COLOR_TEXT)

# Training Population Box (Population A)
train_box <- data.frame(
  xmin = 4.2, xmax = 7.8, ymin = 13.8, ymax = 15.0
)

p_canvas <- p_canvas +
  geom_rect(
    data = train_box,
    aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax),
    color = GREEN, fill = COLOR_BG_BOX, linewidth = 1.1
  ) +
  draw_person(4.8, 14.4, GREEN) +
  geom_text(aes(x = 5.4, y = 14.4, label = "Population A"), hjust = 0, color = GREEN, fontface = "bold", size = 4.0)

# Vector Clock Icon + Formula
p_canvas <- p_canvas +
  geom_point(aes(x = 6.0, y = 12.50), size = 15, shape = 21, fill = "#FFFFFF", color = GREEN, stroke = 1.6) +
  geom_segment(aes(x = 6.0, xend = 6.0, y = 12.50, yend = 12.72), linewidth = 1.2, color = GREEN) +
  geom_segment(aes(x = 6.0, xend = 6.18, y = 12.50, yend = 12.50), linewidth = 1.2, color = GREEN) +
  geom_point(aes(x = 6.0, y = 12.50), size = 1.8, color = GREEN) +
  geom_text(
    aes(x = 6.0, y = 11.60, label = "age == beta[0] + beta[1]*(CpG[1]) + beta[2]*(CpG[2]) + '...'"),
    parse = TRUE, size = 3.8, color = COLOR_LINE
  )

# Downward Arrow ("Train Methylation Clock") - drawn after clock circle so arrowhead is 100% visible
p_canvas <- p_canvas +
  geom_segment(
    aes(x = 6.0, xend = 6.0, y = 13.75, yend = 13.15),
    arrow = arrow(length = unit(0.22, "cm"), type = "closed"),
    linewidth = 0.8, color = COLOR_LINE
  ) +
  geom_text(
    aes(x = 6.0, y = 13.45, label = "Train Methylation Clock"),
    hjust = -0.08, fontface = "bold", size = 3.4, color = COLOR_LINE
  )

# APPLICATION POPULATION Header & Continuous Line
p_canvas <- p_canvas +
  geom_text(aes(x = 6.0, y = 10.45, label = "APPLICATION POPULATION"), fontface = "bold", size = 4.4, color = COLOR_TEXT) +
  geom_segment(aes(x = 1.2, xend = 11.2, y = 10.10, yend = 10.10), linewidth = 0.9, color = COLOR_TEXT)

# Clean, diagonal dashed transfer arrows starting directly from divider line below APPLICATION POPULATION
p_canvas <- p_canvas +
  geom_segment(
    aes(x = 5.2, y = 10.05, xend = 3.0, yend = 8.78),
    linetype = "dashed", linewidth = 0.9, color = GREEN,
    arrow = arrow(length = unit(0.20, "cm"), type = "closed")
  ) +
  geom_segment(
    aes(x = 6.8, y = 10.05, xend = 9.0, yend = 8.78),
    linetype = "dashed", linewidth = 0.9, color = GREEN,
    arrow = arrow(length = unit(0.20, "cm"), type = "closed")
  )

# Application Boxes (Population A & Population B)
app_boxes <- data.frame(
  xmin = c(1.2, 7.2), xmax = c(4.8, 10.8),
  ymin = c(7.5, 7.5), ymax = c(8.7, 8.7),
  border_col = c(GREEN, PURPLE),
  pop_label = c("Population A", "Population B"),
  pop_col = c(GREEN, PURPLE)
)

p_canvas <- p_canvas +
  geom_rect(
    data = app_boxes,
    aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax, color = border_col),
    fill = COLOR_BG_BOX, linewidth = 1.0
  ) +
  draw_person(1.8, 8.1, GREEN) +
  geom_text(aes(x = 2.4, y = 8.1, label = "Population A"), hjust = 0, color = GREEN, fontface = "bold", size = 3.8) +
  draw_person(7.8, 8.1, PURPLE) +
  geom_text(aes(x = 8.4, y = 8.1, label = "Population B"), hjust = 0, color = PURPLE, fontface = "bold", size = 3.8)

# Downward arrows from Application Boxes to schematic plots
p_canvas <- p_canvas +
  geom_segment(aes(x = 3.0, xend = 3.0, y = 7.45, yend = 7.05), arrow = arrow(length = unit(0.18, "cm"), type = "closed"), linewidth = 0.7, color = COLOR_LINE) +
  geom_segment(aes(x = 9.0, xend = 9.0, y = 7.45, yend = 7.05), arrow = arrow(length = unit(0.18, "cm"), type = "closed"), linewidth = 0.7, color = COLOR_LINE)

# Hypothetical Cartoon Scatterplots for Panel A
generate_schematic_data <- function(n = 35, noise_sd = 2.0, slope = 1.0, intercept = 0) {
  age <- seq(22, 80, length.out = n)
  pred <- slope * age + intercept + rnorm(n, 0, noise_sd)
  pred <- pmax(pmin(pred, 91), 19)
  data.frame(Age = age, Predicted = pred)
}

df_schematic_same <- generate_schematic_data(35, noise_sd = 2.5, slope = 1.0, intercept = 0)
df_schematic_diff <- generate_schematic_data(35, noise_sd = 6.0, slope = 0.72, intercept = 9.0)

p_schematic_same <- ggplot(df_schematic_same, aes(x = Age, y = Predicted)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = COLOR_MUTED, linewidth = 0.7) +
  geom_point(color = GREEN, size = 1.9, alpha = 0.85) +
  coord_fixed(ratio = 1, xlim = c(15, 95), ylim = c(15, 95)) +
  labs(title = "Clock -> Population A", subtitle = "High Accuracy Within Population", x = "Chronological Age", y = "Predicted Age") +
  theme_classic(base_size = 10) +
  theme(
    plot.title = element_text(face = "bold", size = 10.2, color = COLOR_TEXT, hjust = 0.5),
    plot.subtitle = element_text(face = "bold", size = 10.2, color = GREEN, hjust = 0.5),
    axis.title = element_text(face = "bold", size = 10.8, color = COLOR_TEXT),
    axis.text = element_text(size = 10.8, color = COLOR_TEXT, face = "bold"),
    plot.margin = margin(3, 3, 3, 3)
  )

p_schematic_diff <- ggplot(df_schematic_diff, aes(x = Age, y = Predicted)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = COLOR_MUTED, linewidth = 0.7) +
  geom_point(color = PURPLE, size = 1.9, alpha = 0.85) +
  coord_fixed(ratio = 1, xlim = c(15, 95), ylim = c(15, 95)) +
  labs(title = "Clock -> Population B", subtitle = "Lower Accuracy Between Populations", x = "Chronological Age", y = "Predicted Age") +
  theme_classic(base_size = 10) +
  theme(
    plot.title = element_text(face = "bold", size = 10.2, color = COLOR_TEXT, hjust = 0.5),
    plot.subtitle = element_text(face = "bold", size = 10.2, color = PURPLE, hjust = 0.5),
    axis.title = element_text(face = "bold", size = 10.8, color = COLOR_TEXT),
    axis.text = element_text(size = 10.8, color = COLOR_TEXT, face = "bold"),
    plot.margin = margin(3, 3, 3, 3)
  )

# Inset schematic plots: Precisely centered under downward arrows at x=3.0 (Pop A) and x=9.0 (Pop B)
panel_A_master <- p_canvas +
  inset_element(p_schematic_same, left = 0.02, bottom = -0.01, right = 0.44, top = 0.42, ignore_tag = TRUE) +
  inset_element(p_schematic_diff, left = 0.52, bottom = -0.01, right = 0.94, top = 0.42, ignore_tag = TRUE)


# ==============================================================================
# PANEL B: EMPIRICAL VALIDATION (RIGHT PANEL - 2x2 SCATTERPLOT GRID)
# Diagonal layout: Top-Left & Bottom-Right = Within-Population (GREEN dots)
#                  Top-Right & Bottom-Left = Cross-Population (PURPLE dots)
# All MAE & r text annotations rendered in plain black (COLOR_TEXT)
# ==============================================================================

# Read actual empirical predictions dataset
pred_file <- file.path(PROJECT_ROOT, "results/evaluation/all_clocks_predictions.csv")
if (!file.exists(pred_file)) {
  pred_file <- file.path(dirname(getwd()), "results", "evaluation", "all_clocks_predictions.csv")
}
df_all_pred <- read.csv(pred_file)

# Helper function to generate plot from empirical data
plot_empirical_pair <- function(df_sub, title_text, subtitle_text, point_color, is_tag_b = FALSE) {
  mae_val <- mean(abs(df_sub$predicted_age - df_sub$actual_age))
  r_val   <- cor(df_sub$predicted_age, df_sub$actual_age)
  
  mae_label <- sprintf("MAE = %.2f yrs", mae_val)
  r_label   <- sprintf("r = %.2f", r_val)
  
  p <- ggplot(df_sub, aes(x = actual_age, y = predicted_age)) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = COLOR_MUTED, linewidth = 0.7) +
    geom_point(color = point_color, size = 1.4, alpha = 0.65) +
    coord_fixed(ratio = 1, xlim = c(15, 95), ylim = c(15, 95)) +
    labs(
      title = title_text,
      subtitle = subtitle_text,
      x = "Chronological Age", y = "Predicted Age"
    ) +
    annotate("text", x = 20, y = 88, label = mae_label, hjust = 0, fontface = "bold", size = 3.6, color = COLOR_TEXT) +
    annotate("text", x = 20, y = 80, label = r_label, hjust = 0, fontface = "bold", size = 3.6, color = COLOR_TEXT) +
    theme_classic(base_size = 10) +
    theme(
      plot.title = element_text(face = "bold", size = 10.0, color = COLOR_TEXT, hjust = 0.5),
      plot.subtitle = element_text(face = "bold", size = 10.0, color = point_color, hjust = 0.5),
      axis.title = element_text(face = "bold", size = 10.8, color = COLOR_TEXT),
      axis.text = element_text(size = 10.8, color = COLOR_TEXT, face = "bold"),
      plot.margin = margin(4, 6, 4, 6)
    )
  
  if (is_tag_b) {
    p <- p + labs(tag = "B") + theme(plot.tag = element_text(face = "bold", size = 18, vjust = 1))
  }
  return(p)
}

# 1. TOP-LEFT: EUR Clock -> EUR Test (Within-Population -> GREEN dots)
df_eur_eur <- df_all_pred %>% filter(Clock_Type == "EUR", Dataset == "EUR_Test")
p_b1 <- plot_empirical_pair(df_eur_eur, "European Clock -> European Test", "High Accuracy Within Population", GREEN, is_tag_b = TRUE)

# 2. TOP-RIGHT: EUR Clock -> AFR Test (Cross-Population -> PURPLE dots)
df_eur_afr <- df_all_pred %>% filter(Clock_Type == "EUR", Dataset == "AFR_Test")
p_b2 <- plot_empirical_pair(df_eur_afr, "European Clock -> African Test", "Lower Accuracy Between Populations", PURPLE)

# 3. BOTTOM-LEFT: AFR Clock -> EUR Test (Cross-Population -> PURPLE dots)
df_afr_eur <- df_all_pred %>% filter(Clock_Type == "AFR-Am", Dataset == "EUR_Test")
p_b3 <- plot_empirical_pair(df_afr_eur, "African Clock -> European Test", "Lower Accuracy Between Populations", PURPLE)

# 4. BOTTOM-RIGHT: AFR Clock -> AFR Test (Within-Population -> GREEN dots)
df_afr_afr <- df_all_pred %>% filter(Clock_Type == "AFR-Am", Dataset == "AFR_Test")
p_b4 <- plot_empirical_pair(df_afr_afr, "African Clock -> African Test", "High Accuracy Within Population", GREEN)

# Assemble 4-plot grid for Panel B
grid_B <- (p_b1 + p_b2) / (p_b3 + p_b4)

# ==============================================================================
# HORIZONTAL COMBINED FIGURE 1 (Panel A Left | Direct Assembly | Panel B Right)
# ==============================================================================

final_figure <- (panel_A_master | wrap_elements(grid_B)) +
  plot_layout(widths = c(1.08, 1.0))

# Output Directory Setup
output_dir <- file.path(PROJECT_ROOT, "Manuscript_Aims_2_3/Generalizable_Methylation_Clocks_Manuscript/main_figs")
if (!dir.exists(output_dir)) {
  dir.create(output_dir, recursive = TRUE)
}

pdf_path <- file.path(output_dir, "cross_pop_clock_schematic.pdf")
png_path <- file.path(output_dir, "cross_pop_clock_schematic.png")

# Save PDF (standard pdf device with useDingbats = FALSE)
ggsave(pdf_path, final_figure, width = FIG_WIDTH, height = FIG_HEIGHT, dpi = FIG_DPI, useDingbats = FALSE)
cat("Successfully generated PDF:", pdf_path, "\n")

# Save PNG (Raster preview)
ggsave(png_path, final_figure, width = FIG_WIDTH, height = FIG_HEIGHT, dpi = FIG_DPI)
cat("Successfully generated PNG:", png_path, "\n")
