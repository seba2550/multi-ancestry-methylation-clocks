PROJECT_ROOT <- Sys.getenv("PROJECT_ROOT", unset = ".")  # repo root; see README
# ==============================================================================
# generate_fig5_panels.R
# Generates 4-panel composite Figure 5 AND standalone Supplementary Figures:
#   Main Figure 5:
#     Panel A: Growing number of CpGs selected across training compositions
#     Panel B: CpG overlap Venn diagram across European, African, and 50/50 clocks
#     Panel C: Absolute Delta Beta boxplot (|Delta Beta| European vs. African)
#     Panel D: Gene-level overlap Venn diagram across clocks
#
#   Supplementary Figures:
#     - Supplementary Figure: Distribution of CpGs across CpG islands
#     - Supplementary Figure: Distribution of CpGs across genomic regions
#
# Output:
#   Figure 5: main_figs/Figure5.pdf and results backup
#   Supplementary Figures: supplement/suppl_figs/ and results backup
# ==============================================================================

library(dplyr)
library(ggplot2)
library(tidyr)
library(ggvenn)
library(ggforce)
library(patchwork)
library(minfi)
library(IlluminaHumanMethylation450kanno.ilmn12.hg19)
library(methylclockData)

proj_dir <- PROJECT_ROOT
manuscript_fig_dir <- file.path(proj_dir, "Manuscript_Aims_2_3/Generalizable_Methylation_Clocks_Manuscript/main_figs")
manuscript_suppl_dir <- file.path(proj_dir, "Manuscript_Aims_2_3/Generalizable_Methylation_Clocks_Manuscript/supplement/suppl_figs")
results_fig_dir <- file.path(proj_dir, "results/figures/cpg_characterization")
data_dir <- file.path(proj_dir, "data/processed/learning_curve_data")
results_dir <- file.path(proj_dir, "results")

dir.create(manuscript_fig_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(manuscript_suppl_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(results_fig_dir, showWarnings = FALSE, recursive = TRUE)

save_panel <- function(plot_obj, filename, width, height) {
  # Save panel to results backup directory
  ggsave(file.path(results_fig_dir, paste0(filename, ".pdf")), plot_obj, width = width, height = height, dpi = 300)
  ggsave(file.path(results_fig_dir, paste0(filename, ".png")), plot_obj, width = width, height = height, dpi = 300)
  cat(sprintf("Saved %s to results backup (.pdf and .png)\n", filename))
}

save_suppl_fig <- function(plot_obj, filename, width, height) {
  # Save standalone supplementary figure to supplement/suppl_figs and results backup
  ggsave(file.path(manuscript_suppl_dir, paste0(filename, ".pdf")), plot_obj, width = width, height = height, dpi = 300)
  ggsave(file.path(manuscript_suppl_dir, paste0(filename, ".png")), plot_obj, width = width, height = height, dpi = 300)
  ggsave(file.path(results_fig_dir, paste0(filename, ".pdf")), plot_obj, width = width, height = height, dpi = 300)
  ggsave(file.path(results_fig_dir, paste0(filename, ".png")), plot_obj, width = width, height = height, dpi = 300)
  cat(sprintf("Saved %s to suppl_figs and results backup (.pdf and .png)\n", filename))
}

# ------------------------------------------------------------------------------
# 1. Panel A: Growing number of CpGs (cpg_count_by_ratio_violin)
# ------------------------------------------------------------------------------
cat("\n[Panel A] Generating growing number of CpGs plot...\n")
comp_coefs <- read.csv(file.path(results_dir, "composition_v2_coefs.csv"), stringsAsFactors = FALSE)
# Note: All panels now use composition_v2_coefs.csv for consistency.
# learning_curve_v2_coefs.csv is no longer loaded here.

comp_cpgs <- comp_coefs %>%
  filter(cpg != "(Intercept)") %>%
  group_by(Ratio, Iteration) %>%
  summarise(Count = sum(coefficient != 0), .groups = "drop") %>%
  mutate(
    EUR_Proportion = case_when(
      Ratio == "100/0" ~ "1.00",
      Ratio == "75/25" ~ "0.75",
      Ratio == "50/50" ~ "0.50",
      Ratio == "25/75" ~ "0.25",
      Ratio == "0/100" ~ "0.00",
      TRUE ~ Ratio
    )
  )

comp_cpgs$EUR_Proportion <- factor(comp_cpgs$EUR_Proportion, 
  levels = c(
    "1.00",
    "0.75",
    "0.50",
    "0.25",
    "0.00"
  ),
  labels = c(
    "100% European\n0% African",
    "75% European\n25% African",
    "50% European\n50% African",
    "25% European\n75% African",
    "0% European\n100% African"
  )
)

lavender_color <- "#CAB2D6"

p_panel_a <- ggplot(comp_cpgs, aes(x = EUR_Proportion, y = Count)) +
  geom_violin(fill = lavender_color, color = "black", alpha = 0.8, linewidth = 0.5,
              scale = "width", width = 0.75) +
  geom_boxplot(width = 0.25, fill = "white", color = "black", outlier.size = 0.5, alpha = 0.9) +
  theme_classic() +
  labs(
    x = "Training Set Composition",
    y = "Number of Clock CpGs"
  ) +
  theme(
    panel.border = element_rect(color = "black", fill = NA),
    axis.title = element_text(face = "bold", size = 10, color = "black"),
    axis.text = element_text(size = 8.5, color = "black"),
    axis.text.x = element_text(angle = 30, hjust = 1, vjust = 1, face = "bold", lineheight = 0.85)
  )

save_panel(p_panel_a, "cpg_count_by_ratio_violin", width = 6.5, height = 4.5)


# ------------------------------------------------------------------------------
# 2. Panel B: CpG Overlap Venn Diagram (cpg_overlap_venn_v2)
# ------------------------------------------------------------------------------
cat("\n[Panel B] Generating CpG overlap Venn diagram...\n")
# Use median-performing iterations from composition experiment for consistency:
#   100/0 (EUR): Iteration 12 (155 CpGs, median of 50 bootstraps)
#   0/100 (AFR): Iteration 2  (568 CpGs, median of 50 bootstraps)
#   50/50 (Combined): Iteration 3 (179 CpGs, median of 50 bootstraps)
cpg_eur  <- comp_coefs %>% filter(Ratio == "100/0", Iteration == 12, cpg != "(Intercept)", coefficient != 0) %>% pull(cpg)
cpg_afr  <- comp_coefs %>% filter(Ratio == "0/100", Iteration == 2, cpg != "(Intercept)", coefficient != 0) %>% pull(cpg)
cpg_comb <- comp_coefs %>% filter(Ratio == "50/50", Iteration == 3, cpg != "(Intercept)", coefficient != 0) %>% pull(cpg)

make_custom_large_venn <- function(s1, s2, s3, set_labels, is_gene = FALSE) {
  all_items <- unique(c(s1, s2, s3))
  tot <- length(all_items)
  
  only1 <- length(setdiff(s1, union(s2, s3)))
  only2 <- length(setdiff(s2, union(s1, s3)))
  only3 <- length(setdiff(s3, union(s1, s2)))
  
  i12 <- length(setdiff(intersect(s1, s2), s3))
  i13 <- length(setdiff(intersect(s1, s3), s2))
  i23 <- length(setdiff(intersect(s2, s3), s1))
  i123 <- length(Reduce(intersect, list(s1, s2, s3)))
  
  counts <- as.character(c(only1, only2, only3, i12, i13, i23, i123))

  circles <- data.frame(
    x0 = c(-0.55, 0.55, 0),
    y0 = c(0.40, 0.40, -0.45),
    r  = c(1.15, 1.15, 1.15),
    fill = c("#3C5488FF", "#E64B35FF", "#F39B7FFF")
  )
  
  titles <- data.frame(
    x = c(-0.85, 0.85, 0),
    y = c(1.88, 1.88, -1.95),
    label = set_labels
  )
  
  labels_df <- data.frame(
    x = c(-0.95, 0.95, 0, 0, -0.50, 0.50, 0),
    y = c(0.75, 0.75, -1.10, 0.95, -0.15, -0.15, 0.22),
    label = counts
  )
  
  p <- ggplot() +
    geom_circle(data = circles, aes(x0 = x0, y0 = y0, r = r, fill = fill), alpha = 0.45, color = "black", linewidth = 0.5) +
    geom_text(data = titles, aes(x = x, y = y, label = label), size = 3.8, fontface = "bold", lineheight = 0.95) +
    geom_text(data = labels_df, aes(x = x, y = y, label = label), size = 3.6, lineheight = 0.95) +
    scale_fill_identity() +
    theme_void() +
    theme(
      plot.title = element_blank(),
      plot.subtitle = element_blank(),
      plot.margin = margin(2, 2, 2, 2)
    )
  
  if (is_gene) {
    highlight_label <- "Key shared genes:\nELOVL2, FHL2, IPO8,\nKLF14, PENK"
    p <- p +
      annotate("text", x = 1.05, y = -1.40, label = highlight_label,
               size = 3.2, fontface = "bold.italic", color = "black", lineheight = 0.95, hjust = 0) +
      annotate("curve", x = 1.0, y = -1.35, xend = 0.12, yend = 0.15,
               curvature = -0.25, linewidth = 0.6, color = "black", alpha = 0.7,
               arrow = arrow(length = unit(0.20, "cm"), type = "closed")) +
      coord_fixed(xlim = c(-1.65, 2.15), ylim = c(-1.85, 1.85), clip = "off")
  } else {
    p <- p + coord_fixed(xlim = c(-1.65, 1.65), ylim = c(-1.85, 1.85), clip = "off")
  }
  
  return(p)
}

cpg_set_labels <- c(
  sprintf("European Clock\n(n=%d CpGs)", length(cpg_eur)),
  sprintf("African Clock\n(n=%d CpGs)", length(cpg_afr)),
  sprintf("Combined (50/50) Clock\n(n=%d CpGs)", length(cpg_comb))
)

p_panel_b <- make_custom_large_venn(cpg_eur, cpg_afr, cpg_comb, cpg_set_labels, is_gene = FALSE)
save_panel(p_panel_b, "cpg_overlap_venn_v2", width = 6.5, height = 6.5)


# ------------------------------------------------------------------------------
# 3. Panel C: Methylation Deltas of CpGs (delta_beta_boxplot)
# ------------------------------------------------------------------------------
cat("\n[Panel C] Generating Methylation Deltas boxplot...\n")
load_test_means <- function(prefix, test_ids) {
  dim_lines <- readLines(paste0(prefix, "_X_dims.txt"))
  dim1 <- as.integer(dim_lines[1])
  dim2 <- as.integer(dim_lines[2])
  orientation <- ifelse(length(dim_lines) >= 3, dim_lines[3], "samples_cpgs")
  cpg_names <- readLines(paste0(prefix, "_cpg_names.txt"))
  cpg_names <- cpg_names[nchar(cpg_names) > 0]
  y_df <- read.csv(paste0(prefix, "_y.csv"), stringsAsFactors = FALSE)
  
  test_indices <- which(y_df$sample_id %in% test_ids)
  n_test <- length(test_indices)
  
  con <- file(paste0(prefix, "_X.bin"), "rb")
  raw_data <- readBin(con, what = "double", n = dim1 * dim2)
  close(con)
  
  if (orientation == "cpgs_samples") {
    flat_indices <- rep(test_indices, dim1) + rep((0:(dim1 - 1)) * dim2, each = n_test)
    test_data <- raw_data[flat_indices]
    rm(raw_data, flat_indices)
    gc(verbose = FALSE)
    test_mat <- matrix(test_data, nrow = n_test, ncol = dim1, byrow = FALSE)
    colnames(test_mat) <- cpg_names
    rownames(test_mat) <- y_df$sample_id[test_indices]
    rm(test_data)
    gc(verbose = FALSE)
  } else {
    flat_indices <- rep((test_indices - 1) * dim1, each = dim1) + rep(1:dim1, n_test)
    test_data <- raw_data[flat_indices]
    rm(raw_data, flat_indices)
    gc(verbose = FALSE)
    test_mat <- matrix(test_data, nrow = n_test, ncol = dim1, byrow = TRUE)
    colnames(test_mat) <- cpg_names
    rownames(test_mat) <- y_df$sample_id[test_indices]
    rm(test_data)
    gc(verbose = FALSE)
  }
  means <- colMeans(test_mat, na.rm = TRUE)
  rm(test_mat)
  gc(verbose = FALSE)
  return(means)
}

eur_test_ids <- read.csv(file.path(data_dir, "split_eur_test.csv"), stringsAsFactors = FALSE)$sample_id
afr_test_ids <- read.csv(file.path(data_dir, "split_afr_test.csv"), stringsAsFactors = FALSE)$sample_id

mean_eur <- load_test_means(file.path(data_dir, "clock_combined_full_eur"), eur_test_ids)
mean_afr <- load_test_means(file.path(data_dir, "clock_combined_full_afr"), afr_test_ids)

shared_cpgs <- intersect(names(mean_eur), names(mean_afr))
delta_beta <- abs(mean_eur[shared_cpgs] - mean_afr[shared_cpgs])

df_db <- data.frame(CpG = shared_cpgs, Delta_Beta = delta_beta, stringsAsFactors = FALSE)

eur_db  <- df_db %>% filter(CpG %in% cpg_eur)  %>% mutate(Clock = "European\nClock")
afr_db  <- df_db %>% filter(CpG %in% cpg_afr)  %>% mutate(Clock = "African\nClock")
comb_db <- df_db %>% filter(CpG %in% cpg_comb) %>% mutate(Clock = "Combined\n50/50 Clock")
bg_db   <- df_db %>% mutate(Clock = "Background\n(All CpGs)")

plot_db_df <- bind_rows(eur_db, afr_db, comb_db, bg_db)
plot_db_df$Clock <- factor(plot_db_df$Clock, levels = c(
  "Background\n(All CpGs)",
  "European\nClock",
  "Combined\n50/50 Clock",
  "African\nClock"
))

color_map <- c(
  "Background\n(All CpGs)"  = "gray70",
  "European\nClock"         = "#3C5488FF",
  "Combined\n50/50 Clock"   = "#F39B7FFF",
  "African\nClock"          = "#E64B35FF"
)

p_panel_c <- ggplot(plot_db_df, aes(x = Clock, y = Delta_Beta, fill = Clock)) +
  geom_boxplot(alpha = 0.7, outlier.shape = NA, linewidth = 0.5, color = "black") +
  scale_fill_manual(values = color_map) +
  coord_cartesian(ylim = c(0, 0.20)) +
  labs(
    x = "",
    y = expression(bold("Absolute Difference in Average DNAm (|" * Delta * beta * "|)"))
  ) +
  theme_classic() +
  theme(
    panel.border = element_rect(color = "black", fill = NA),
    axis.title = element_text(face = "bold", size = 10),
    axis.text = element_text(size = 8.5, color = "black"),
    axis.text.x = element_text(angle = 30, hjust = 1, vjust = 1, face = "bold"),
    plot.margin = margin(l = 20, r = 10, t = 10, b = 10),
    legend.position = "none"
  )

save_panel(p_panel_c, "delta_beta_boxplot", width = 6.5, height = 4.5)


# ------------------------------------------------------------------------------
# 4. Panels D & E: CpG Island and Genomic Region Distributions
# ------------------------------------------------------------------------------
cat("\n[Panels D & E] Generating CpG Island and Genomic Region distribution bar charts...\n")
anno <- getAnnotation(IlluminaHumanMethylation450kanno.ilmn12.hg19)
anno_df <- as.data.frame(anno)[, c("Name", "UCSC_RefGene_Group", "Relation_to_Island")]
anno_df$CpG <- rownames(anno_df)

extract_primary <- function(x) {
  sapply(strsplit(as.character(x), ";"), `[`, 1)
}
anno_df$UCSC_RefGene_Group <- extract_primary(anno_df$UCSC_RefGene_Group)
anno_df$UCSC_RefGene_Group[is.na(anno_df$UCSC_RefGene_Group) | anno_df$UCSC_RefGene_Group == ""] <- "Intergenic"

anno_df <- anno_df %>%
  mutate(
    Relation_to_Island = case_when(
      Relation_to_Island == "Island" ~ "Island",
      Relation_to_Island %in% c("N_Shore", "S_Shore") ~ "Shore",
      Relation_to_Island %in% c("N_Shelf", "S_Shelf") ~ "Shelf",
      Relation_to_Island == "OpenSea" ~ "OpenSea",
      TRUE ~ as.character(Relation_to_Island)
    )
  )

horvath_df <- get_coefHorvath()
cpg_horvath <- horvath_df$CpGmarker[!grepl("Intercept", horvath_df$CpGmarker) & horvath_df$CpGmarker != ""]

hannum_df <- get_coefHannum()
cpg_hannum <- hannum_df$CpGmarker[!grepl("Intercept", hannum_df$CpGmarker) & hannum_df$CpGmarker != ""]

zhang_df <- get_coefEN()
cpg_zhang <- zhang_df$CpGmarker[!grepl("Intercept", zhang_df$CpGmarker) & zhang_df$CpGmarker != "" & grepl("^cg", zhang_df$CpGmarker)]

build_annotated_set <- function(cpgs, label) {
  df <- data.frame(CpG = cpgs, Set = label, stringsAsFactors = FALSE)
  left_join(df, anno_df, by = "CpG")
}

annotated_all <- bind_rows(
  build_annotated_set(cpg_eur, sprintf("European Clock\n(N=%d)", length(cpg_eur))),
  build_annotated_set(cpg_comb, sprintf("Combined 50/50\n(N=%d)", length(cpg_comb))),
  build_annotated_set(cpg_afr, sprintf("African Clock\n(N=%d)", length(cpg_afr))),
  build_annotated_set(cpg_horvath, sprintf("Horvath\n(N=%d)", length(cpg_horvath))),
  build_annotated_set(cpg_hannum, sprintf("Hannum\n(N=%d)", length(cpg_hannum))),
  build_annotated_set(cpg_zhang, sprintf("Zhang EN\n(N=%d)", length(cpg_zhang)))
)

gene_levels <- c("TSS1500", "TSS200", "5'UTR", "1stExon", "Body", "3'UTR", "Intergenic")
annotated_all$UCSC_RefGene_Group <- factor(annotated_all$UCSC_RefGene_Group, levels = rev(gene_levels))

island_levels <- c("Island", "Shore", "Shelf", "OpenSea")
annotated_all$Relation_to_Island <- factor(annotated_all$Relation_to_Island, levels = rev(island_levels))

annotated_all$Set <- factor(annotated_all$Set, levels = c(
  sprintf("European Clock\n(N=%d)", length(cpg_eur)),
  sprintf("Combined 50/50\n(N=%d)", length(cpg_comb)),
  sprintf("African Clock\n(N=%d)", length(cpg_afr)),
  sprintf("Horvath\n(N=%d)", length(cpg_horvath)),
  sprintf("Hannum\n(N=%d)", length(cpg_hannum)),
  sprintf("Zhang EN\n(N=%d)", length(cpg_zhang))
))

# Panel D: CpG Islands
p_panel_d <- ggplot(
  annotated_all %>% filter(!is.na(Relation_to_Island)),
  aes(x = Set, fill = Relation_to_Island)
) +
  geom_bar(position = "fill", color = "black", linewidth = 0.3) +
  scale_y_continuous(labels = scales::percent_format()) +
  scale_fill_brewer(palette = "Blues", direction = -1) +
  labs(x = "", y = "Proportion of CpGs", fill = "CpG Island Relation") +
  theme_classic() +
  theme(
    panel.border = element_rect(color = "black", fill = NA),
    axis.title = element_text(face = "bold", size = 10),
    axis.text = element_text(size = 8.5, color = "black"),
    axis.text.x = element_text(angle = 35, hjust = 1, face = "bold"),
    legend.position = "right"
  )

save_suppl_fig(p_panel_d, "distribution_cpg_islands", width = 7.0, height = 5.0)

# Panel E: Genomic Regions
p_panel_e <- ggplot(
  annotated_all %>% filter(!is.na(UCSC_RefGene_Group)),
  aes(x = Set, fill = UCSC_RefGene_Group)
) +
  geom_bar(position = "fill", color = "black", linewidth = 0.3) +
  scale_y_continuous(labels = scales::percent_format()) +
  scale_fill_brewer(palette = "Set3", direction = -1) +
  labs(x = "", y = "Proportion of CpGs", fill = "Genomic Region") +
  theme_classic() +
  theme(
    panel.border = element_rect(color = "black", fill = NA),
    axis.title = element_text(face = "bold", size = 10),
    axis.text = element_text(size = 8.5, color = "black"),
    axis.text.x = element_text(angle = 35, hjust = 1, face = "bold"),
    legend.position = "right"
  )

save_suppl_fig(p_panel_e, "distribution_genomic_region", width = 7.0, height = 5.0)


# ------------------------------------------------------------------------------
# 5. Panel F: Gene-level Overlap Venn Diagram (gene_overlap_venn)
# ------------------------------------------------------------------------------
cat("\n[Panel F] Generating Gene-level overlap Venn diagram...\n")
anno_gene_df <- as.data.frame(anno) %>%
  select(Name, UCSC_RefGene_Name) %>%
  mutate(CpG = Name)

get_unique_genes <- function(cpgs) {
  tibble(CpG = cpgs) %>%
    left_join(anno_gene_df, by = "CpG") %>%
    filter(!is.na(UCSC_RefGene_Name) & UCSC_RefGene_Name != "") %>%
    separate_rows(UCSC_RefGene_Name, sep = ";") %>%
    pull(UCSC_RefGene_Name) %>%
    unique()
}

eur_genes  <- get_unique_genes(cpg_eur)
afr_genes  <- get_unique_genes(cpg_afr)
comb_genes <- get_unique_genes(cpg_comb)

gene_set_labels <- c(
  sprintf("European Clock\n(N=%d genes)", length(eur_genes)),
  sprintf("African Clock\n(N=%d genes)", length(afr_genes)),
  sprintf("Combined (50/50) Clock\n(N=%d genes)", length(comb_genes))
)

p_panel_f <- make_custom_large_venn(eur_genes, afr_genes, comb_genes, gene_set_labels, is_gene = TRUE)
save_panel(p_panel_f, "gene_overlap_venn", width = 6.5, height = 6.5)


# ------------------------------------------------------------------------------
# 6. Combined Figure 5 (Single Figure Assembly via Patchwork)
# ------------------------------------------------------------------------------
cat("\n[Figure 5] Assembling combined multi-panel Figure 5...\n")

# Build 2x2 grid:
# Row 1: Panel A (CpG count violin) + Panel B (CpG overlap Venn)
# Row 2: Panel C (Delta beta boxplot) + Panel D (Gene-level overlap Venn)
row1 <- p_panel_a + p_panel_b + plot_layout(widths = c(1, 1.4))
row2 <- p_panel_c + p_panel_f + plot_layout(widths = c(1, 1.4))

p_fig5_combined <- (row1 / row2) +
  plot_annotation(tag_levels = 'A') &
  theme(plot.tag = element_text(size = 14, face = "bold"))

# Save single combined Figure5 to main_figs and results backup
ggsave(file.path(manuscript_fig_dir, "Figure5.pdf"), p_fig5_combined, width = 13.5, height = 9.5, dpi = 300)
ggsave(file.path(manuscript_fig_dir, "Figure5.png"), p_fig5_combined, width = 13.5, height = 9.5, dpi = 300)
ggsave(file.path(results_fig_dir, "Figure5.pdf"), p_fig5_combined, width = 13.5, height = 9.5, dpi = 300)
ggsave(file.path(results_fig_dir, "Figure5.png"), p_fig5_combined, width = 13.5, height = 9.5, dpi = 300)
cat("Saved composite Figure5 (.pdf and .png) to main_figs and results backup\n")

# Clean individual panel files from main_figs directory
individual_panels <- c(
  "cpg_count_by_ratio_violin",
  "cpg_overlap_venn_v2",
  "delta_beta_boxplot",
  "distribution_cpg_islands",
  "distribution_genomic_region",
  "gene_overlap_venn"
)

cat("\nCleaning individual panel files from main_figs...\n")
for (panel in individual_panels) {
  pdf_file <- file.path(manuscript_fig_dir, paste0(panel, ".pdf"))
  png_file <- file.path(manuscript_fig_dir, paste0(panel, ".png"))
  if (file.exists(pdf_file)) file.remove(pdf_file)
  if (file.exists(png_file)) file.remove(png_file)
}
cat("Cleaned individual panel files from main_figs!\n")

cat("\n===========================================================\n")
cat("  Figure 5 (4 Panels) & Supplementary Figures Generated!   \n")
cat("===========================================================\n")
