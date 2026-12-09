#!/usr/bin/env Rscript
PROJECT_ROOT <- Sys.getenv("PROJECT_ROOT", unset = ".")  # repo root; see README
# =============================================================================
# 06e_gene_overlap_venn.R
#
# Generates a Venn diagram for the gene-level overlap between the custom clocks:
# EUR, AFR-Am, and Combined 50/50.
#
# Inputs:
#   results/composition_v2_coefs.csv
#   results/learning_curve_v2_coefs.csv
#
# Outputs:
#   results/figures/cpg_characterization/gene_overlap_venn.{pdf,png}
# =============================================================================

library(tidyverse)
library(ggvenn)
library(minfi)
library(IlluminaHumanMethylation450kanno.ilmn12.hg19)

# ── Paths ────────────────────────────────────────────────────────────────────
base_dir <- PROJECT_ROOT
fig_dir  <- file.path(base_dir, "results/figures/cpg_characterization")
dir.create(fig_dir, showWarnings = FALSE, recursive = TRUE)

# ── 1. Load Illumina 450k Annotation ─────────────────────────────────────────
cat("Loading Illumina 450k annotation database...\n")
anno <- getAnnotation(IlluminaHumanMethylation450kanno.ilmn12.hg19)
anno_df <- as.data.frame(anno) %>%
  select(Name, UCSC_RefGene_Name) %>%
  mutate(CpG = Name)

# ── 2. Load coefficient data and extract representative iterations ───────────
cat("Loading coefficient data...\n")
comp_coefs <- read_csv(
  file.path(base_dir, "results/composition_v2_coefs.csv"),
  show_col_types = FALSE
)
lc_coefs <- read_csv(
  file.path(base_dir, "results/learning_curve_v2_coefs.csv"),
  show_col_types = FALSE
)

# Extract CpGs
eur_cpgs  <- lc_coefs %>% filter(Clock_Type == "EUR", N == 1650, Iteration == 29, cpg != "(Intercept)", coefficient != 0) %>% pull(cpg)
afr_cpgs  <- lc_coefs %>% filter(Clock_Type == "AFR-Am", N == 1650, Iteration == 1, cpg != "(Intercept)", coefficient != 0) %>% pull(cpg)
comb_cpgs <- comp_coefs %>% filter(Ratio == "50/50", Iteration == 3, cpg != "(Intercept)", coefficient != 0) %>% pull(cpg)

# Extract and clean gene lists
get_unique_genes <- function(cpgs) {
  df <- tibble(CpG = cpgs) %>%
    left_join(anno_df, by = "CpG") %>%
    filter(!is.na(UCSC_RefGene_Name) & UCSC_RefGene_Name != "") %>%
    separate_rows(UCSC_RefGene_Name, sep = ";") %>%
    pull(UCSC_RefGene_Name) %>%
    unique()
  df
}

eur_genes  <- get_unique_genes(eur_cpgs)
afr_genes  <- get_unique_genes(afr_cpgs)
comb_genes <- get_unique_genes(comb_cpgs)

cat(sprintf("  EUR unique genes:       %d\n", length(eur_genes)))
cat(sprintf("  AFR-Am unique genes:    %d\n", length(afr_genes)))
cat(sprintf("  Combined unique genes:  %d\n\n", length(comb_genes)))

# ── 3. Plot Venn Diagram ─────────────────────────────────────────────────────
cat("Generating gene overlap Venn diagram...\n")

venn_list <- list(
  "EUR\n(N=118)" = eur_genes,
  "AFR-Am\n(N=239)" = afr_genes,
  "Combined (50/50)\n(N=136)" = comb_genes
)

p_venn <- ggvenn(
  venn_list,
  fill_color = c("#3C5488FF", "#E64B35FF", "#F39B7FFF"),
  stroke_size = 0.5,
  set_name_size = 3.5,
  text_size = 3.5
) +
  labs(
    title = "Gene-Level Overlap across Clocks",
    subtitle = "Unique genes mapped from CpG annotations for each representative clock"
  ) +
  theme(
    plot.title = element_text(face = "bold", size = 12, hjust = 0.5),
    plot.subtitle = element_text(size = 9, hjust = 0.5)
  )

# Save figures
ggsave(file.path(fig_dir, "gene_overlap_venn.pdf"), p_venn, width = 7, height = 6.5)
ggsave(file.path(fig_dir, "gene_overlap_venn.png"), p_venn, width = 7, height = 6.5, dpi = 300)

cat("Gene overlap Venn diagram saved successfully to:\n")
cat(sprintf("  %s\n", file.path(fig_dir, "gene_overlap_venn.png")))
