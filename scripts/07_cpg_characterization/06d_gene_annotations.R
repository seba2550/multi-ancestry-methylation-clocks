#!/usr/bin/env Rscript
PROJECT_ROOT <- Sys.getenv("PROJECT_ROOT", unset = ".")  # repo root; see README
# =============================================================================
# 06d_gene_annotations.R
#
# Investigate the genes that clock CpGs are annotated to.
# Extracts UCSC_RefGene_Name from the 450K manifest and summarizes
# gene-level membership across the three custom clocks.
#
# Inputs:
#   results/composition_v2_coefs.csv
#   results/learning_curve_v2_coefs.csv
#
# Outputs:
#   results/evaluation/clock_cpg_gene_annotations.csv
#   results/evaluation/gene_summary_per_clock.csv
#   results/evaluation/gene_overlap_across_clocks.csv
#   results/evaluation/genes_shared_all_three_clocks.csv
# =============================================================================

library(tidyverse)
library(minfi)
library(IlluminaHumanMethylation450kanno.ilmn12.hg19)

# ── Paths ────────────────────────────────────────────────────────────────────
base_dir <- PROJECT_ROOT
csv_dir  <- file.path(base_dir, "results/evaluation")
dir.create(csv_dir, showWarnings = FALSE, recursive = TRUE)

# ── Color palette ────────────────────────────────────────────────────────────
clock_colors <- c(
  "EUR"            = "#3C5488FF",
  "Combined 50/50" = "#F39B7FFF",
  "AFR-Am"         = "#E64B35FF"
)

# ── 1. Load Illumina 450k Annotation ─────────────────────────────────────────
cat("Loading Illumina 450k annotation...\n")
anno <- getAnnotation(IlluminaHumanMethylation450kanno.ilmn12.hg19)
anno_df <- as.data.frame(anno) %>%
  select(Name, chr, pos,
         UCSC_RefGene_Name, UCSC_RefGene_Group,
         Relation_to_Island) %>%
  mutate(CpG = Name)

cat(sprintf("  Annotation loaded: %d CpGs\n\n", nrow(anno_df)))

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

# EUR (N=1650, Iter 29, 157 CpGs)
eur_cpgs <- lc_coefs %>%
  filter(Clock_Type == "EUR", N == 1650, Iteration == 29,
         cpg != "(Intercept)", coefficient != 0) %>%
  pull(cpg)

# AFR-Am (N=1650, Iter 1, 307 CpGs)
afr_cpgs <- lc_coefs %>%
  filter(Clock_Type == "AFR-Am", N == 1650, Iteration == 1,
         cpg != "(Intercept)", coefficient != 0) %>%
  pull(cpg)

# Combined 50/50 (Iter 3, 179 CpGs)
comb_cpgs <- comp_coefs %>%
  filter(Ratio == "50/50", Iteration == 3,
         cpg != "(Intercept)", coefficient != 0) %>%
  pull(cpg)

cat(sprintf("  EUR:            %d CpGs\n", length(eur_cpgs)))
cat(sprintf("  AFR-Am:         %d CpGs\n", length(afr_cpgs)))
cat(sprintf("  Combined 50/50: %d CpGs\n\n", length(comb_cpgs)))

# ── 3. Annotate CpGs with gene names ────────────────────────────────────────

annotate_clock <- function(cpgs, clock_name) {
  df <- tibble(CpG = cpgs, Clock = clock_name) %>%
    left_join(anno_df, by = "CpG")

  # Expand semicolon-separated gene names into one row per gene
  df_expanded <- df %>%
    mutate(Gene = ifelse(UCSC_RefGene_Name == "" | is.na(UCSC_RefGene_Name),
                         "Intergenic", UCSC_RefGene_Name)) %>%
    separate_rows(Gene, sep = ";") %>%
    distinct()

  df_expanded
}

eur_genes_df  <- annotate_clock(eur_cpgs, "EUR")
afr_genes_df  <- annotate_clock(afr_cpgs, "AFR-Am")
comb_genes_df <- annotate_clock(comb_cpgs, "Combined 50/50")

all_genes_df <- bind_rows(eur_genes_df, afr_genes_df, comb_genes_df)

# ── 4. Full annotated table (CpG → gene mapping per clock) ──────────────────
cat("Saving full CpG-to-gene annotation table...\n")

output_table <- all_genes_df %>%
  select(Clock, CpG, Gene, UCSC_RefGene_Group, chr, pos, Relation_to_Island) %>%
  arrange(Clock, CpG, Gene)

write_csv(output_table, file.path(csv_dir, "clock_cpg_gene_annotations.csv"))
cat(sprintf("  → %d rows in clock_cpg_gene_annotations.csv\n\n", nrow(output_table)))

# ── 5. Unique genes per clock ────────────────────────────────────────────────
cat("Unique genes per clock:\n")

eur_genes  <- eur_genes_df %>% filter(Gene != "Intergenic") %>% pull(Gene) %>% unique()
afr_genes  <- afr_genes_df %>% filter(Gene != "Intergenic") %>% pull(Gene) %>% unique()
comb_genes <- comb_genes_df %>% filter(Gene != "Intergenic") %>% pull(Gene) %>% unique()

cat(sprintf("  EUR:            %d unique genes (from %d CpGs)\n", length(eur_genes), length(eur_cpgs)))
cat(sprintf("  AFR-Am:         %d unique genes (from %d CpGs)\n", length(afr_genes), length(afr_cpgs)))
cat(sprintf("  Combined 50/50: %d unique genes (from %d CpGs)\n\n", length(comb_genes), length(comb_cpgs)))

# How many CpGs map to intergenic regions (no gene)?
n_intergenic_eur  <- sum(eur_genes_df$Gene == "Intergenic")
n_intergenic_afr  <- sum(afr_genes_df$Gene == "Intergenic")
n_intergenic_comb <- sum(comb_genes_df$Gene == "Intergenic")

cat("Intergenic CpGs (no annotated gene):\n")
cat(sprintf("  EUR:            %d / %d CpGs\n", n_intergenic_eur, length(eur_cpgs)))
cat(sprintf("  AFR-Am:         %d / %d CpGs\n", n_intergenic_afr, length(afr_cpgs)))
cat(sprintf("  Combined 50/50: %d / %d CpGs\n\n", n_intergenic_comb, length(comb_cpgs)))

# Gene summary per clock
gene_summary <- tibble(
  Clock = c("EUR", "AFR-Am", "Combined 50/50"),
  N_CpGs = c(length(eur_cpgs), length(afr_cpgs), length(comb_cpgs)),
  N_Unique_Genes = c(length(eur_genes), length(afr_genes), length(comb_genes)),
  N_Intergenic_CpGs = c(n_intergenic_eur, n_intergenic_afr, n_intergenic_comb),
  Pct_Intergenic = round(N_Intergenic_CpGs / N_CpGs * 100, 1)
)

write_csv(gene_summary, file.path(csv_dir, "gene_summary_per_clock.csv"))
cat("Saved gene_summary_per_clock.csv\n\n")

# ── 6. Gene-level overlap across clocks ──────────────────────────────────────
cat("=== Gene-level overlap across clocks ===\n")

all_union <- union(union(eur_genes, afr_genes), comb_genes)
core_genes <- Reduce(intersect, list(eur_genes, afr_genes, comb_genes))
eur_afr <- intersect(eur_genes, afr_genes)
eur_comb <- intersect(eur_genes, comb_genes)
afr_comb <- intersect(afr_genes, comb_genes)

# Exclusive sets
eur_only <- setdiff(eur_genes, union(afr_genes, comb_genes))
afr_only <- setdiff(afr_genes, union(eur_genes, comb_genes))
comb_only <- setdiff(comb_genes, union(eur_genes, afr_genes))
eur_afr_only <- setdiff(eur_afr, comb_genes)
eur_comb_only <- setdiff(eur_comb, afr_genes)
afr_comb_only <- setdiff(afr_comb, eur_genes)

cat(sprintf("  Total unique genes (union):         %d\n", length(all_union)))
cat(sprintf("  Core genes (shared by all 3):        %d\n", length(core_genes)))
cat(sprintf("  EUR ∩ AFR-Am only:                  %d\n", length(eur_afr_only)))
cat(sprintf("  EUR ∩ Combined only:                %d\n", length(eur_comb_only)))
cat(sprintf("  AFR-Am ∩ Combined only:             %d\n", length(afr_comb_only)))
cat(sprintf("  EUR only:                           %d\n", length(eur_only)))
cat(sprintf("  AFR-Am only:                        %d\n", length(afr_only)))
cat(sprintf("  Combined only:                      %d\n\n", length(comb_only)))

# Save overlap summary
overlap_df <- tibble(
  Overlap_Group = c("All_three", "EUR_AFR_only", "EUR_Combined_only",
                     "AFR_Combined_only", "EUR_only", "AFR_only", "Combined_only"),
  N_Genes = c(length(core_genes), length(eur_afr_only), length(eur_comb_only),
              length(afr_comb_only), length(eur_only), length(afr_only), length(comb_only))
)
write_csv(overlap_df, file.path(csv_dir, "gene_overlap_across_clocks.csv"))

# ── 7. List the core genes shared by all 3 clocks ───────────────────────────
cat("=== Core genes shared by all 3 clocks ===\n")

if (length(core_genes) > 0) {
  core_gene_details <- all_genes_df %>%
    filter(Gene %in% core_genes, Gene != "Intergenic") %>%
    select(Gene, CpG, Clock, UCSC_RefGene_Group, chr) %>%
    distinct() %>%
    arrange(Gene, Clock)

  write_csv(core_gene_details, file.path(csv_dir, "genes_shared_all_three_clocks.csv"))
  cat(sprintf("  %d core genes:\n", length(core_genes)))
  cat(paste("   ", sort(core_genes), collapse = "\n"), "\n\n")
} else {
  cat("  No genes shared by all three clocks.\n\n")
}

# ── 8. Number of CpGs per gene (top genes by CpG count) ─────────────────────
cat("=== Top genes by number of CpGs mapped (across all clocks) ===\n")

cpg_per_gene <- all_genes_df %>%
  filter(Gene != "Intergenic") %>%
  group_by(Gene) %>%
  summarise(
    N_CpGs_Total = n_distinct(CpG),
    Clocks = paste(sort(unique(Clock)), collapse = ", "),
    N_Clocks = n_distinct(Clock),
    .groups = "drop"
  ) %>%
  arrange(desc(N_CpGs_Total), desc(N_Clocks))

cat("\nTop 30 genes by total CpG count:\n")
print(as.data.frame(head(cpg_per_gene, 30)), row.names = FALSE)
cat("\n")

write_csv(cpg_per_gene, file.path(csv_dir, "genes_ranked_by_cpg_count.csv"))

# ── 9. Print per-clock gene lists ────────────────────────────────────────────
cat("=== EUR Clock genes ===\n")
cat(paste(sort(eur_genes), collapse = ", "), "\n\n")

cat("=== AFR-Am Clock genes ===\n")
cat(paste(sort(afr_genes), collapse = ", "), "\n\n")

cat("=== Combined 50/50 Clock genes ===\n")
cat(paste(sort(comb_genes), collapse = ", "), "\n\n")

cat("=============================================================\n")
cat("  06d: Gene annotation analysis complete.\n")
cat("=============================================================\n")
