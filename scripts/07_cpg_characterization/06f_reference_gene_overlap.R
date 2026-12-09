#!/usr/bin/env Rscript
PROJECT_ROOT <- Sys.getenv("PROJECT_ROOT", unset = ".")  # repo root; see README
# =============================================================================
# 06f_reference_gene_overlap.R
#
# Investigates the gene-level overlap between reference clocks (Horvath, Hannum,
# and Zhang EN) and the gene subsets/partitions identified across our three
# custom clocks (EUR, AFR-Am, and Combined 50/50).
#
# Inputs:
#   results/composition_v2_coefs.csv
#   results/learning_curve_v2_coefs.csv
#
# Outputs:
#   results/evaluation/reference_gene_overlap_summary.csv
#   results/evaluation/reference_cpg_gene_annotations.csv
#   results/evaluation/reference_overlap_with_core_genes.csv
# =============================================================================

library(tidyverse)
library(minfi)
library(IlluminaHumanMethylation450kanno.ilmn12.hg19)
library(methylclockData)

# ── Paths ────────────────────────────────────────────────────────────────────
base_dir <- PROJECT_ROOT
csv_dir  <- file.path(base_dir, "results/evaluation")
dir.create(csv_dir, showWarnings = FALSE, recursive = TRUE)

# ── 1. Load Illumina 450k Annotation ─────────────────────────────────────────
cat("Loading Illumina 450k annotation database...\n")
anno <- getAnnotation(IlluminaHumanMethylation450kanno.ilmn12.hg19)
anno_df <- as.data.frame(anno) %>%
  select(Name, UCSC_RefGene_Name, chr, pos) %>%
  mutate(CpG = Name)

# Helper function to map CpG vector to unique gene set
get_unique_genes <- function(cpgs) {
  df <- tibble(CpG = cpgs) %>%
    left_join(anno_df, by = "CpG") %>%
    filter(!is.na(UCSC_RefGene_Name) & UCSC_RefGene_Name != "") %>%
    separate_rows(UCSC_RefGene_Name, sep = ";") %>%
    pull(UCSC_RefGene_Name) %>%
    unique()
  df
}

# Helper function to get detailed mapping
get_detailed_mapping <- function(cpgs, label) {
  df <- tibble(CpG = cpgs, Clock = label) %>%
    left_join(anno_df, by = "CpG") %>%
    filter(!is.na(UCSC_RefGene_Name) & UCSC_RefGene_Name != "") %>%
    separate_rows(UCSC_RefGene_Name, sep = ";") %>%
    distinct()
  df
}

# ── 2. Load Custom Clocks and Define Partitions ──────────────────────────────
cat("Loading custom clock coefficient data...\n")
comp_coefs <- read_csv(
  file.path(base_dir, "results/composition_v2_coefs.csv"),
  show_col_types = FALSE
)
lc_coefs <- read_csv(
  file.path(base_dir, "results/learning_curve_v2_coefs.csv"),
  show_col_types = FALSE
)

# Extract custom clock CpGs
eur_cpgs  <- lc_coefs %>% filter(Clock_Type == "EUR", N == 1650, Iteration == 29, cpg != "(Intercept)", coefficient != 0) %>% pull(cpg)
afr_cpgs  <- lc_coefs %>% filter(Clock_Type == "AFR-Am", N == 1650, Iteration == 1, cpg != "(Intercept)", coefficient != 0) %>% pull(cpg)
comb_cpgs <- comp_coefs %>% filter(Ratio == "50/50", Iteration == 3, cpg != "(Intercept)", coefficient != 0) %>% pull(cpg)

# Map to genes
eur_genes  <- get_unique_genes(eur_cpgs)
afr_genes  <- get_unique_genes(afr_cpgs)
comb_genes <- get_unique_genes(comb_cpgs)

# Define 7 mutually exclusive partitions
all_three_genes     <- Reduce(intersect, list(eur_genes, afr_genes, comb_genes))
eur_afr_only_genes  <- setdiff(intersect(eur_genes, afr_genes), comb_genes)
eur_comb_only_genes <- setdiff(intersect(eur_genes, comb_genes), afr_genes)
afr_comb_only_genes <- setdiff(intersect(afr_genes, comb_genes), eur_genes)
eur_only_genes      <- setdiff(eur_genes, union(afr_genes, comb_genes))
afr_only_genes      <- setdiff(afr_genes, union(eur_genes, comb_genes))
comb_only_genes     <- setdiff(comb_genes, union(eur_genes, afr_genes))

# Verify partitions are mutually exclusive and sum to union
custom_partitions <- list(
  "All_three" = all_three_genes,
  "EUR_AFR_only" = eur_afr_only_genes,
  "EUR_Combined_only" = eur_comb_only_genes,
  "AFR_Combined_only" = afr_comb_only_genes,
  "EUR_only" = eur_only_genes,
  "AFR_only" = afr_only_genes,
  "Combined_only" = comb_only_genes
)

cat("Custom partitions gene counts:\n")
for (name in names(custom_partitions)) {
  cat(sprintf("  %-20s: %d genes\n", name, length(custom_partitions[[name]])))
}
cat("\n")

# ── 3. Load Reference Clocks ─────────────────────────────────────────────────
cat("Loading reference clocks via methylclockData...\n")

horvath_df <- get_coefHorvath()
cpg_horvath <- horvath_df$CpGmarker[!grepl("Intercept", horvath_df$CpGmarker) & horvath_df$CpGmarker != ""]

hannum_df <- get_coefHannum()
cpg_hannum <- hannum_df$CpGmarker[!grepl("Intercept", hannum_df$CpGmarker) & hannum_df$CpGmarker != ""]

zhang_df <- get_coefEN()
cpg_zhang <- zhang_df$CpGmarker[!grepl("Intercept", zhang_df$CpGmarker) & zhang_df$CpGmarker != "" & grepl("^cg", zhang_df$CpGmarker)]

# Get unique genes
horvath_genes <- get_unique_genes(cpg_horvath)
hannum_genes  <- get_unique_genes(cpg_hannum)
zhang_genes   <- get_unique_genes(cpg_zhang)

# Save reference CpG-to-gene mapping
ref_mappings <- bind_rows(
  get_detailed_mapping(cpg_horvath, "Horvath"),
  get_detailed_mapping(cpg_hannum, "Hannum"),
  get_detailed_mapping(cpg_zhang, "Zhang_EN")
) %>%
  dplyr::rename(Gene = UCSC_RefGene_Name) %>%
  dplyr::select(Clock, CpG, Gene, chr, pos)

write_csv(ref_mappings, file.path(csv_dir, "reference_cpg_gene_annotations.csv"))

cat(sprintf("  Horvath: %d unique genes (from %d CpGs)\n", length(horvath_genes), length(cpg_horvath)))
cat(sprintf("  Hannum:  %d unique genes (from %d CpGs)\n", length(hannum_genes), length(cpg_hannum)))
cat(sprintf("  Zhang:   %d unique genes (from %d CpGs)\n\n", length(zhang_genes), length(cpg_zhang)))

# ── 4. Calculate Overlaps with Custom Partitions ─────────────────────────────
cat("Calculating overlaps...\n")

ref_clocks <- list(
  "Horvath" = horvath_genes,
  "Hannum" = hannum_genes,
  "Zhang_EN" = zhang_genes,
  "Union_Reference" = union(union(horvath_genes, hannum_genes), zhang_genes)
)

overlap_results <- list()

for (ref_name in names(ref_clocks)) {
  ref_set <- ref_clocks[[ref_name]]
  
  for (part_name in names(custom_partitions)) {
    part_set <- custom_partitions[[part_name]]
    shared_genes <- intersect(ref_set, part_set)
    
    overlap_results[[length(overlap_results) + 1]] <- tibble(
      Reference_Clock = ref_name,
      Custom_Partition = part_name,
      Custom_Partition_Size = length(part_set),
      Overlap_Count = length(shared_genes),
      Overlap_Pct_of_Partition = round(length(shared_genes) / length(part_set) * 100, 1),
      Overlap_Genes = paste(sort(shared_genes), collapse = ", ")
    )
  }
}

overlap_summary <- bind_rows(overlap_results)
write_csv(overlap_summary, file.path(csv_dir, "reference_gene_overlap_summary.csv"))

# ── 5. Detailed overlap with the Core 30 Genes ────────────────────────────────
cat("=== Core 30 Genes Overlap Details ===\n")
core_genes <- all_three_genes
cat(sprintf("Custom Clocks Core 30 Genes: %s\n\n", paste(sort(core_genes), collapse = ", ")))

core_overlap_details <- tibble(
  Gene = sort(core_genes)
) %>%
  mutate(
    In_Horvath = Gene %in% horvath_genes,
    In_Hannum = Gene %in% hannum_genes,
    In_Zhang_EN = Gene %in% zhang_genes,
    Total_Reference_Hits = In_Horvath + In_Hannum + In_Zhang_EN
  )

write_csv(core_overlap_details, file.path(csv_dir, "reference_overlap_with_core_genes.csv"))

# Print detailed summary of core genes
print(as.data.frame(core_overlap_details), row.names = FALSE)
cat("\n")

# ── 6. Print summary of counts ────────────────────────────────────────────────
cat("=== Reference Clocks vs Custom Clock Partitions Summary ===\n")
summary_table <- overlap_summary %>%
  dplyr::select(Reference_Clock, Custom_Partition, Overlap_Count, Overlap_Pct_of_Partition) %>%
  pivot_wider(
    names_from = Reference_Clock,
    values_from = c(Overlap_Count, Overlap_Pct_of_Partition),
    names_glue = "{Reference_Clock}_{.value}"
  )

print(as.data.frame(summary_table), row.names = FALSE)

cat("\n=============================================================\n")
cat("  06f: Reference clock gene overlap analysis complete.\n")
cat("=============================================================\n")
