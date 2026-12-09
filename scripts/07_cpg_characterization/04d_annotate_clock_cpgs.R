PROJECT_ROOT <- Sys.getenv("PROJECT_ROOT", unset = ".")  # repo root; see README
# ==============================================================================
# 04d_annotate_clock_cpgs.R
# Annotates custom and reference clock CpGs with genomic regions and island relations
# ==============================================================================

library(dplyr)
library(ggplot2)
library(tidyr)
library(minfi)
library(IlluminaHumanMethylation450kanno.ilmn12.hg19)
library(methylclockData)

cat("===========================================================\n")
cat("  Analysis 4: CpG Annotation — Island & Genomic Region\n")
cat("===========================================================\n\n")

proj_dir <- PROJECT_ROOT
results_dir <- file.path(proj_dir, "results")
fig_dir <- file.path(proj_dir, "results/figures/cpg_characterization")
dir.create(fig_dir, showWarnings = FALSE, recursive = TRUE)

# ---- 1. Load Illumina 450k Annotation Database ----
cat("Loading Illumina 450k Annotation Database (hg19)...\n")
anno <- getAnnotation(IlluminaHumanMethylation450kanno.ilmn12.hg19)
anno_df <- as.data.frame(anno)[, c("Name", "UCSC_RefGene_Group", "Relation_to_Island")]
anno_df$CpG <- rownames(anno_df)

# Clean up multiple mappings (e.g., "Body;Body") by taking the first one
extract_primary <- function(x) {
    sapply(strsplit(as.character(x), ";"), `[`, 1)
}
anno_df$UCSC_RefGene_Group <- extract_primary(anno_df$UCSC_RefGene_Group)
anno_df$UCSC_RefGene_Group[is.na(anno_df$UCSC_RefGene_Group) | anno_df$UCSC_RefGene_Group == ""] <- "Intergenic"

# Group Shore/Shelf categories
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

cat(sprintf("Annotation db loaded: %d CpGs mapped.\n\n", nrow(anno_df)))

# ---- 2. Load Clock CpG Sets ----
cat("Loading custom and reference clock CpG sets...\n")

comp_coefs <- read.csv(file.path(results_dir, "composition_v2_coefs.csv"), stringsAsFactors = FALSE)
lc_coefs <- read.csv(file.path(results_dir, "learning_curve_v2_coefs.csv"), stringsAsFactors = FALSE)

# EUR (N=1650, Iter 29)
cpg_eur <- lc_coefs %>%
    filter(Clock_Type == "EUR", N == 1650, Iteration == 29, cpg != "(Intercept)", coefficient != 0) %>%
    pull(cpg)

# AFR-Am (N=1650, Iter 1)
cpg_afr <- lc_coefs %>%
    filter(Clock_Type == "AFR-Am", N == 1650, Iteration == 1, cpg != "(Intercept)", coefficient != 0) %>%
    pull(cpg)

# Combined 50/50 (Iter 3)
cpg_comb <- comp_coefs %>%
    filter(Ratio == "50/50", Iteration == 3, cpg != "(Intercept)", coefficient != 0) %>%
    pull(cpg)

# Reference clocks
horvath_df <- get_coefHorvath()
cpg_horvath <- horvath_df$CpGmarker[!grepl("Intercept", horvath_df$CpGmarker) & horvath_df$CpGmarker != ""]

hannum_df <- get_coefHannum()
cpg_hannum <- hannum_df$CpGmarker[!grepl("Intercept", hannum_df$CpGmarker) & hannum_df$CpGmarker != ""]

zhang_df <- get_coefEN()
cpg_zhang <- zhang_df$CpGmarker[!grepl("Intercept", zhang_df$CpGmarker) & zhang_df$CpGmarker != "" & grepl("^cg", zhang_df$CpGmarker)]

# Helper to merge with annotation
build_annotated_set <- function(cpgs, label) {
    df <- data.frame(CpG = cpgs, Set = label, stringsAsFactors = FALSE)
    left_join(df, anno_df, by = "CpG")
}

annotated_all <- bind_rows(
    build_annotated_set(cpg_eur, sprintf("EUR Clock\n(N=%d)", length(cpg_eur))),
    build_annotated_set(cpg_comb, sprintf("Combined 50/50\n(N=%d)", length(cpg_comb))),
    build_annotated_set(cpg_afr, sprintf("AFR-Am Clock\n(N=%d)", length(cpg_afr))),
    build_annotated_set(cpg_horvath, sprintf("Horvath\n(N=%d)", length(cpg_horvath))),
    build_annotated_set(cpg_hannum, sprintf("Hannum\n(N=%d)", length(cpg_hannum))),
    build_annotated_set(cpg_zhang, sprintf("Zhang EN\n(N=%d)", length(cpg_zhang)))
)

# Standardize Factors for plotting
gene_levels <- c("TSS1500", "TSS200", "5'UTR", "1stExon", "Body", "3'UTR", "Intergenic")
annotated_all$UCSC_RefGene_Group <- factor(annotated_all$UCSC_RefGene_Group, levels = rev(gene_levels))

island_levels <- c("Island", "Shore", "Shelf", "OpenSea")
annotated_all$Relation_to_Island <- factor(annotated_all$Relation_to_Island, levels = rev(island_levels))

annotated_all$Set <- factor(annotated_all$Set, levels = c(
    sprintf("EUR Clock\n(N=%d)", length(cpg_eur)),
    sprintf("Combined 50/50\n(N=%d)", length(cpg_comb)),
    sprintf("AFR-Am Clock\n(N=%d)", length(cpg_afr)),
    sprintf("Horvath\n(N=%d)", length(cpg_horvath)),
    sprintf("Hannum\n(N=%d)", length(cpg_hannum)),
    sprintf("Zhang EN\n(N=%d)", length(cpg_zhang))
))

# ---- 3. Generate Stacked Bar Charts ----
cat("\nGenerating stacked bar charts...\n")

# A. Genomic Region (UCSC)
p_gene <- ggplot(
    annotated_all %>% filter(!is.na(UCSC_RefGene_Group)),
    aes(x = Set, fill = UCSC_RefGene_Group)
) +
    geom_bar(position = "fill", color = "black", linewidth = 0.3) +
    scale_y_continuous(labels = scales::percent_format()) +
    scale_fill_brewer(palette = "Set3", direction = -1) +
    labs(
        title = "Distribution of Clock CpGs Across Genomic Regions",
        subtitle = "Comparing custom and reference aging clocks",
        x = "", y = "Proportion of CpGs", fill = "Genomic Region"
    ) +
    theme_classic() +
    theme(
        panel.border = element_rect(color = "black", fill = NA),
        plot.title = element_text(face = "bold", size = 12, hjust = 0.5),
        plot.subtitle = element_text(size = 9, hjust = 0.5),
        axis.text.x = element_text(angle = 45, hjust = 1, face = "bold"),
        legend.position = "right"
    )

ggsave(file.path(fig_dir, "distribution_genomic_region.pdf"), p_gene, width = 8, height = 6, dpi = 300)
ggsave(file.path(fig_dir, "distribution_genomic_region.png"), p_gene, width = 8, height = 6, dpi = 300)

# B. CpG Island Relation
p_island <- ggplot(
    annotated_all %>% filter(!is.na(Relation_to_Island)),
    aes(x = Set, fill = Relation_to_Island)
) +
    geom_bar(position = "fill", color = "black", linewidth = 0.3) +
    scale_y_continuous(labels = scales::percent_format()) +
    scale_fill_brewer(palette = "Blues", direction = -1) +
    labs(
        title = "Distribution of Clock CpGs by CpG Island Relation",
        subtitle = "Proportional density around CpG islands, shores, and shelves",
        x = "", y = "Proportion of CpGs", fill = "Island Relation"
    ) +
    theme_classic() +
    theme(
        panel.border = element_rect(color = "black", fill = NA),
        plot.title = element_text(face = "bold", size = 12, hjust = 0.5),
        plot.subtitle = element_text(size = 9, hjust = 0.5),
        axis.text.x = element_text(angle = 45, hjust = 1, face = "bold"),
        legend.position = "right"
    )

ggsave(file.path(fig_dir, "distribution_cpg_islands.pdf"), p_island, width = 8, height = 6, dpi = 300)
ggsave(file.path(fig_dir, "distribution_cpg_islands.png"), p_island, width = 8, height = 6, dpi = 300)

cat("Analysis 4 completed successfully!\n")
