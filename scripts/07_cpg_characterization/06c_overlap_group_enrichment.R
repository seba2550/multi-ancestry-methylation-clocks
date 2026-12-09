PROJECT_ROOT <- Sys.getenv("PROJECT_ROOT", unset = ".")  # repo root; see README
# ==============================================================================
# 06c_overlap_group_enrichment.R
# GO:BP and KEGG enrichment for clock CpG overlap partitions using missMethyl
# ==============================================================================

library(dplyr)
library(ggplot2)
library(tidyr)
library(missMethyl)
library(limma)
library(IlluminaHumanMethylation450kanno.ilmn12.hg19)

cat("===========================================================\n")
cat("  Analysis 6c: Overlap Group Enrichment (GO:BP + KEGG)\n")
cat("===========================================================\n\n")

proj_dir <- PROJECT_ROOT
results_dir <- file.path(proj_dir, "results")
eval_dir <- file.path(proj_dir, "results/evaluation")
fig_dir <- file.path(proj_dir, "results/figures/cpg_characterization")
data_dir <- file.path(proj_dir, "data/processed/learning_curve_data")

dir.create(fig_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(eval_dir, showWarnings = FALSE, recursive = TRUE)

# ---- 1. Load Clock CpG Sets ----
cat("Loading clock coefficients...\n")
comp_coefs <- read.csv(file.path(results_dir, "composition_v2_coefs.csv"), stringsAsFactors = FALSE)
lc_coefs <- read.csv(file.path(results_dir, "learning_curve_v2_coefs.csv"), stringsAsFactors = FALSE)

cpg_eur <- lc_coefs %>%
    filter(Clock_Type == "EUR", N == 1650, Iteration == 29,
           cpg != "(Intercept)", coefficient != 0) %>%
    pull(cpg)

cpg_afr <- lc_coefs %>%
    filter(Clock_Type == "AFR-Am", N == 1650, Iteration == 1,
           cpg != "(Intercept)", coefficient != 0) %>%
    pull(cpg)

cpg_comb <- comp_coefs %>%
    filter(Ratio == "50/50", Iteration == 3,
           cpg != "(Intercept)", coefficient != 0) %>%
    pull(cpg)

cat(sprintf("  EUR: %d CpGs | AFR-Am: %d CpGs | Combined: %d CpGs\n",
            length(cpg_eur), length(cpg_afr), length(cpg_comb)))

# ---- 2. Load Universe (QC-filtered 410,919 CpGs) ----
cat("Loading QC-filtered CpG universe...\n")
universe_file <- file.path(data_dir, "clock_combined_full_eur_cpg_names.txt")
universe_cpgs <- readLines(universe_file)
universe_cpgs <- universe_cpgs[nchar(universe_cpgs) > 0]
cat(sprintf("  Universe: %d CpGs\n\n", length(universe_cpgs)))

# ---- 3. Define Overlap Partitions ----
cat("Computing overlap partitions...\n")

eur_set <- unique(cpg_eur)
afr_set <- unique(cpg_afr)
comb_set <- unique(cpg_comb)

# The 7 Venn diagram partitions
core_all3      <- intersect(intersect(eur_set, afr_set), comb_set)
eur_afr_only   <- setdiff(intersect(eur_set, afr_set), comb_set)
eur_comb_only  <- setdiff(intersect(eur_set, comb_set), afr_set)
afr_comb_only  <- setdiff(intersect(afr_set, comb_set), eur_set)
eur_only       <- setdiff(eur_set, union(afr_set, comb_set))
afr_only       <- setdiff(afr_set, union(eur_set, comb_set))
comb_only      <- setdiff(comb_set, union(eur_set, afr_set))

# Build named list of all groups to test
groups <- list(
    "EUR (full)"              = eur_set,
    "AFR-Am (full)"           = afr_set,
    "Combined (full)"         = comb_set,
    "Core (all 3)"            = core_all3,
    "EUR ∩ AFR only"          = eur_afr_only,
    "EUR ∩ Combined only"     = eur_comb_only,
    "AFR ∩ Combined only"     = afr_comb_only,
    "EUR only"                = eur_only,
    "AFR only"                = afr_only,
    "Combined only"           = comb_only
)

cat("  Partition sizes:\n")
for (nm in names(groups)) {
    cat(sprintf("    %-25s : %d CpGs\n", nm, length(groups[[nm]])))
}

# Sanity check: partitions should sum to total unique CpGs
total_unique <- length(unique(c(eur_set, afr_set, comb_set)))
partition_sum <- length(core_all3) + length(eur_afr_only) + length(eur_comb_only) +
    length(afr_comb_only) + length(eur_only) + length(afr_only) + length(comb_only)
cat(sprintf("\n  Total unique CpGs: %d | Sum of partitions: %d | Match: %s\n\n",
            total_unique, partition_sum, ifelse(total_unique == partition_sum, "YES", "NO")))

# ---- 4. Run gometh() for each group ----
cat("Running gometh() enrichment tests...\n")
cat("  (This may take a few minutes)\n\n")

run_gometh_safe <- function(sig_cpgs, all_cpgs, collection = "GO", genomic.features = "ALL") {
    tryCatch({
        # gometh expects CpG names (cg identifiers)
        # sig.cpg = significant CpGs, all.cpg = universe
        result <- gometh(
            sig.cpg   = sig_cpgs,
            all.cpg   = all_cpgs,
            collection = collection,
            array.type = "450K",
            plot.bias  = FALSE,
            prior.prob = TRUE,
            genomic.features = genomic.features
        )
        return(result)
    }, error = function(e) {
        cat(sprintf("    Error: %s\n", e$message))
        return(NULL)
    })
}

# Store all results
all_go_results <- list()
all_kegg_results <- list()

for (group_name in names(groups)) {
    cpg_list <- groups[[group_name]]
    n_cpg <- length(cpg_list)

    cat(sprintf("  [GO:BP] %-25s (%d CpGs) ... ", group_name, n_cpg))

    if (n_cpg < 5) {
        cat("SKIPPED (< 5 CpGs)\n")
        next
    }

    # GO:BP enrichment
    go_res <- run_gometh_safe(cpg_list, universe_cpgs, collection = "GO")
    if (!is.null(go_res)) {
        # Filter to Biological Process only
        go_bp <- go_res[go_res$ONTOLOGY == "BP", ]
        go_bp <- go_bp[order(go_bp$FDR), ]
        go_bp$Group <- group_name
        go_bp$N_CpGs <- n_cpg
        go_bp$Term_ID <- rownames(go_bp)
        n_sig <- sum(go_bp$FDR < 0.05, na.rm = TRUE)
        cat(sprintf("%d GO:BP terms (FDR < 0.05)\n", n_sig))
        all_go_results[[group_name]] <- go_bp
    } else {
        cat("FAILED\n")
    }

    cat(sprintf("  [KEGG]  %-25s (%d CpGs) ... ", group_name, n_cpg))

    # KEGG enrichment
    kegg_res <- run_gometh_safe(cpg_list, universe_cpgs, collection = "KEGG")
    if (!is.null(kegg_res)) {
        kegg_res <- kegg_res[order(kegg_res$FDR), ]
        kegg_res$Group <- group_name
        kegg_res$N_CpGs <- n_cpg
        kegg_res$Term_ID <- rownames(kegg_res)
        n_sig <- sum(kegg_res$FDR < 0.05, na.rm = TRUE)
        cat(sprintf("%d KEGG pathways (FDR < 0.05)\n", n_sig))
        all_kegg_results[[group_name]] <- kegg_res
    } else {
        cat("FAILED\n")
    }

    cat("\n")
}

# ---- 5. Combine and save results ----
cat("Combining and saving results...\n")

# GO:BP
go_combined <- bind_rows(all_go_results)
go_sig <- go_combined %>%
    filter(FDR < 0.05) %>%
    arrange(FDR)

write.csv(go_combined, file.path(eval_dir, "overlap_enrichment_go_bp_full.csv"), row.names = FALSE)
write.csv(go_sig, file.path(eval_dir, "overlap_enrichment_go_bp.csv"), row.names = FALSE)
cat(sprintf("  GO:BP: %d total significant terms across all groups\n", nrow(go_sig)))

# KEGG
kegg_combined <- bind_rows(all_kegg_results)
kegg_sig <- kegg_combined %>%
    filter(FDR < 0.05) %>%
    arrange(FDR)

write.csv(kegg_combined, file.path(eval_dir, "overlap_enrichment_kegg_full.csv"), row.names = FALSE)
write.csv(kegg_sig, file.path(eval_dir, "overlap_enrichment_kegg.csv"), row.names = FALSE)
cat(sprintf("  KEGG: %d total significant pathways across all groups\n\n", nrow(kegg_sig)))

# ---- 6. Visualization: GO:BP Dot Plot ----
cat("Generating GO:BP enrichment dot plot...\n")

# Take top 10 per group (by FDR)
go_top10 <- go_combined %>%
    filter(FDR < 0.05) %>%
    group_by(Group) %>%
    slice_min(order_by = FDR, n = 10, with_ties = FALSE) %>%
    ungroup()

if (nrow(go_top10) > 0) {
    # Compute gene ratio (DE / N for the term)
    go_top10 <- go_top10 %>%
        mutate(
            GeneRatio = DE / N,
            neg_log10_fdr = -log10(pmax(FDR, 1e-30)),
            TERM_short = ifelse(nchar(TERM) > 50,
                                paste0(substr(TERM, 1, 47), "..."),
                                TERM)
        )

    # Order groups
    group_order <- c("EUR (full)", "Combined (full)", "AFR-Am (full)",
                     "Core (all 3)", "EUR ∩ AFR only", "EUR ∩ Combined only",
                     "AFR ∩ Combined only", "EUR only", "AFR only", "Combined only")
    go_top10$Group <- factor(go_top10$Group, levels = intersect(group_order, unique(go_top10$Group)))

    p_dot <- ggplot(go_top10, aes(x = GeneRatio, y = reorder(TERM_short, GeneRatio))) +
        geom_point(aes(size = DE, color = neg_log10_fdr)) +
        scale_color_gradient(low = "#FFEDA0", high = "#E31A1C",
                             name = expression(-log[10](FDR))) +
        scale_size_continuous(name = "Gene Count", range = c(2, 7)) +
        facet_wrap(~ Group, scales = "free_y", ncol = 2) +
        labs(
            title = "GO Biological Process Enrichment by CpG Overlap Group",
            subtitle = "Top 10 terms per group (FDR < 0.05) | Universe: 410,919 QC-filtered CpGs",
            x = "Gene Ratio (DE / N)",
            y = ""
        ) +
        theme_classic() +
        theme(
            panel.border = element_rect(color = "black", fill = NA),
            plot.title = element_text(face = "bold", size = 12, hjust = 0.5),
            plot.subtitle = element_text(size = 9, hjust = 0.5),
            strip.background = element_rect(fill = "gray95", color = "black"),
            strip.text = element_text(face = "bold", size = 9),
            axis.text.y = element_text(size = 7),
            legend.position = "right"
        )

    # Dynamic height based on facets
    n_facets <- length(unique(go_top10$Group))
    plot_height <- max(8, ceiling(n_facets / 2) * 5)

    ggsave(file.path(fig_dir, "overlap_enrichment_dotplot.pdf"), p_dot,
           width = 14, height = plot_height, dpi = 300, limitsize = FALSE)
    ggsave(file.path(fig_dir, "overlap_enrichment_dotplot.png"), p_dot,
           width = 14, height = plot_height, dpi = 300, limitsize = FALSE)
    cat("  Dot plot saved.\n")
} else {
    cat("  No significant GO:BP terms to plot.\n")
}

# ---- 7. Visualization: Enrichment Heatmap ----
cat("Generating cross-group enrichment heatmap...\n")

# Get top terms across all groups
go_top_terms <- go_combined %>%
    filter(FDR < 0.05) %>%
    group_by(TERM) %>%
    summarise(min_fdr = min(FDR), n_groups = n(), .groups = "drop") %>%
    arrange(min_fdr) %>%
    head(30) %>%
    pull(TERM)

if (length(go_top_terms) > 0) {
    hm_data <- go_combined %>%
        filter(TERM %in% go_top_terms) %>%
        mutate(neg_log10_fdr = -log10(pmax(FDR, 1e-30))) %>%
        select(Group, TERM, neg_log10_fdr)

    # Pivot to wide matrix
    hm_wide <- hm_data %>%
        pivot_wider(names_from = Group, values_from = neg_log10_fdr, values_fill = 0)

    hm_mat <- as.matrix(hm_wide[, -1])
    rownames(hm_mat) <- ifelse(nchar(hm_wide$TERM) > 60,
                                paste0(substr(hm_wide$TERM, 1, 57), "..."),
                                hm_wide$TERM)

    # Order columns
    col_order <- intersect(group_order, colnames(hm_mat))
    hm_mat <- hm_mat[, col_order, drop = FALSE]

    # Cluster rows
    if (nrow(hm_mat) > 2) {
        row_clust <- hclust(dist(hm_mat))
        hm_mat <- hm_mat[row_clust$order, , drop = FALSE]
    }

    # Convert to long for ggplot
    hm_long <- as.data.frame(hm_mat)
    hm_long$Term <- rownames(hm_mat)
    hm_long <- hm_long %>%
        pivot_longer(-Term, names_to = "Group", values_to = "neg_log10_fdr")
    hm_long$Term <- factor(hm_long$Term, levels = rownames(hm_mat))
    hm_long$Group <- factor(hm_long$Group, levels = col_order)

    p_hm <- ggplot(hm_long, aes(x = Group, y = Term, fill = neg_log10_fdr)) +
        geom_tile(color = "white", linewidth = 0.5) +
        scale_fill_gradient2(
            low = "white", mid = "#FDAE61", high = "#D73027",
            midpoint = max(hm_long$neg_log10_fdr, na.rm = TRUE) / 2,
            name = expression(-log[10](FDR))
        ) +
        labs(
            title = "GO:BP Enrichment Across CpG Overlap Groups",
            subtitle = "Top 30 enriched terms (FDR < 0.05) | Universe: 410,919 QC-filtered CpGs",
            x = "", y = ""
        ) +
        theme_minimal() +
        theme(
            plot.title = element_text(face = "bold", size = 12, hjust = 0.5),
            plot.subtitle = element_text(size = 9, hjust = 0.5),
            axis.text.x = element_text(angle = 45, hjust = 1, face = "bold", size = 8),
            axis.text.y = element_text(size = 7),
            panel.grid = element_blank()
        )

    ggsave(file.path(fig_dir, "overlap_enrichment_heatmap.pdf"), p_hm,
           width = 12, height = max(8, nrow(hm_mat) * 0.35), dpi = 300, limitsize = FALSE)
    ggsave(file.path(fig_dir, "overlap_enrichment_heatmap.png"), p_hm,
           width = 12, height = max(8, nrow(hm_mat) * 0.35), dpi = 300, limitsize = FALSE)
    cat("  Heatmap saved.\n")
} else {
    cat("  No significant terms for heatmap.\n")
}

# ---- 8. Visualization: KEGG Bar Chart ----
cat("Generating KEGG enrichment bar chart...\n")

kegg_top <- kegg_combined %>%
    filter(FDR < 0.05) %>%
    group_by(Group) %>%
    slice_min(order_by = FDR, n = 10, with_ties = FALSE) %>%
    ungroup()

if (nrow(kegg_top) > 0) {
    kegg_top <- kegg_top %>%
        mutate(
            neg_log10_fdr = -log10(pmax(FDR, 1e-30)),
            Description_short = ifelse(nchar(Description) > 45,
                                       paste0(substr(Description, 1, 42), "..."),
                                       Description)
        )

    kegg_top$Group <- factor(kegg_top$Group, levels = intersect(group_order, unique(kegg_top$Group)))

    p_kegg <- ggplot(kegg_top, aes(x = neg_log10_fdr, y = reorder(Description_short, neg_log10_fdr))) +
        geom_col(aes(fill = Group), alpha = 0.85, color = "black", linewidth = 0.3) +
        facet_wrap(~ Group, scales = "free_y", ncol = 2) +
        scale_fill_brewer(palette = "Set2") +
        labs(
            title = "KEGG Pathway Enrichment by CpG Overlap Group",
            subtitle = "Top 10 pathways per group (FDR < 0.05) | Universe: 410,919 QC-filtered CpGs",
            x = expression(-log[10](FDR)),
            y = ""
        ) +
        theme_classic() +
        theme(
            panel.border = element_rect(color = "black", fill = NA),
            plot.title = element_text(face = "bold", size = 12, hjust = 0.5),
            plot.subtitle = element_text(size = 9, hjust = 0.5),
            strip.background = element_rect(fill = "gray95", color = "black"),
            strip.text = element_text(face = "bold", size = 9),
            axis.text.y = element_text(size = 7),
            legend.position = "none"
        )

    n_facets_kegg <- length(unique(kegg_top$Group))
    kegg_height <- max(6, ceiling(n_facets_kegg / 2) * 4)

    ggsave(file.path(fig_dir, "overlap_enrichment_kegg_bar.pdf"), p_kegg,
           width = 14, height = kegg_height, dpi = 300, limitsize = FALSE)
    ggsave(file.path(fig_dir, "overlap_enrichment_kegg_bar.png"), p_kegg,
           width = 14, height = kegg_height, dpi = 300, limitsize = FALSE)
    cat("  KEGG bar chart saved.\n")
} else {
    cat("  No significant KEGG pathways to plot.\n")
}

# ---- 9. Summary table ----
cat("\n========== ENRICHMENT SUMMARY ==========\n")
cat("Groups with significant GO:BP terms (FDR < 0.05):\n")
go_summary <- go_sig %>%
    group_by(Group) %>%
    summarise(N_sig_terms = n(), Top_term = TERM[1], Top_FDR = min(FDR), .groups = "drop") %>%
    arrange(Top_FDR)
for (i in seq_len(nrow(go_summary))) {
    cat(sprintf("  %-25s : %3d terms (top: %s, FDR=%.2e)\n",
                go_summary$Group[i], go_summary$N_sig_terms[i],
                substr(go_summary$Top_term[i], 1, 40), go_summary$Top_FDR[i]))
}

cat("\nGroups with significant KEGG pathways (FDR < 0.05):\n")
kegg_summary <- kegg_sig %>%
    group_by(Group) %>%
    summarise(N_sig_pathways = n(), Top_pathway = Description[1], Top_FDR = min(FDR), .groups = "drop") %>%
    arrange(Top_FDR)
if (nrow(kegg_summary) > 0) {
    for (i in seq_len(nrow(kegg_summary))) {
        cat(sprintf("  %-25s : %3d pathways (top: %s, FDR=%.2e)\n",
                    kegg_summary$Group[i], kegg_summary$N_sig_pathways[i],
                    substr(kegg_summary$Top_pathway[i], 1, 40), kegg_summary$Top_FDR[i]))
    }
} else {
    cat("  None\n")
}

cat("\nAnalysis 6c completed successfully!\n")
