PROJECT_ROOT <- Sys.getenv("PROJECT_ROOT", unset = ".")  # repo root; see README
# ==============================================================================
# 04b_jaccard_heatmap.R
# Pairwise Jaccard similarity across representative custom clocks and reference clocks
# ==============================================================================

library(dplyr)
library(tidyr)
library(ggplot2)
library(methylclockData)
library(ggvenn)

cat("===========================================================\n")
cat("  Analysis 2: Jaccard Similarity Heatmap Across Clocks\n")
cat("===========================================================\n\n")

proj_dir <- PROJECT_ROOT
results_dir <- file.path(proj_dir, "results")
fig_dir <- file.path(proj_dir, "results/figures/cpg_characterization")
eval_dir <- file.path(proj_dir, "results/evaluation")

dir.create(fig_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(eval_dir, showWarnings = FALSE, recursive = TRUE)

# ---- 1. Select representative iterations programmatically ----
cat("Identifying representative iterations...\n")

# Load metrics to find median representatives for composition ratios
comp_metrics <- read.csv(file.path(eval_dir, "composition_v2_metrics.csv"), stringsAsFactors = FALSE)

get_closest_to_median_iter <- function(df, ratio_val) {
    if (ratio_val == "50/50") {
        # Combined (50/50) iteration 3 is predefined (closest to median avg MAE of EUR+AFR)
        return(3)
    }
    # For others, find closest to median MAE_Inv on EUR_Test
    sub_df <- df %>% filter(Ratio == ratio_val, Test_Dataset == "EUR_Test")
    med_mae <- median(sub_df$MAE_Inv, na.rm = TRUE)
    closest_iter <- sub_df$Iteration[which.min(abs(sub_df$MAE_Inv - med_mae))]
    return(closest_iter)
}

ratios <- c("100/0", "75/25", "50/50", "25/75", "0/100")
ratio_iters <- sapply(ratios, function(r) get_closest_to_median_iter(comp_metrics, r))
cat("Selected composition iterations:\n")
print(ratio_iters)

# Learning curve v2 representatives
# EUR (N=1650): Iteration 29
# AFR-Am (N=1650): Iteration 1
eur_lc_iter <- 29
afr_lc_iter <- 1

# ---- 2. Extract CpG sets from coefficient files ----
cat("Loading coefficients and extracting CpG sets...\n")

# Load coef tables
comp_coefs <- read.csv(file.path(results_dir, "composition_v2_coefs.csv"), stringsAsFactors = FALSE)
lc_coefs <- read.csv(file.path(results_dir, "learning_curve_v2_coefs.csv"), stringsAsFactors = FALSE)

# Helper to get non-zero CpGs
get_nonzero_cpgs_comp <- function(ratio_val, iter_val) {
    comp_coefs %>%
        filter(Ratio == ratio_val, Iteration == iter_val, cpg != "(Intercept)", coefficient != 0) %>%
        pull(cpg)
}

get_nonzero_cpgs_lc <- function(clock_val, n_val, iter_val) {
    lc_coefs %>%
        filter(Clock_Type == clock_val, N == n_val, Iteration == iter_val, cpg != "(Intercept)", coefficient != 0) %>%
        pull(cpg)
}

# Collect custom clock CpG sets
cpg_sets <- list()
cpg_sets[["EUR (N=1650)"]] <- get_nonzero_cpgs_lc("EUR", 1650, eur_lc_iter)
cpg_sets[["100/0"]] <- get_nonzero_cpgs_comp("100/0", ratio_iters["100/0"])
cpg_sets[["75/25"]] <- get_nonzero_cpgs_comp("75/25", ratio_iters["75/25"])
cpg_sets[["50/50"]] <- get_nonzero_cpgs_comp("50/50", ratio_iters["50/50"])
cpg_sets[["25/75"]] <- get_nonzero_cpgs_comp("25/75", ratio_iters["25/75"])
cpg_sets[["0/100"]] <- get_nonzero_cpgs_comp("0/100", ratio_iters["0/100"])
cpg_sets[["AFR-Am (N=1650)"]] <- get_nonzero_cpgs_lc("AFR-Am", 1650, afr_lc_iter)

# Load external reference clocks
horvath_df <- get_coefHorvath()
cpg_sets[["Horvath"]] <- horvath_df$CpGmarker[!grepl("Intercept", horvath_df$CpGmarker) & horvath_df$CpGmarker != ""]

hannum_df <- get_coefHannum()
cpg_sets[["Hannum"]] <- hannum_df$CpGmarker[!grepl("Intercept", hannum_df$CpGmarker) & hannum_df$CpGmarker != ""]

zhang_df <- get_coefEN()
cpg_sets[["Zhang EN"]] <- zhang_df$CpGmarker[!grepl("Intercept", zhang_df$CpGmarker) & zhang_df$CpGmarker != "" & grepl("^cg", zhang_df$CpGmarker)]

# Print CpG set sizes
cat("\nCpG Set Sizes:\n")
for (name in names(cpg_sets)) {
    cat(sprintf("  %-16s : %d CpGs\n", name, length(cpg_sets[[name]])))
}

# ---- 3. Compute pairwise overlap and Jaccard index ----
cat("\nComputing pairwise Jaccard similarities...\n")
clock_names <- names(cpg_sets)
n_clocks <- length(clock_names)

pairwise_results <- data.frame()
jaccard_matrix <- matrix(0, nrow = n_clocks, ncol = n_clocks, dimnames = list(clock_names, clock_names))

for (i in 1:n_clocks) {
    for (j in 1:n_clocks) {
        cpg_a <- cpg_sets[[clock_names[i]]]
        cpg_b <- cpg_sets[[clock_names[j]]]
        
        intersection <- length(intersect(cpg_a, cpg_b))
        union_set <- length(union(cpg_a, cpg_b))
        jaccard <- ifelse(union_set > 0, intersection / union_set, 0)
        
        jaccard_matrix[i, j] <- jaccard
        
        # Save unique pair results to data frame
        if (i <= j) {
            pairwise_results <- bind_rows(pairwise_results, data.frame(
                Clock_1 = clock_names[i],
                Clock_2 = clock_names[j],
                Intersection = intersection,
                Union = union_set,
                Jaccard = jaccard
            ))
        }
    }
}

# Export pairwise overlap table
write.csv(pairwise_results, file.path(eval_dir, "pairwise_overlap.csv"), row.names = FALSE)
cat("Exported pairwise_overlap.csv\n")

# ---- 4. Plot Jaccard similarity heatmap ----
cat("Plotting Jaccard heatmap...\n")

# Convert matrix to long format for ggplot
jaccard_long <- as.data.frame(jaccard_matrix) %>%
    mutate(Clock_1 = rownames(.)) %>%
    pivot_longer(cols = -Clock_1, names_to = "Clock_2", values_to = "Jaccard")

# Order the clocks logically
logical_order <- c(
    "EUR (N=1650)",
    "100/0",
    "75/25",
    "50/50",
    "25/75",
    "0/100",
    "AFR-Am (N=1650)",
    "Horvath",
    "Hannum",
    "Zhang EN"
)

jaccard_long$Clock_1 <- factor(jaccard_long$Clock_1, levels = logical_order)
jaccard_long$Clock_2 <- factor(jaccard_long$Clock_2, levels = logical_order)

# Create heatmap
p_heatmap <- ggplot(jaccard_long, aes(x = Clock_1, y = Clock_2, fill = Jaccard)) +
    geom_tile(color = "black", linewidth = 0.3) +
    geom_text(aes(label = sprintf("%.2f", Jaccard)), color = "black", size = 3) +
    scale_fill_gradient(low = "white", high = "#2ca02c", limits = c(0, 1)) +
    theme_classic() +
    labs(
        title = "Pairwise Jaccard Similarity Across Aging Clocks",
        subtitle = "Reflects the proportion of shared CpG features: |A intersect B| / |A union B|",
        x = "", y = "", fill = "Jaccard Index"
    ) +
    theme(
        panel.border = element_rect(color = "black", fill = NA),
        plot.title = element_text(face = "bold", size = 12, hjust = 0.5),
        plot.subtitle = element_text(size = 9, hjust = 0.5),
        axis.text.x = element_text(angle = 45, hjust = 1, face = "bold"),
        axis.text.y = element_text(face = "bold")
    )

ggsave(file.path(fig_dir, "jaccard_heatmap.pdf"), p_heatmap, width = 8.5, height = 7, dpi = 300)
ggsave(file.path(fig_dir, "jaccard_heatmap.png"), p_heatmap, width = 8.5, height = 7, dpi = 300)

# ---- 5. Generate Venn diagram for EUR / AFR-Am / Combined (50/50) ----
cat("Generating Venn diagram...\n")

venn_list <- list(
    "EUR\n(N=1650)" = cpg_sets[["EUR (N=1650)"]],
    "AFR-Am\n(N=1650)" = cpg_sets[["AFR-Am (N=1650)"]],
    "Combined (50/50)\n(Ratio 50/50)" = cpg_sets[["50/50"]]
)

p_venn <- ggvenn(
    venn_list,
    fill_color = c("#3C5488FF", "#E64B35FF", "#F39B7FFF"),
    stroke_size = 0.5,
    set_name_size = 3.5,
    text_size = 3.5
) +
    labs(
        title = "CpG Overlap: EUR vs. AFR-Am vs. Combined (50/50) Clocks",
        subtitle = "Representative median iterations at sample size N=1650"
    ) +
    theme(
        plot.title = element_text(face = "bold", size = 12, hjust = 0.5),
        plot.subtitle = element_text(size = 9, hjust = 0.5)
    )

ggsave(file.path(fig_dir, "cpg_overlap_venn_v2.pdf"), p_venn, width = 7, height = 6.5, dpi = 300)
ggsave(file.path(fig_dir, "cpg_overlap_venn_v2.png"), p_venn, width = 7, height = 6.5, dpi = 300)

cat("Analysis 2 completed successfully!\n")
