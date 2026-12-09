PROJECT_ROOT <- Sys.getenv("PROJECT_ROOT", unset = ".")  # repo root; see README
# ==============================================================================
# 04c_delta_beta_median_clocks.R
# Delta-beta analysis for representativecustom clocks vs background
# ==============================================================================

library(dplyr)
library(ggplot2)
library(tidyr)

cat("===========================================================\n")
cat("  Analysis 3: Delta-Beta Analysis for Median Clocks\n")
cat("===========================================================\n\n")

proj_dir <- PROJECT_ROOT
data_dir <- file.path(proj_dir, "data/processed/learning_curve_data")
results_dir <- file.path(proj_dir, "results")
fig_dir <- file.path(proj_dir, "results/figures/cpg_characterization")
eval_dir <- file.path(proj_dir, "results/evaluation")

dir.create(fig_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(eval_dir, showWarnings = FALSE, recursive = TRUE)

# ---- 1. Memory-efficient test sample means loader function ----
load_test_means <- function(prefix, test_ids) {
    dim_lines <- readLines(paste0(prefix, "_X_dims.txt"))
    dim1 <- as.integer(dim_lines[1]) # CpGs
    dim2 <- as.integer(dim_lines[2]) # Samples
    orientation <- ifelse(length(dim_lines) >= 3, dim_lines[3], "samples_cpgs")
    cpg_names <- readLines(paste0(prefix, "_cpg_names.txt"))
    cpg_names <- cpg_names[nchar(cpg_names) > 0]
    y_df <- read.csv(paste0(prefix, "_y.csv"), stringsAsFactors = FALSE)
    
    test_indices <- which(y_df$sample_id %in% test_ids)
    n_test <- length(test_indices)
    
    cat("Reading raw binary data from", paste0(prefix, "_X.bin"), "...\n")
    con <- file(paste0(prefix, "_X.bin"), "rb")
    raw_data <- readBin(con, what = "double", n = dim1 * dim2)
    close(con)
    
    cat("Extracting test sample elements...\n")
    if (orientation == "cpgs_samples") {
        # CpG major ordering: test sample values for CpG k are at: k * dim2 + test_indices
        flat_indices <- rep(test_indices, dim1) + rep((0:(dim1 - 1)) * dim2, each = n_test)
        test_data <- raw_data[flat_indices]
        
        # Free raw_data and indices as early as possible to minimize peak memory
        rm(raw_data, flat_indices)
        gc(verbose = FALSE)
        
        cat("Creating test matrix...\n")
        test_mat <- matrix(test_data, nrow = n_test, ncol = dim1, byrow = FALSE)
        colnames(test_mat) <- cpg_names
        rownames(test_mat) <- y_df$sample_id[test_indices]
        rm(test_data)
        gc(verbose = FALSE)
    } else {
        # Samples major ordering
        flat_indices <- rep((test_indices - 1) * dim1, each = dim1) + rep(1:dim1, n_test)
        test_data <- raw_data[flat_indices]
        
        rm(raw_data, flat_indices)
        gc(verbose = FALSE)
        
        cat("Creating test matrix...\n")
        test_mat <- matrix(test_data, nrow = n_test, ncol = dim1, byrow = TRUE)
        colnames(test_mat) <- cpg_names
        rownames(test_mat) <- y_df$sample_id[test_indices]
        rm(test_data)
        gc(verbose = FALSE)
    }
    
    cat("Computing CpG column means...\n")
    means <- colMeans(test_mat, na.rm = TRUE)
    rm(test_mat)
    gc(verbose = FALSE)
    return(means)
}

# ---- 2. Extract representative clock CpGs ----
cat("Loading coefficients and extracting CpG lists...\n")

comp_coefs <- read.csv(file.path(results_dir, "composition_v2_coefs.csv"), stringsAsFactors = FALSE)
lc_coefs <- read.csv(file.path(results_dir, "learning_curve_v2_coefs.csv"), stringsAsFactors = FALSE)

# EUR Iter 29
cpg_eur <- lc_coefs %>%
    filter(Clock_Type == "EUR", N == 1650, Iteration == 29, cpg != "(Intercept)", coefficient != 0) %>%
    pull(cpg)

# AFR-Am Iter 1
cpg_afr <- lc_coefs %>%
    filter(Clock_Type == "AFR-Am", N == 1650, Iteration == 1, cpg != "(Intercept)", coefficient != 0) %>%
    pull(cpg)

# Combined 50/50 Iter 3
cpg_comb <- comp_coefs %>%
    filter(Ratio == "50/50", Iteration == 3, cpg != "(Intercept)", coefficient != 0) %>%
    pull(cpg)

cat(sprintf("Extracted CpGs: EUR = %d, AFR-Am = %d, Combined = %d\n", length(cpg_eur), length(cpg_afr), length(cpg_comb)))

# ---- 3. Load EUR matrix and compute test sample means ----
cat("\nLoading EUR test sample means...\n")
eur_test_ids <- read.csv(file.path(data_dir, "split_eur_test.csv"), stringsAsFactors = FALSE)$sample_id
mean_eur <- load_test_means(file.path(data_dir, "clock_combined_full_eur"), eur_test_ids)

# ---- 4. Load AFR matrix and compute test sample means ----
cat("\nLoading AFR test sample means...\n")
afr_test_ids <- read.csv(file.path(data_dir, "split_afr_test.csv"), stringsAsFactors = FALSE)$sample_id
mean_afr <- load_test_means(file.path(data_dir, "clock_combined_full_afr"), afr_test_ids)

# ---- 5. Align and compute absolute delta-beta ----
cat("\nAligning CpGs and computing absolute delta-beta...\n")
shared_cpgs <- intersect(names(mean_eur), names(mean_afr))
cat(sprintf("Number of shared CpGs: %d\n", length(shared_cpgs)))

mean_eur_aligned <- mean_eur[shared_cpgs]
mean_afr_aligned <- mean_afr[shared_cpgs]
delta_beta <- abs(mean_eur_aligned - mean_afr_aligned)

df_db <- data.frame(
    CpG = shared_cpgs,
    Delta_Beta = delta_beta,
    stringsAsFactors = FALSE
)

# ---- 6. Filter delta-beta for each clock ----
eur_db <- df_db %>% filter(CpG %in% cpg_eur) %>% mutate(Clock = "EUR Clock\n(Iter 29)")
afr_db <- df_db %>% filter(CpG %in% cpg_afr) %>% mutate(Clock = "AFR-Am Clock\n(Iter 1)")
comb_db <- df_db %>% filter(CpG %in% cpg_comb) %>% mutate(Clock = "Combined 50/50 Clock\n(Iter 3)")
bg_db <- df_db %>% mutate(Clock = "Background\n(All CpGs)")

plot_df <- bind_rows(eur_db, afr_db, comb_db, bg_db)
plot_df$Clock <- factor(plot_df$Clock, levels = c(
    "Background\n(All CpGs)",
    "EUR Clock\n(Iter 29)",
    "Combined 50/50 Clock\n(Iter 3)",
    "AFR-Am Clock\n(Iter 1)"
))

# ---- 7. Run Wilcoxon tests ----
cat("\nRunning Wilcoxon rank-sum tests vs. background...\n")
p_eur <- wilcox.test(eur_db$Delta_Beta, bg_db$Delta_Beta, alternative = "two.sided")$p.value
p_afr <- wilcox.test(afr_db$Delta_Beta, bg_db$Delta_Beta, alternative = "two.sided")$p.value
p_comb <- wilcox.test(comb_db$Delta_Beta, bg_db$Delta_Beta, alternative = "two.sided")$p.value

cat(sprintf("  EUR vs. Background: p = %.3e\n", p_eur))
cat(sprintf("  AFR-Am vs. Background: p = %.3e\n", p_afr))
cat(sprintf("  Combined vs. Background: p = %.3e\n", p_comb))

# ---- 8. Save summary statistics CSV ----
cat("\nSaving summary table CSV...\n")
summary_stats <- plot_df %>%
    group_by(Clock) %>%
    summarise(
        Mean_Delta_Beta = mean(Delta_Beta, na.rm = TRUE),
        Median_Delta_Beta = median(Delta_Beta, na.rm = TRUE),
        .groups = "drop"
    ) %>%
    mutate(
        Wilcoxon_p_value = case_when(
            Clock == "EUR Clock\n(Iter 29)" ~ p_eur,
            Clock == "AFR-Am Clock\n(Iter 1)" ~ p_afr,
            Clock == "Combined 50/50 Clock\n(Iter 3)" ~ p_comb,
            TRUE ~ as.numeric(NA)
        )
    )

write.csv(summary_stats, file.path(eval_dir, "delta_beta_summary.csv"), row.names = FALSE)

# ---- 9. Plot Delta-Beta distributions ----
cat("\nGenerating density and boxplots...\n")
color_map <- c(
    "Background\n(All CpGs)" = "gray70",
    "EUR Clock\n(Iter 29)" = "#3C5488FF",
    "Combined 50/50 Clock\n(Iter 3)" = "#F39B7FFF",
    "AFR-Am Clock\n(Iter 1)" = "#E64B35FF"
)

# A. Density Plot
means_df <- plot_df %>%
    group_by(Clock) %>%
    summarise(mean_db = mean(Delta_Beta, na.rm = TRUE))

p_dens <- ggplot(plot_df, aes(x = Delta_Beta, fill = Clock, color = Clock)) +
    geom_density(alpha = 0.35, linewidth = 0.5) +
    geom_vline(data = means_df, aes(xintercept = mean_db, color = Clock), linetype = "dashed", linewidth = 0.8) +
    scale_fill_manual(values = color_map) +
    scale_color_manual(values = color_map) +
    coord_cartesian(xlim = c(0, 0.2)) +
    labs(
        title = "Absolute Delta Beta Distributions Across Custom Clocks",
        subtitle = "Zoomed to x in [0, 0.2] | Dashed lines indicate means",
        x = "Absolute Difference in Average DNAm (|Delta Beta| EUR vs. AFR-Am)",
        y = "Density",
        fill = "Group",
        color = "Group"
    ) +
    theme_classic() +
    theme(
        panel.border = element_rect(color = "black", fill = NA),
        plot.title = element_text(face = "bold", size = 12, hjust = 0.5),
        plot.subtitle = element_text(size = 9, hjust = 0.5),
        legend.position = "bottom"
    )

ggsave(file.path(fig_dir, "delta_beta_density.pdf"), p_dens, width = 8, height = 5.5, dpi = 300)
ggsave(file.path(fig_dir, "delta_beta_density.png"), p_dens, width = 8, height = 5.5, dpi = 300)

# B. Boxplot Comparison
p_box <- ggplot(plot_df, aes(x = Clock, y = Delta_Beta, fill = Clock)) +
    geom_boxplot(alpha = 0.7, outlier.size = 0.5, outlier.alpha = 0.5, linewidth = 0.5, color = "black") +
    scale_fill_manual(values = color_map) +
    coord_cartesian(ylim = c(0, 0.3)) +
    labs(
        title = "Absolute Delta Beta of Selected CpGs vs. Background",
        subtitle = "Outliers visible up to y = 0.3",
        x = "Group",
        y = "Absolute Difference in Average DNAm (|Delta Beta|)"
    ) +
    theme_classic() +
    theme(
        panel.border = element_rect(color = "black", fill = NA),
        plot.title = element_text(face = "bold", size = 12, hjust = 0.5),
        plot.subtitle = element_text(size = 9, hjust = 0.5),
        legend.position = "none"
    )

ggsave(file.path(fig_dir, "delta_beta_boxplot.pdf"), p_box, width = 8, height = 5.5, dpi = 300)
ggsave(file.path(fig_dir, "delta_beta_boxplot.png"), p_box, width = 8, height = 5.5, dpi = 300)

cat("Analysis 3 completed successfully!\n")
