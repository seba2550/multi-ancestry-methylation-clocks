PROJECT_ROOT <- Sys.getenv("PROJECT_ROOT", unset = ".")  # repo root; see README
FULL_ROOT <- file.path(PROJECT_ROOT, "Aim_2_v2/two_clock_methylation")  # Combined_Full clock workspace
# ==============================================================================
# evaluate_full_clock.R
# Compare Single Combined Full Clock vs External Clocks on MAGENTA
# ==============================================================================

library(dplyr)
library(ggplot2)
library(tidyr)
library(readxl)
options(ExperimentHub.ask=FALSE)
options(AnnotationHub.ask=FALSE)

cat("Loading methylclock libraries (might take a sec if downloading Hub objects)...\n")
suppressPackageStartupMessages(library(methylclockData))
suppressPackageStartupMessages(library(methylclock))

cat("===========================================================\n")
cat("  Evaluating Single Combined Clock vs External Clocks\n")
cat("  Test Dataset: MAGENTA\n")
cat("===========================================================\n\n")

# ---- Configuration ----
PROJECT_DIR <- FULL_ROOT
ANALYSIS_DIR <- file.path(PROJECT_DIR, "full_dataset_analysis")
MODEL_DIR <- file.path(ANALYSIS_DIR, "models")
RESULTS_DIR <- file.path(ANALYSIS_DIR, "results")
FIG_DIR <- file.path(ANALYSIS_DIR, "figures")

dir.create(RESULTS_DIR, showWarnings = FALSE, recursive = TRUE)
dir.create(FIG_DIR, showWarnings = FALSE, recursive = TRUE)

# ---- Helper Functions ----
anti_transform_age <- function(x, adult_age = 20) {
    ifelse(x <= 0, exp(x + log(adult_age + 1)) - 1,
        x * (adult_age + 1) + adult_age
    )
}

predict_from_coefs <- function(coefs, beta_matrix, cpg_col, coef_col, intercept_val = 0, needs_anti_trafo = FALSE) {
    shared <- intersect(coefs[[cpg_col]], rownames(beta_matrix))
    coefs_sub <- coefs[coefs[[cpg_col]] %in% shared, , drop = FALSE]
    beta_sub <- beta_matrix[coefs_sub[[cpg_col]], , drop = FALSE]
    
    pred_t <- as.vector(t(coefs_sub[[coef_col]]) %*% as.matrix(beta_sub)) + intercept_val
    if (needs_anti_trafo) return(anti_transform_age(pred_t)) else return(pred_t)
}

# ==============================================================================
# 1. LOAD TEST DATA (MAGENTA)
# ==============================================================================
aim1_dir <- file.path(PROJECT_ROOT, "Aim_1")

beta_MG <- readRDS(file.path(aim1_dir, "betaMatrices/normalizedBetas/beta_QGCDPB_combined.rds"))
meta_MG <- read_xlsx(file.path(aim1_dir, "ADmethy_pheno.xlsx"))

# Filter to valid samples
meta_MG <- meta_MG %>% filter(Beta_ID %in% colnames(beta_MG), !is.na(AGE_OF_EXAM))

# Format rownames for beta
rownames(beta_MG) <- gsub("_.*", "", rownames(beta_MG))
beta_MG <- beta_MG[, meta_MG$Beta_ID]

cohort_labels <- c("CuADI" = "Cuban", "NHW" = "Non-Hisp. White", "PERUVIAN" = "Peruvian", "PRADI" = "Puerto Rican", "REAAADI" = "African American")
meta_MG$Cohort_Label <- cohort_labels[meta_MG$COHORT]

cat(sprintf("  MAGENTA (All): N=%d\n", ncol(beta_MG)))

datasets <- list(
    "Whole MAGENTA" = list(
        beta = beta_MG,
        age = meta_MG$AGE_OF_EXAM,
        meta = meta_MG
    ),
    "Controls Only" = list(
        beta = beta_MG[, meta_MG$STATUS == "CONTROL"],
        age = meta_MG$AGE_OF_EXAM[meta_MG$STATUS == "CONTROL"],
        meta = meta_MG[meta_MG$STATUS == "CONTROL", ]
    )
)

# Individual Cohorts (All & Controls)
for (cohort in unique(meta_MG$Cohort_Label[!is.na(meta_MG$Cohort_Label)])) {
    mask_all <- meta_MG$Cohort_Label == cohort
    mask_ctrl <- meta_MG$STATUS == "CONTROL" & meta_MG$Cohort_Label == cohort
    
    if(sum(mask_all) >= 3) {
        datasets[[paste0("All - ", cohort)]] <- list(
            beta = beta_MG[, mask_all],
            age = meta_MG$AGE_OF_EXAM[mask_all],
            meta = meta_MG[mask_all, ]
        )
    }
    if(sum(mask_ctrl) >= 3) {
        datasets[[paste0("Control - ", cohort)]] <- list(
            beta = beta_MG[, mask_ctrl],
            age = meta_MG$AGE_OF_EXAM[mask_ctrl],
            meta = meta_MG[mask_ctrl, ]
        )
    }
}

rm(beta_MG); gc(verbose=FALSE)

# ==============================================================================
# 2. LOAD CLOCKS
# ==============================================================================
cat("\nExtracting external clocks...\n")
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
    "Horvath" = format_external(coefHorvath, TRUE),
    "Hannum"  = format_external(coefHannum, FALSE),
    "Zhang EN"= format_external(coefEN, FALSE)
)

cat("Loading Local Full Combined Clock...\n")
local_coef_file <- file.path(MODEL_DIR, "Combined_Full_coef.csv")
if(!file.exists(local_coef_file)) {
    stop("Local clock coefficients not found! Did train_full_clock.py finish?")
}
local_df <- read.csv(local_coef_file, stringsAsFactors = FALSE)
loc_int <- local_df$coefficient[local_df$cpg == "(Intercept)"]
loc_cpg <- local_df[local_df$cpg != "(Intercept)", ]
clocks[["Combined"]] <- list(cpgs = loc_cpg, intercept = loc_int, needs_anti_trafo = TRUE)

# ==============================================================================
# 3. EVALUATE ALL CLOCKS
# ==============================================================================
cat("\nEvaluating clocks on MAGENTA subsets...\n")
results_list <- list()
preds_list <- list()

for (clock_name in names(clocks)) {
    model <- clocks[[clock_name]]
    cat(sprintf("  Evaluating [%s]...\n", clock_name))
    
    for (ds_name in names(datasets)) {
        ds <- datasets[[ds_name]]
        
        preds <- predict_from_coefs(
            model$cpgs, ds$beta, "cpg", "coefficient", 
            model$intercept, model$needs_anti_trafo
        )
        
        r_val <- cor(preds, ds$age)
        mae_val <- mean(abs(preds - ds$age))
        medae_val <- median(abs(preds - ds$age))
        
        results_list[[length(results_list) + 1]] <- data.frame(
            Clock = clock_name,
            Dataset = ds_name,
            N = length(ds$age),
            Pearson_r = r_val,
            MAE = mae_val,
            MedAE = medae_val,
            stringsAsFactors = FALSE
        )
        
        if (ds_name %in% c("Whole MAGENTA", "Controls Only")) {
            preds_list[[length(preds_list) + 1]] <- data.frame(
                Clock = clock_name,
                Dataset = ds_name,
                Chronological_Age = ds$age,
                Predicted_Age = preds,
                Cohort = ds$meta$Cohort_Label,
                stringsAsFactors = FALSE
            )
        }
    }
}

res_df <- bind_rows(results_list)
write.csv(res_df, file.path(RESULTS_DIR, "magenta_evaluation_metrics.csv"), row.names=FALSE)
cat(sprintf("  Saved metrics to: %s/magenta_evaluation_metrics.csv\n", RESULTS_DIR))

# ==============================================================================
# 4. PLOTTING
# ==============================================================================
cat("\nGenerating comparative figures...\n")

res_df$Clock <- factor(res_df$Clock, levels = c("Horvath", "Hannum", "Zhang EN", "Combined"))
clock_colors <- c(
    "Horvath" = "#7570B3", "Hannum" = "#E7298A", 
    "Zhang EN" = "#66A61E", "Combined" = "#D95F02"
)

# Split the dataset into "Full" vs "Control"
res_all <- res_df %>% filter(grepl("^Whole MAGENTA|^All - ", Dataset))
res_ctrl <- res_df %>% filter(grepl("^Controls Only|^Control - ", Dataset))

# Reorder
ordered_all <- c("Whole MAGENTA", sort(grep("^All - ", unique(res_all$Dataset), value = TRUE)))
res_all$Dataset <- factor(res_all$Dataset, levels = ordered_all)

ordered_ctrl <- c("Controls Only", sort(grep("^Control - ", unique(res_ctrl$Dataset), value = TRUE)))
res_ctrl$Dataset <- factor(res_ctrl$Dataset, levels = ordered_ctrl)

lim_r <- max(res_df$Pearson_r, na.rm=TRUE) + 0.15
lim_mae <- max(res_df$MAE, na.rm=TRUE) + 2
lim_medae <- max(res_df$MedAE, na.rm=TRUE) + 2

plot_r <- function(df, suffix) {
    p <- ggplot(df, aes(x = Dataset, y = Pearson_r, fill = Clock)) +
        geom_bar(stat = "identity", position = position_dodge(width = 0.8), width = 0.7, color="black") +
        geom_text(aes(label = sprintf("%.2f", Pearson_r)), 
                  position = position_dodge(width = 0.8), vjust = -0.5, size = 3.5, fontface="bold") +
        scale_fill_manual(values = clock_colors) +
        scale_y_continuous(limits = c(0, lim_r)) +
        labs(x = NULL, y = "Pearson r", fill = "Clock Model") +
        theme_classic(base_size = 14) +
        theme(
            axis.text.x = element_text(angle = 45, hjust = 1, face = "bold"),
            legend.position = "top"
        )
    ggsave(file.path(FIG_DIR, paste0("full_combined_vs_external_pearson_r_", suffix, ".png")), p, width = 12, height = 6, dpi = 300)
    ggsave(file.path(FIG_DIR, paste0("full_combined_vs_external_pearson_r_", suffix, ".pdf")), p, width = 12, height = 6)
}

plot_mae <- function(df, suffix) {
    p <- ggplot(df, aes(x = Dataset, y = MAE, fill = Clock)) +
        geom_bar(stat = "identity", position = position_dodge(width = 0.8), width = 0.7, color="black") +
        geom_text(aes(label = sprintf("%.1f", MAE)), 
                  position = position_dodge(width = 0.8), vjust = -0.5, size = 3.5, fontface="bold") +
        scale_fill_manual(values = clock_colors) +
        scale_y_continuous(limits = c(0, lim_mae)) +
        labs(x = NULL, y = "Mean Absolute Error (Years)", fill = "Clock Model") +
        theme_classic(base_size = 14) +
        theme(
            axis.text.x = element_text(angle = 45, hjust = 1, face = "bold"),
            legend.position = "top"
        )
    ggsave(file.path(FIG_DIR, paste0("full_combined_vs_external_mae_", suffix, ".png")), p, width = 12, height = 6, dpi = 300)
    ggsave(file.path(FIG_DIR, paste0("full_combined_vs_external_mae_", suffix, ".pdf")), p, width = 12, height = 6)
}

plot_medae <- function(df, suffix) {
    p <- ggplot(df, aes(x = Dataset, y = MedAE, fill = Clock)) +
        geom_bar(stat = "identity", position = position_dodge(width = 0.8), width = 0.7, color="black") +
        geom_text(aes(label = sprintf("%.1f", MedAE)), 
                  position = position_dodge(width = 0.8), vjust = -0.5, size = 3.5, fontface="bold") +
        scale_fill_manual(values = clock_colors) +
        scale_y_continuous(limits = c(0, lim_medae)) +
        labs(x = NULL, y = "Median Absolute Error (Years)", fill = "Clock Model") +
        theme_classic(base_size = 14) +
        theme(
            axis.text.x = element_text(angle = 45, hjust = 1, face = "bold"),
            legend.position = "top"
        )
    ggsave(file.path(FIG_DIR, paste0("full_combined_vs_external_medae_", suffix, ".png")), p, width = 12, height = 6, dpi = 300)
    ggsave(file.path(FIG_DIR, paste0("full_combined_vs_external_medae_", suffix, ".pdf")), p, width = 12, height = 6)
}

plot_r(res_all, "all")
plot_r(res_ctrl, "controls")
plot_mae(res_all, "all")
plot_mae(res_ctrl, "controls")
plot_medae(res_all, "all")
plot_medae(res_ctrl, "controls")

cat("Generating scatterplots...\n")
preds_df <- bind_rows(preds_list)
preds_df$Clock <- factor(preds_df$Clock, levels = c("Horvath", "Hannum", "Zhang EN", "Combined"))

# Replace NA cohort labels for scatter plots with "Unknown" if any
preds_df$Cohort[is.na(preds_df$Cohort)] <- "Unknown"

# Compute global min and max for consistent square axes
min_val <- floor(min(c(preds_df$Chronological_Age, preds_df$Predicted_Age), na.rm=TRUE))
max_val <- ceiling(max(c(preds_df$Chronological_Age, preds_df$Predicted_Age), na.rm=TRUE))

plot_scatter <- function(df_preds, suffix) {
    if(nrow(df_preds) == 0) return()
    
    # Calculate Pearson r and MAE per clock panel
    stats_df <- df_preds %>%
        group_by(Clock) %>%
        summarise(
            r = cor(Chronological_Age, Predicted_Age),
            mae = mean(abs(Predicted_Age - Chronological_Age)),
            .groups = "drop"
        ) %>%
        mutate(
            label = sprintf("r = %.2f\nMAE = %.2f yrs", r, mae)
        )
    
    p <- ggplot(df_preds, aes(x = Chronological_Age, y = Predicted_Age)) +
        geom_point(alpha = 0.6, aes(color=Cohort), size = 1.5) +
        geom_abline(intercept = 0, slope = 1, linetype = "dashed", color = "red", linewidth=1) +
        geom_text(
            data = stats_df,
            aes(x = min_val + (max_val - min_val) * 0.05, y = max_val - (max_val - min_val) * 0.05, label = label),
            inherit.aes = FALSE,
            hjust = 0, vjust = 1, size = 4.0, fontface = "bold"
        ) +
        facet_wrap(~Clock) +
        scale_x_continuous(limits = c(min_val, max_val)) +
        scale_y_continuous(limits = c(min_val, max_val)) +
        coord_fixed() +
        labs(x = "Chronological Age", y = "Predicted DNAm Age") +
        theme_classic(base_size = 14) +
        theme(
            legend.position = "bottom"
        )
    ggsave(file.path(FIG_DIR, paste0("full_combined_vs_external_scatter_", suffix, ".png")), p, width = 10, height = 10, dpi = 300)
    ggsave(file.path(FIG_DIR, paste0("full_combined_vs_external_scatter_", suffix, ".pdf")), p, width = 10, height = 10)
}

plot_scatter(preds_df %>% filter(Dataset == "Whole MAGENTA"), "all")
plot_scatter(preds_df %>% filter(Dataset == "Controls Only"), "controls")

cat("\n===========================================================\n")
cat("  Evaluation Complete! Figures saved to: ", FIG_DIR, "\n")
cat("===========================================================\n")
