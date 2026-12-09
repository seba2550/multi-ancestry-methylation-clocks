PROJECT_ROOT <- Sys.getenv("PROJECT_ROOT", unset = ".")  # repo root; see README
eur_beta_path <- file.path(PROJECT_ROOT, "Aim_2_v2/two_clock_methylation/data/external/GSE55763/beta_matrix_formatted.rds")
out_dir <- file.path(PROJECT_ROOT, "data/processed/learning_curve_data")

cat("Loading EUR beta matrix (RDS)...\n")
eur_beta <- readRDS(eur_beta_path)
eur_cpgs <- colnames(eur_beta)
if(eur_cpgs[1] == "sample_id") eur_cpgs <- eur_cpgs[-1]
writeLines(eur_cpgs, file.path(out_dir, "eur_cpgs_full.txt"))
cat("Done.\n")
