# R 4.4.0. Versions used for the manuscript are noted in comments.
cran <- c(
  "data.table",  # 1.18.2.1
  "dplyr",       # 1.2.0
  "tidyr",       # 1.3.2
  "stringr",     # 1.6.0
  "readxl",      # 1.4.5
  "ggplot2",     # 4.0.2
  "patchwork",   # 1.3.2
  "cowplot",     # 1.2.0
  "ggpubr",      # 0.6.3
  "ggforce",     # 0.5.0
  "ggvenn",      # 0.1.19
  "pheatmap",    # 1.0.13
  "RColorBrewer",
  "rstatix",     # 0.7.3
  "BiocManager"
)
bioc <- c(
  "GEOquery",    # 2.74.0
  "minfi",       # 1.52.1
  "limma",       # 3.62.2
  "missMethyl",  # 1.40.3
  "methylclock", # 1.12.0
  "methylclockData",
  "IlluminaHumanMethylation450kanno.ilmn12.hg19"  # 0.6.1
)
install.packages(setdiff(cran, rownames(installed.packages())))
BiocManager::install(setdiff(bioc, rownames(installed.packages())), update = FALSE)
