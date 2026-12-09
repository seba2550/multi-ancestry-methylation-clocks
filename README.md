# Multi-ancestry DNA methylation clocks

Code for the manuscript:

> Cruz-González S, Capra JA. *Training DNA Methylation Clocks on Individuals from Multiple Ancestries Increases Generalizability.* (In preparation)

The scripts train elastic-net clocks to predict chronological age from whole-blood DNA methylation (Illumina 450K). They then evaluate the clocks within and across individuals of European and African ancestry and characterize the CpGs that the clocks select.

## Setup

```bash
conda env create -f environment.yml          # Python: clock training (python-glmnet)
conda activate multi-ancestry-methylation-clocks
Rscript install_R_packages.R                 # R 4.4: preprocessing, evaluation, figures
```

All scripts resolve paths relative to `PROJECT_ROOT`. It defaults to the current directory, so either run the scripts from the folder that holds the data (see [Data](#data)) or set the variable:

```bash
export PROJECT_ROOT=/path/to/project
```

## Data

The methylation data are public on GEO and are not included in this repository:

| Cohort | Ancestry | Accession | Use |
|---|---|---|---|
| GSE55763 (UK) | European | GSE55763 | Training and testing |
| GENOA | African American | GSE210255 | Training and testing |
| Grady Trauma Project | African American | GSE132203 | Training and testing |
| MAGENTA | Multi-ancestry, Americas | GSE338167 | External evaluation (controls) |

The scripts expect this layout under `PROJECT_ROOT`. Every folder is created by an earlier step, except where marked as an external download:

```
data/processed/combined_AA_GENOA/                         # GENOA + GTP merged (01_preprocessing/GSE132203_W*)
data/processed/learning_curve_data/                       # binary training matrices and splits (02_splits_and_export)
Aim_2_v2/two_clock_methylation/data/external/GSE55763/    # GSE55763 betas (01_preprocessing/download_*.sh, format_and_impute.R)
Aim_1/betaMatrices/normalizedBetas/                       # MAGENTA betas and phenotypes (external download)
results/                                                  # analysis outputs
Manuscript_Aims_2_3/                                      # figure outputs
```

## Workflow

Run each folder in order. Within a folder, run the numbered scripts in numeric order.

| Folder | Scripts | Manuscript |
|---|---|---|
| `01_preprocessing` | GTP/GENOA download, QC and merge (`GSE132203_W1`–`W5`); GSE55763 download and formatting; meQTL CpG lists (`00b_prepare_meqtl_filters.py`) | Methods: data sources, probe filtering, meQTL filters |
| `02_splits_and_export` | Age-matched, decile-stratified 80/20 train/test splits; CpG intersection; binary matrices for Python | Methods: age matching and splits |
| `03_learning_curves_meqtl` | Single-ancestry clocks at N = 200–1,650, with and without each meQTL filter; evaluation | Learning-curve and meQTL-filter results |
| `04_ancestry_composition` | Clocks at five EUR/AFR compositions (N = 1,650, 50 iterations); evaluation | Five-composition results |
| `05_titration_attribution` | AFR titration (0–1,650 AFR, nested training sets) (`02g`); prediction shift attribution and recruited-CpG effects (`08`, `15`); ancestry differentiation of CpG sets vs. matched null (`16`) | Titration and attribution results |
| `06_reference_clocks` | Horvath, Hannum and Zhang EN on the held-out test sets; selection of the representative iteration of each clock and pooled predictions (`03i`) | Reference-clock comparison |
| `07_cpg_characterization` | CpG counts, overlap, Δβ between ancestries, genomic and CpG-island annotation, gene overlap | CpG characterization; supplementary tables |
| `08_figures` | Main and supplementary figures | See below |

### Figures

| Figure | Script |
|---|---|
| Cross-population schematic | `08_figures/generate_cross_pop_clock_schematic.R` |
| Learning curves | `08_figures/03c_plot_learning_curve_v2.R` |
| meQTL filter heatmap | `08_figures/03c_plot_learning_curve_v2_meqtl.R` |
| Training composition (MAE); suppl. five-composition Pearson r; suppl. titration MAE and Pearson r | `08_figures/generate_fig_training_composition.R` |
| Titration shift attribution | `08_figures/generate_recruited_cpg_composite.R` |
| Reference-clock comparison | `08_figures/generate_fig4_BC_and_scatter.R` |
| Clock CpG characterization | `08_figures/generate_fig5_panels.R` |
| Suppl. predicted vs. chronological age | `08_figures/generate_suppl_scatterplots_all_clocks.R` |

### Clock training

The clocks are elastic net models (python-glmnet, α = 0.5). They use the Horvath transformation of age. For each training set size or composition, λ is selected via 3-fold cross-validation in the first iteration and reused in subsequent iterations. Each iteration samples randomly from the training pool.

## License

MIT. See `LICENSE`.
