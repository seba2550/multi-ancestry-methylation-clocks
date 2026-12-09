#!/usr/bin/env python3
"""
##############################################################################
# WORKFLOW 5: MERGE + SAVE COMBINED DATASET (Python re-implementation)
# Target Studies: GSE132203 (GTP) + GSE210255 (GENOA EPIC)
# Log: logs/GSE132203_W5_merge.log
#
# Rationale: R runs out of memory merging two large EPIC beta matrices, and
# a naive pd.read_csv() of the 20 GB GENOA file also OOMs (~34 GB machine).
# Solution: keep GTP in memory (~5 GB) and STREAM the GENOA file line-by-
# line, writing each merged row directly to the output CSV.  Peak RAM is
# therefore bounded by the GTP matrix only.
#
# Output: CSV.gz (combined beta) + CSV (metadata) — both R-readable.
##############################################################################
"""

import os, sys, time, gc, gzip, csv, io, re
import numpy as np

# ── Paths (relative to project root) ────────────────────────────────────────
PROJECT_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
os.chdir(PROJECT_ROOT)

LOG_FILE = "logs/GSE132203_W5_merge.log"
os.makedirs("logs", exist_ok=True)

# Input files
GTP_BETA_CSV_GZ = "data/processed/GSE132203/beta_GSE132203_clean.csv.gz"
GTP_BETA_RDS    = "data/processed/GSE132203/beta_GSE132203_clean.rds"
GTP_META_CSV    = "data/processed/GSE132203/GSE132203_metadata_clean.csv"
GENOA_BETA_TXT  = "Aim_1/AA_GENOA_Methylation_Data/GSE210255_Beta_value_EPIC.txt"
GENOA_META_TXT  = "Aim_1/AA_GENOA_Methylation_Data/GSE210255_series_matrix.txt"

# Output directory
OUT_DIR = "data/processed/combined_AA_GENOA"
os.makedirs(OUT_DIR, exist_ok=True)


def log_msg(msg: str):
    """Print to console and append to log file."""
    ts = time.strftime("%Y-%m-%d %H:%M:%S")
    line = f"[{ts}] {msg}"
    print(line, flush=True)
    with open(LOG_FILE, "a") as f:
        f.write(line + "\n")


# Clear any old log
with open(LOG_FILE, "w") as f:
    f.write("")

log_msg("=== GSE132203 Workflow 5: Merge and Final QC (Python — streaming) ===")
log_msg(f"Python {sys.version}")
log_msg("")

##############################################################################
# STEP 1: Load GTP beta matrix into a probe→values dict
##############################################################################
log_msg("──────────────────────────────────────────────────────────")
log_msg("STEP 1: Load GTP beta matrix")
log_msg("──────────────────────────────────────────────────────────")

# If the gzipped CSV doesn't exist yet, export from RDS via R (one-time)
if not os.path.exists(GTP_BETA_CSV_GZ):
    log_msg("Converting RDS → gzipped CSV via R (one-time step)...")
    r_cmd = f'''
/usr/local/bin/Rscript -e "
x <- readRDS('{GTP_BETA_RDS}')
cat('Writing CSV for', nrow(x), 'probes x', ncol(x), 'samples...\\n')
con <- gzfile('{GTP_BETA_CSV_GZ}', 'w')
write.csv(x, con)
close(con)
cat('Done.\\n')
"
'''
    log_msg("  Running R export...")
    ret = os.system(r_cmd)
    if ret != 0:
        log_msg("ERROR: R export failed!")
        sys.exit(1)
    log_msg(f"  Exported: {GTP_BETA_CSV_GZ} ({os.path.getsize(GTP_BETA_CSV_GZ)/1e9:.2f} GB)")
else:
    log_msg(f"  Using cached CSV: {GTP_BETA_CSV_GZ}")

# Read the GTP CSV into a dict: probe_id → list of value strings.
# Also capture the sample-ID header.
log_msg("Reading GTP beta CSV into memory (dict-of-rows)...")
t0 = time.time()

gtp_samples = None          # list[str] — sample IDs (column names)
gtp_rows = {}               # dict[str, str] — probe_id → comma-separated values string
gtp_probe_count = 0

with gzip.open(GTP_BETA_CSV_GZ, "rt") as f:
    reader = csv.reader(f)
    # First row is the header: ["", "GSM...", "GSM...", ...]
    header = next(reader)
    gtp_samples = header[1:]          # drop the empty first-column label
    for row in reader:
        probe_id = row[0].strip('"')
        # Store the values portion as a pre-joined CSV string for fast writes
        gtp_rows[probe_id] = ",".join(row[1:])
        gtp_probe_count += 1
        if gtp_probe_count % 200_000 == 0:
            log_msg(f"    … loaded {gtp_probe_count:,} GTP probes")

elapsed = time.time() - t0
log_msg(f"  GTP loaded: {gtp_probe_count:,} probes × {len(gtp_samples)} samples  "
        f"({elapsed:.1f}s)")
log_msg("")

##############################################################################
# STEP 2: Load GTP metadata
##############################################################################
log_msg("──────────────────────────────────────────────────────────")
log_msg("STEP 2: Load GTP metadata")
log_msg("──────────────────────────────────────────────────────────")

# Lightweight — small file
import pandas as pd

meta_GTP = pd.read_csv(GTP_META_CSV, index_col=0)
log_msg(f"  GTP metadata: {meta_GTP.shape[0]} samples × {meta_GTP.shape[1]} columns")
log_msg(f"  Columns: {list(meta_GTP.columns[:10])}...")
log_msg("")

##############################################################################
# STEP 3: Parse GENOA header + metadata (NO full data load)
##############################################################################
log_msg("──────────────────────────────────────────────────────────")
log_msg("STEP 3: Parse GENOA header & metadata (streaming — no full load)")
log_msg("──────────────────────────────────────────────────────────")

# ---- 3a: Read ONLY the header line of the GENOA beta file ----
with open(GENOA_BETA_TXT, "r") as f:
    genoa_header_line = f.readline()

genoa_raw_cols = genoa_header_line.strip().split()
# First field is '"CpGnames"'; rest are sample columns like '"Methylation_EPIC_1"'
genoa_raw_cols = [c.strip('"') for c in genoa_raw_cols]
genoa_col_label = genoa_raw_cols[0]   # "CpGnames"
genoa_sample_labels = genoa_raw_cols[1:]  # generic column names
log_msg(f"  GENOA header: {len(genoa_sample_labels)} sample columns "
        f"(e.g. {genoa_sample_labels[:3]})")

# ---- 3b: Parse GENOA metadata from the series-matrix file ----
sample_ids_GENOA = None
char_data = {}

with open(GENOA_META_TXT, "r") as f:
    for line in f:
        if line.startswith("!Sample_geo_accession"):
            parts = line.strip().split("\t")
            sample_ids_GENOA = [p.strip('"') for p in parts[1:]]
        elif line.startswith("!Sample_characteristics_ch1"):
            parts = line.strip().split("\t")
            first_val = parts[1].strip('"')
            key = first_val.split(":")[0].strip()
            values = []
            for p in parts[1:]:
                val = p.strip('"')
                if ": " in val:
                    values.append(val.split(": ", 1)[1].strip())
                else:
                    values.append(val)
            if key not in char_data:
                char_data[key] = values

log_msg(f"  GENOA sample IDs: {len(sample_ids_GENOA)}")
log_msg(f"  Parsed characteristics keys: {list(char_data.keys())}")

# Map generic column names → GSM IDs (assumes same order)
if len(genoa_sample_labels) == len(sample_ids_GENOA):
    genoa_col_to_gsm = dict(zip(genoa_sample_labels, sample_ids_GENOA))
    genoa_samples = sample_ids_GENOA
    log_msg(f"  ✓ Mapped {len(genoa_col_to_gsm)} generic cols → GSM IDs")
else:
    log_msg(f"  ERROR: Column count mismatch! "
            f"Beta={len(genoa_sample_labels)}, Meta={len(sample_ids_GENOA)}")
    sys.exit(1)

log_msg("")

##############################################################################
# STEP 4: Build shared-probe set (quick scan of GENOA)
##############################################################################
log_msg("──────────────────────────────────────────────────────────")
log_msg("STEP 4: Build shared-probe set (scanning GENOA probes)")
log_msg("──────────────────────────────────────────────────────────")

t0 = time.time()
genoa_probes = set()
with open(GENOA_BETA_TXT, "r") as f:
    f.readline()  # skip header
    for line in f:
        # probe id is the first space-delimited token
        probe_id = line.split(" ", 1)[0].strip('"')
        genoa_probes.add(probe_id)

gtp_probes = set(gtp_rows.keys())
shared_probes = gtp_probes & genoa_probes
elapsed = time.time() - t0

log_msg(f"  GTP probes:    {len(gtp_probes):,}")
log_msg(f"  GENOA probes:  {len(genoa_probes):,}")
log_msg(f"  Shared probes: {len(shared_probes):,}")
log_msg(f"  GTP-only:      {len(gtp_probes - genoa_probes):,}")
log_msg(f"  GENOA-only:    {len(genoa_probes - gtp_probes):,}")
log_msg(f"  Probe scan took {elapsed:.1f}s")
del genoa_probes   # free the set
gc.collect()
log_msg("")

##############################################################################
# STEP 5: Harmonize metadata
##############################################################################
log_msg("──────────────────────────────────────────────────────────")
log_msg("STEP 5: Harmonize metadata to common schema")
log_msg("──────────────────────────────────────────────────────────")

meta_GENOA = pd.DataFrame({"sample_id": sample_ids_GENOA})
for key, vals in char_data.items():
    meta_GENOA[key] = vals

# -- GTP harmonized --
def sex_code(x):
    s = str(x).upper()
    if s.startswith("F"):
        return "F"
    elif s.startswith("M"):
        return "M"
    return np.nan

meta_GTP_h = pd.DataFrame({
    "sample_id": meta_GTP.index.astype(str),
    "study_id": "GTP_GSE132203",
    "age": pd.to_numeric(meta_GTP["age.ch1"], errors="coerce"),
    "sex": meta_GTP["gender.ch1"].apply(sex_code),
    "ancestry_label": meta_GTP["race.ch1"].fillna("African_American_by_design").replace("", "African_American_by_design"),
    "ancestry_group": "African_American",
    "platform": "EPIC",
})

# -- GENOA harmonized --
meta_GENOA_h = pd.DataFrame({
    "sample_id": meta_GENOA["sample_id"],
    "study_id": "GENOA_GSE210255",
    "age": pd.to_numeric(meta_GENOA["age(yrs)"], errors="coerce"),
    "sex": meta_GENOA["gender"].apply(sex_code),
    "ancestry_label": meta_GENOA.get("race", pd.Series(["African_American"] * len(meta_GENOA))).fillna("African_American").replace("", "African_American"),
    "ancestry_group": "African_American",
    "platform": "EPIC",
})

combined_meta = pd.concat([meta_GTP_h, meta_GENOA_h], ignore_index=True)
del meta_GTP_h, meta_GENOA_h
gc.collect()

log_msg(f"  Combined metadata: {combined_meta.shape[0]} samples × {combined_meta.shape[1]} columns")
log_msg("")

##############################################################################
# STEP 6: STREAMING MERGE — write combined beta row-by-row
##############################################################################
log_msg("──────────────────────────────────────────────────────────")
log_msg("STEP 6: Streaming merge (line-by-line)")
log_msg("──────────────────────────────────────────────────────────")

beta_csv_out = os.path.join(OUT_DIR, "combined_beta_AA_GENOA.csv.gz")
all_sample_ids = gtp_samples + genoa_samples   # combined column order

log_msg(f"  Output: {beta_csv_out}")
log_msg(f"  Total samples: {len(all_sample_ids)} "
        f"(GTP {len(gtp_samples)} + GENOA {len(genoa_samples)})")

t0 = time.time()
rows_written = 0
rows_skipped = 0
na_cells_gtp = 0
na_cells_genoa = 0

with gzip.open(beta_csv_out, "wt", compresslevel=4) as out_f:
    # ---- write header ----
    out_f.write("CpG," + ",".join(all_sample_ids) + "\n")

    # ---- stream through GENOA file ----
    with open(GENOA_BETA_TXT, "r") as genoa_f:
        genoa_f.readline()  # skip GENOA header

        for line_num, line in enumerate(genoa_f, start=1):
            # Parse probe ID (first token) + raw value string
            idx = line.index(" ")              # first space
            probe_id = line[:idx].strip('"')

            if probe_id not in shared_probes:
                rows_skipped += 1
                continue

            # ---- GTP values for this probe (pre-joined CSV string) ----
            gtp_vals_str = gtp_rows.get(probe_id)
            if gtp_vals_str is None:
                # Should not happen since probe is in shared_probes
                rows_skipped += 1
                continue

            # ---- GENOA values: rest of line, space-separated, may be quoted ----
            genoa_vals_raw = line[idx + 1:].rstrip("\n\r")
            # Replace spaces with commas (values are bare floats)
            genoa_vals_str = genoa_vals_raw.replace('"', '').replace(" ", ",")

            # ---- write merged row ----
            out_f.write(probe_id + "," + gtp_vals_str + "," + genoa_vals_str + "\n")
            rows_written += 1

            if rows_written % 100_000 == 0:
                log_msg(f"    … {rows_written:,} probes merged")

    # ---- probes that are in GTP but NOT in GENOA (should be 0 for shared set) ----
    # (all shared probes were already written during the GENOA pass)

elapsed = time.time() - t0
log_msg(f"  ✓ Streaming merge complete: {rows_written:,} probes in {elapsed:.1f}s")
log_msg(f"    Skipped (non-shared): {rows_skipped:,}")
log_msg(f"  Output size: {os.path.getsize(beta_csv_out)/1e9:.2f} GB")

# Free the GTP dict — no longer needed
del gtp_rows
gc.collect()
log_msg("")

##############################################################################
# STEP 7: Final QC
##############################################################################
log_msg("──────────────────────────────────────────────────────────")
log_msg("STEP 7: Final QC")
log_msg("──────────────────────────────────────────────────────────")

qc_pass = True

# (a) Rows written == expected shared-probe count
pass_a = rows_written == len(shared_probes)
log_msg(f"  (a) Rows written == shared probes: {pass_a}  "
        f"({rows_written:,} vs {len(shared_probes):,})")
if not pass_a:
    qc_pass = False

# (b) Total samples in header == len(combined_meta)
pass_b = len(all_sample_ids) == len(combined_meta)
log_msg(f"  (b) Total sample columns == metadata rows: {pass_b}  "
        f"({len(all_sample_ids)} vs {len(combined_meta)})")
if not pass_b:
    qc_pass = False

# (c) No duplicate sample IDs
pass_c = combined_meta["sample_id"].nunique() == len(combined_meta)
log_msg(f"  (c) No duplicate sample IDs: {pass_c}")
if not pass_c:
    qc_pass = False

# (d) Total N and per-study
log_msg(f"  (d) Total N: {len(combined_meta)}")
for study, grp in combined_meta.groupby("study_id"):
    log_msg(f"      - {study}: {len(grp)}")

# (e) Age breakdown
log_msg("  (e) Age breakdown:")
for study, grp in combined_meta.groupby("study_id"):
    ages = grp["age"].dropna()
    if len(ages) > 0:
        log_msg(f"      - {study}: mean {ages.mean():.2f} ± {ages.std():.2f} "
                f"(range: {ages.min():.1f} - {ages.max():.1f}, NAs: {grp['age'].isna().sum()})")
    else:
        log_msg(f"      - {study}: all NAs")

# (f) Sex breakdown
log_msg("  (f) Sex breakdown:")
for study, grp in combined_meta.groupby("study_id"):
    n_f = (grp["sex"] == "F").sum()
    n_m = (grp["sex"] == "M").sum()
    n_na = grp["sex"].isna().sum()
    log_msg(f"      - {study}: {n_f} F, {n_m} M, {n_na} NA")

# (g) Spot-check: read a few lines from the output to verify column count
log_msg("  (g) Spot-checking output file column counts...")
with gzip.open(beta_csv_out, "rt") as f:
    header_check = f.readline().rstrip("\n").split(",")
    expected_cols = 1 + len(all_sample_ids)   # CpG + samples
    pass_g = len(header_check) == expected_cols
    log_msg(f"      Header columns: {len(header_check)} (expected {expected_cols}): {pass_g}")
    # Check first data row
    data_row = f.readline().rstrip("\n").split(",")
    pass_g2 = len(data_row) == expected_cols
    log_msg(f"      Row 1 columns:  {len(data_row)} (expected {expected_cols}): {pass_g2}")
    if not (pass_g and pass_g2):
        qc_pass = False

log_msg("")
if not qc_pass:
    log_msg("ERROR: One or more QC checks failed!")
    sys.exit(1)
log_msg("  ✓ All QC checks passed")
log_msg("")

##############################################################################
# STEP 8: Save metadata
##############################################################################
log_msg("──────────────────────────────────────────────────────────")
log_msg("STEP 8: Save metadata")
log_msg("──────────────────────────────────────────────────────────")

meta_out = os.path.join(OUT_DIR, "combined_metadata_AA_GENOA.csv")
combined_meta.to_csv(meta_out, index=False)
log_msg(f"  Metadata CSV: {meta_out} ({os.path.getsize(meta_out)/1e3:.1f} KB)")
log_msg("")

##############################################################################
# STEP 9: Write provenance record
##############################################################################
log_msg("──────────────────────────────────────────────────────────")
log_msg("STEP 9: Provenance record")
log_msg("──────────────────────────────────────────────────────────")

prov_file = os.path.join(OUT_DIR, "dataset_provenance.txt")
with open(prov_file, "w") as f:
    f.write("=== Combined African American / GENOA Methylation Dataset ===\n")
    f.write(f"Date Generated: {time.strftime('%Y-%m-%d %H:%M:%S')}\n")
    f.write(f"Generated By: Python {sys.version.split()[0]} (streaming merge)\n\n")

    f.write("SOURCE DATASETS:\n")
    f.write("1. GTP: GSE132203 (EPIC array)\n")
    f.write("   - All samples designated African American by study design\n\n")
    f.write("2. GENOA: GSE210255 (EPIC array)\n")
    f.write("   - African American cohort\n\n")

    f.write("COMBINED DATASET:\n")
    f.write(f"   - Intersection Probes: {rows_written:,} probes\n")
    f.write(f"   - Total Samples:       {len(all_sample_ids)} samples\n")
    f.write(f"   - GTP samples:         {len(gtp_samples)}\n")
    f.write(f"   - GENOA samples:       {len(genoa_samples)}\n\n")

    f.write("OUTPUT FILES:\n")
    f.write(f"   - Beta (CSV.gz):   {beta_csv_out}\n")
    f.write(f"   - Metadata (CSV):  {meta_out}\n\n")

    f.write("R LOADING INSTRUCTIONS:\n")
    f.write("   # Gzipped CSV — universally compatible\n")
    f.write("   beta <- data.table::fread(\n")
    f.write("       cmd = paste('gzcat', 'combined_beta_AA_GENOA.csv.gz'),\n")
    f.write("       header = TRUE\n")
    f.write("   )\n")
    f.write("   cpg <- beta$CpG\n")
    f.write("   beta[, CpG := NULL]\n")
    f.write("   beta <- as.matrix(beta)\n")
    f.write("   rownames(beta) <- cpg\n\n")
    f.write("   # Metadata\n")
    f.write("   meta <- read.csv('combined_metadata_AA_GENOA.csv')\n")

    f.write("\nPYTHON ENVIRONMENT:\n")
    f.write(f"   Python: {sys.version}\n")
    f.write(f"   NumPy:  {np.__version__}\n")
    f.write(f"   Pandas: {pd.__version__}\n")

log_msg(f"  Provenance: {prov_file}")
log_msg("")

##############################################################################
# FINAL SUMMARY
##############################################################################
log_msg("══════════════════════════════════════════════════════════")
log_msg("FINAL CHECKPOINT")
log_msg("══════════════════════════════════════════════════════════")
log_msg(f"  Total combined N:   {len(all_sample_ids)}")
log_msg(f"  Final probe count:  {rows_written:,}")
log_msg(f"  Output directory:   {OUT_DIR}")
log_msg(f"  Files:")
log_msg(f"    {beta_csv_out}")
log_msg(f"    {meta_out}")
log_msg(f"    {prov_file}")
log_msg("")
log_msg(f"Completed: {time.strftime('%Y-%m-%d %H:%M:%S')}")
log_msg("=== END OF WORKFLOW 5 (Python — streaming) ===")
