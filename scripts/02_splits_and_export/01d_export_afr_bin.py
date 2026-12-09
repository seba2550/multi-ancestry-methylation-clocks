import os
PROJECT_ROOT = os.environ.get("PROJECT_ROOT", ".")  # repo root; see README
import gzip
import numpy as np
import pandas as pd
from pathlib import Path

print("Exporting AFR binary...")
out_dir = Path(os.path.join(PROJECT_ROOT, "data/processed/learning_curve_data"))
afr_beta_path = os.path.join(PROJECT_ROOT, "data/processed/combined_AA_GENOA/combined_beta_AA_GENOA.csv.gz")
afr_meta_path = os.path.join(PROJECT_ROOT, "data/processed/combined_AA_GENOA/combined_metadata_AA_GENOA.csv")

# Load common CpGs
common_cpgs = set()
with open(out_dir / "common_cpgs.txt") as f:
    for line in f:
        common_cpgs.add(line.strip())

print(f"Target common CpGs: {len(common_cpgs)}")

# Process Metadata
afr_meta = pd.read_csv(afr_meta_path)
afr_meta["age_raw"] = pd.to_numeric(afr_meta["age"], errors="coerce")
afr_meta = afr_meta.dropna(subset=["age_raw"])

# Stream GZIP
written_cpgs = []
out_bin_path = out_dir / "clock_combined_full_afr_X.bin"

with gzip.open(afr_beta_path, 'rt') as f_in, open(out_bin_path, 'wb') as f_out:
    header = f_in.readline().strip().split(',')
    all_samples = [x.strip('"') for x in header[1:]]
    
    valid_samples = set(afr_meta["sample_id"].tolist())
    sample_indices = [i for i, s in enumerate(all_samples) if s in valid_samples]
    selected_samples = [all_samples[i] for i in sample_indices]
    
    afr_meta.set_index("sample_id", inplace=True)
    afr_meta = afr_meta.loc[selected_samples].reset_index()
    
    print(f"Subsetting to {len(selected_samples)} samples...")
    
    for i, line in enumerate(f_in):
        parts = line.strip().split(',')
        cpg = parts[0].strip('"')
        if cpg in common_cpgs:
            try:
                vals = []
                for idx in sample_indices:
                    val = parts[idx + 1]
                    if val == "NA":
                        vals.append(np.nan)
                    else:
                        vals.append(float(val))
                
                arr = np.array(vals, dtype=np.float64)
                if np.isnan(arr).any():
                    mean_val = np.nanmean(arr)
                    if np.isnan(mean_val):
                        mean_val = 0.0
                    arr = np.nan_to_num(arr, nan=mean_val)
                    
                f_out.write(arr.tobytes())
                written_cpgs.append(cpg)
            except Exception as e:
                print(f"Error parsing row for {cpg}: {e}")
        
        if i > 0 and i % 50000 == 0:
            print(f"  Scanned {i} rows, extracted {len(written_cpgs)} common CpGs...")

# Write dims
with open(out_dir / "clock_combined_full_afr_X_dims.txt", "w") as f:
    f.write(f"{len(written_cpgs)}\n{len(selected_samples)}\ncpgs_samples\n")

with open(out_dir / "clock_combined_full_afr_cpg_names.txt", "w") as f:
    for cpg in written_cpgs:
        f.write(f"{cpg}\n")

afr_meta[["sample_id", "age_raw"]].to_csv(out_dir / "clock_combined_full_afr_y.csv", index=False)
print("Done exporting AFR.")
