import os
PROJECT_ROOT = os.environ.get("PROJECT_ROOT", ".")  # repo root; see README
import pandas as pd
from pathlib import Path

out_dir = Path(os.path.join(PROJECT_ROOT, "data/processed/learning_curve_data"))

print("Loading EUR CpGs...")
with open(out_dir / "eur_cpgs_full.txt") as f:
    eur_cpgs = set(line.strip() for line in f if line.strip())

print("Loading AFR CpGs...")
# The AFR file has a header "CpG", we read it into a pandas series or just list
with open(out_dir / "afr_cpgs_full.txt") as f:
    # skip header
    next(f)
    afr_cpgs = set(line.strip().strip('"') for line in f if line.strip())

common = eur_cpgs.intersection(afr_cpgs)
print(f"Found {len(common)} common CpGs.")

with open(out_dir / "common_cpgs.txt", "w") as f:
    for cpg in sorted(list(common)):
        f.write(f"{cpg}\n")

print("Exported common_cpgs.txt")
