import os
PROJECT_ROOT = os.environ.get("PROJECT_ROOT", ".")  # repo root; see README
"""
02b_run_composition_v2.py
Train ElasticNet methylation clocks on varying ratios of EUR:AFR samples
drawn from v2 training pools at a fixed total sample size N = 1650.
Uses memmap to minimize memory footprint and prevent OOM killer.
"""

import time
import sys
import gc
import numpy as np
import pandas as pd
from glmnet import ElasticNet
from pathlib import Path

# Force unbuffered stdout printing
sys.stdout.reconfigure(line_buffering=True)

# ---- Configuration ----
PROJECT_ROOT = Path(PROJECT_ROOT)
DATA_DIR = PROJECT_ROOT / "data/processed/learning_curve_data"
RESULTS_DIR = PROJECT_ROOT / "results"
RESULTS_DIR.mkdir(parents=True, exist_ok=True)

ITERATIONS = 50
FIXED_N = 1650

RATIOS = {
    "100/0": (1650, 0),
    "75/25": (1238, 412),
    "50/50": (825, 825),
    "25/75": (412, 1238),
    "0/100": (0, 1650)
}

RATIO_PERCENTAGES = {
    "100/0": 100,
    "75/25": 75,
    "50/50": 50,
    "25/75": 25,
    "0/100": 0
}

def transform_age(ages, adult_age=20):
    return np.array([
        np.log((a + 1) / (adult_age + 1)) if a < adult_age
        else (a - adult_age) / (1 + adult_age)
        for a in ages
    ])

def load_split_indices(split_file):
    """Load 0-based indices from split index file."""
    with open(split_file) as f:
        indices = [int(line.strip()) for line in f if line.strip()]
    return np.array(indices, dtype=int)

def train_model(X, y_raw, current_lambda=None):
    """Train ElasticNet. If current_lambda is None, does 3-fold CV to find it."""
    y_t = transform_age(y_raw)
    
    if current_lambda is None:
        model = ElasticNet(
            alpha=0.5,
            n_splits=3,
            standardize=True,
            fit_intercept=True
        )
        model.fit(X, y_t)
        best_lambda = model.lambda_best_[0]
        coefs = model.coef_
        intercept = model.intercept_
    else:
        model = ElasticNet(
            alpha=0.5,
            lambda_path=np.array([current_lambda]),
            n_splits=0,
            standardize=True,
            fit_intercept=True,
            max_iter=100000,
            tol=1e-7
        )
        model.fit(X, y_t)
        best_lambda = current_lambda
        coefs = model.coef_path_[:, 0]
        intercept = float(model.intercept_path_[0])
        
    return coefs, intercept, best_lambda

def extract_coefficients(coefs, intercept, cpg_names, ratio_str, k):
    mask = coefs != 0
    df = pd.DataFrame({
        "Ratio": [ratio_str] * (mask.sum() + 1),
        "Iteration": [k] * (mask.sum() + 1),
        "cpg": ["(Intercept)"] + [cpg_names[i] for i in range(len(cpg_names)) if mask[i]],
        "coefficient": [intercept] + coefs[mask].tolist()
    })
    return df

def main():
    print("=" * 60)
    print("  Ancestry Composition Rework (V2 Splits): glmnet Training (memmap)")
    print("=" * 60)
    
    # ---- Load split indices ----
    print("\nLoading train/test split indices...")
    eur_train_idx = load_split_indices(DATA_DIR / "split_eur_train_indices.txt")
    afr_train_idx = load_split_indices(DATA_DIR / "split_afr_train_indices.txt")
    
    n_eur_pool = len(eur_train_idx)
    n_afr_pool = len(afr_train_idx)
    print(f"  EUR train pool: {n_eur_pool} samples")
    print(f"  AFR train pool: {n_afr_pool} samples")
    
    # ---- Setup EUR Training Pool via memory-mapped loading ----
    print("\nProcessing EUR training pool...")
    eur_prefix = DATA_DIR / "clock_combined_full_eur"
    with open(f"{eur_prefix}_X_dims.txt") as f:
        lines = f.read().strip().split("\n")
        dim1, dim2 = int(lines[0]), int(lines[1]) # n_cpgs, n_samples
    n_cpgs = dim1
    
    # Load CpG names and y metadata (these are small)
    with open(f"{eur_prefix}_cpg_names.txt") as f:
        cpgs = [line.strip() for line in f if line.strip()]
    y_eur_df = pd.read_csv(f"{eur_prefix}_y.csv")
    y_eur_pool = y_eur_df["age_raw"].values[eur_train_idx]
    
    print(f"  Memory mapping full EUR binary ({dim2} samples x {dim1} CpGs)...")
    X_eur_full = np.memmap(f"{eur_prefix}_X.bin", dtype=np.float64, mode="r", shape=(dim1, dim2)).T
    print(f"  Loading EUR train pool into RAM...")
    X_eur_pool = np.array(X_eur_full[eur_train_idx])
    del X_eur_full
    gc.collect()
        
    # ---- Setup AFR Training Pool via memory-mapped loading ----
    print("\nProcessing AFR training pool...")
    afr_prefix = DATA_DIR / "clock_combined_full_afr"
    with open(f"{afr_prefix}_X_dims.txt") as f:
        lines = f.read().strip().split("\n")
        dim1_afr, dim2_afr = int(lines[0]), int(lines[1])
        
    y_afr_df = pd.read_csv(f"{afr_prefix}_y.csv")
    y_afr_pool = y_afr_df["age_raw"].values[afr_train_idx]
    
    # Load AFR CpG names to align them with EUR
    with open(f"{afr_prefix}_cpg_names.txt") as f:
        afr_cpgs = [line.strip() for line in f if line.strip()]
    afr_cpg_to_idx = {cpg: idx for idx, cpg in enumerate(afr_cpgs)}
    afr_to_eur_indices = np.array([afr_cpg_to_idx[cpg] for cpg in cpgs])
    
    print(f"  Memory mapping full AFR binary ({dim2_afr} samples x {dim1_afr} CpGs)...")
    X_afr_full = np.memmap(f"{afr_prefix}_X.bin", dtype=np.float64, mode="r", shape=(dim1_afr, dim2_afr)).T
    print(f"  Loading AFR train pool into RAM...")
    X_afr_pool = np.array(X_afr_full[afr_train_idx])
    del X_afr_full
    gc.collect()

    print(f"  Aligning AFR CpGs to EUR CpG order...")
    X_afr_pool = X_afr_pool[:, afr_to_eur_indices]
    gc.collect()

    print(f"  EUR Pool in RAM: {X_eur_pool.shape}")
    print(f"  AFR Pool in RAM: {X_afr_pool.shape}")
    
    all_coefs = []
    total_start = time.time()
    
    # ---- Iterate over ratios ----
    for ratio_name, (n_eur, n_afr) in RATIOS.items():
        print(f"\n{'='*60}")
        print(f"  Training Ratio: {ratio_name} (EUR N={n_eur}, AFR N={n_afr})")
        print(f"{'='*60}")
        
        fixed_lambda = None
        ratio_percentage = RATIO_PERCENTAGES[ratio_name]
        
        for k in range(ITERATIONS):
            seed = 42 + ratio_percentage + k
            rng = np.random.RandomState(seed)
            
            # Slice EUR indices
            if n_eur > 0:
                eur_boot_idx = rng.choice(n_eur_pool, size=n_eur, replace=False)
                eur_boot_idx.sort()
                X_eur_boot = X_eur_pool[eur_boot_idx].copy()
                y_eur_boot = y_eur_pool[eur_boot_idx]
            else:
                X_eur_boot = None
                y_eur_boot = None
                
            # Slice AFR indices
            if n_afr > 0:
                afr_boot_idx = rng.choice(n_afr_pool, size=n_afr, replace=False)
                afr_boot_idx.sort()
                X_afr_boot = X_afr_pool[afr_boot_idx].copy()
                y_afr_boot = y_afr_pool[afr_boot_idx]
            else:
                X_afr_boot = None
                y_afr_boot = None
                
            # Combine
            if X_eur_boot is not None and X_afr_boot is not None:
                X_boot = np.concatenate([X_eur_boot, X_afr_boot], axis=0)
                y_boot = np.concatenate([y_eur_boot, y_afr_boot], axis=0)
            elif X_eur_boot is not None:
                X_boot = X_eur_boot.copy()
                y_boot = y_eur_boot.copy()
            else:
                X_boot = X_afr_boot.copy()
                y_boot = y_afr_boot.copy()
                
            # Convert to Fortran-contiguous array for glmnet
            X_boot = np.asfortranarray(X_boot)
            
            s_t = time.time()
            if k == 0:
                print(f"  [{k+1}/{ITERATIONS}] Seed={seed} | Running 3-fold CV...")
                coefs, intercept, lam = train_model(X_boot, y_boot, current_lambda=None)
                fixed_lambda = lam
                print(f"    CV Lambda Selected: {fixed_lambda:.6f}")
            else:
                coefs, intercept, lam = train_model(X_boot, y_boot, current_lambda=fixed_lambda)
                
            elapsed = time.time() - s_t
            nz = np.sum(coefs != 0)
            
            if (k + 1) % 10 == 0 or k == 0:
                print(f"    [{k+1}/{ITERATIONS}] Seed={seed} | Active CpGs={nz} | Fit Time={elapsed:.1f}s")
                
            coef_df = extract_coefficients(coefs, intercept, cpgs, ratio_name, k + 1)
            all_coefs.append(coef_df)
            
            # Cleanup iteration arrays
            del X_boot, y_boot, X_eur_boot, X_afr_boot
            gc.collect()
            
        print(f"  Ratio {ratio_name} complete.")
        gc.collect()
        
    total_elapsed = time.time() - total_start
    print(f"\n{'='*60}")
    print(f"  Training Phase Complete ({total_elapsed:.1f}s = {total_elapsed/60:.1f}m)")
    print(f"{'='*60}")
    
    # ---- Save all coefficients ----
    master_df = pd.concat(all_coefs, ignore_index=True)
    out_file = RESULTS_DIR / "composition_v2_coefs.csv"
    master_df.to_csv(out_file, index=False)
    print(f"\nSaved all coefficients ({len(master_df)} rows) to: {out_file}")
    
    # Close memory maps and clear
    del X_eur_pool, X_afr_pool
    gc.collect()
    print("\nTraining completed successfully.")

if __name__ == "__main__":
    main()
