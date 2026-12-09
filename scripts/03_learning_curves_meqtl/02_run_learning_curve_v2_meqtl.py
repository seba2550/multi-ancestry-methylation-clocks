import os
PROJECT_ROOT = os.environ.get("PROJECT_ROOT", ".")  # repo root; see README
"""
02_run_learning_curve_v2_meqtl.py
Trains EUR and AFR-Am ElasticNet clocks under 5 filter conditions
at the maximum sample size (N=1650) only.
"""
import time
import sys
import gc
import numpy as np
import pandas as pd
from glmnet import ElasticNet
from pathlib import Path

# ---- Configuration ----
PROJECT_ROOT = Path(PROJECT_ROOT)
DATA_DIR = PROJECT_ROOT / "data/processed/learning_curve_data"
RESULTS_DIR = PROJECT_ROOT / "results"
RESULTS_DIR.mkdir(parents=True, exist_ok=True)

N_VAL = 1650
EUR_ITERATIONS = 50
AFR_ITERATIONS = 1

def transform_age(ages, adult_age=20):
    return np.array([
        np.log((a + 1) / (adult_age + 1)) if a < adult_age
        else (a - adult_age) / (1 + adult_age)
        for a in ages
    ])

def load_training_data(prefix):
    """Load binary matrix data. Handles both orientations."""
    print(f"Loading {prefix}...")
    with open(f"{prefix}_X_dims.txt") as f:
        lines = f.read().strip().split("\n")
        dim1, dim2 = int(lines[0]), int(lines[1])
        orientation = lines[2] if len(lines) > 2 else "samples_cpgs"
        
    X = np.fromfile(f"{prefix}_X.bin", dtype=np.float64)
    if orientation == "cpgs_samples":
        X = X.reshape(dim1, dim2).T  # Now samples x cpgs
        n_samples, n_cpgs = dim2, dim1
    else:
        X = X.reshape(dim1, dim2)
        n_samples, n_cpgs = dim1, dim2
    
    print(f"  Matrix: {n_samples} samples x {n_cpgs} CpGs (orientation: {orientation})")
    
    with open(f"{prefix}_cpg_names.txt") as f:
        cpg_names = [line.strip() for line in f if line.strip()]
        
    y_df = pd.read_csv(f"{prefix}_y.csv")
    return X, y_df["age_raw"].values, cpg_names, y_df["sample_id"].values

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

def extract_coefficients(coefs, intercept, cpg_names, clock_type, n_val, k, filter_name):
    mask = coefs != 0
    df = pd.DataFrame({
        "Clock_Type": [clock_type] * (mask.sum() + 1),
        "N": [n_val] * (mask.sum() + 1),
        "Iteration": [k] * (mask.sum() + 1),
        "Filter": [filter_name] * (mask.sum() + 1),
        "cpg": ["(Intercept)"] + [cpg_names[i] for i in range(len(cpg_names)) if mask[i]],
        "coefficient": [intercept] + coefs[mask].tolist()
    })
    return df

def main():
    print("=" * 60)
    print("  meQTL-Filtered Clocks at N=1650: Sequential Execution")
    print("=" * 60)
    
    # ---- Load split indices ----
    print("\nLoading train/test split indices...")
    eur_train_idx = load_split_indices(DATA_DIR / "split_eur_train_indices.txt")
    afr_train_idx = load_split_indices(DATA_DIR / "split_afr_train_indices.txt")
    
    print(f"  EUR train pool: {len(eur_train_idx)} samples")
    print(f"  AFR train pool: {len(afr_train_idx)} samples")
    
    filters = ["baseline", "uk", "genoa", "cosmo", "union_any"]
    all_coefs = []
    total_start = time.time()
    
    for flt in filters:
        print(f"\n" + "#" * 60)
        print(f"  FILTER CONDITION: {flt}")
        print("#" * 60)
        
        # Load keep indices for this filter
        keep_indices_file = DATA_DIR / f"meqtl_keep_indices_{flt}.txt"
        with open(keep_indices_file) as f:
            keep_indices = [int(line.strip()) for line in f if line.strip()]
        keep_indices = np.array(keep_indices, dtype=int)
        print(f"  Keeping {len(keep_indices)} CpG features (removed {410919 - len(keep_indices)} meQTLs)")
        
        datasets = [
            ("AFR-Am", DATA_DIR / "clock_combined_full_afr", afr_train_idx, AFR_ITERATIONS),
            ("EUR",    DATA_DIR / "clock_combined_full_eur", eur_train_idx, EUR_ITERATIONS),
        ]
        
        for clock_type, prefix, train_indices, n_iters in datasets:
            print(f"\nLoading {clock_type} matrix for filter {flt}...")
            X_full, y_full, cpgs, ids = load_training_data(prefix)
            
            # Subset rows to training pool AND subset columns to kept CpGs
            X_pool = X_full[train_indices][:, keep_indices]
            y_pool = y_full[train_indices]
            pool_size = len(y_pool)
            
            # Filter CpG names list to matching columns
            kept_cpg_names = [cpgs[idx] for idx in keep_indices]
            
            # Free full loaded matrix immediately
            del X_full, y_full, cpgs
            gc.collect()
            
            print(f"  Training pool shape: {X_pool.shape} (samples x CpGs)")
            
            fixed_lambda = None
            
            for k in range(n_iters):
                seed = 42 + N_VAL + k + (1000 if clock_type == "EUR" else 0)
                rng = np.random.RandomState(seed)
                
                # Sample from training pool
                if N_VAL == pool_size:
                    # AFR-Am case: N_VAL=1650, pool_size=1650. Just use full pool.
                    boot_idx = np.arange(pool_size)
                else:
                    # EUR case: N_VAL=1650, pool_size=2170. Subsample.
                    boot_idx = rng.choice(pool_size, size=N_VAL, replace=False)
                    
                X_boot = np.asfortranarray(X_pool[boot_idx])
                y_boot = y_pool[boot_idx]
                
                s_t = time.time()
                coefs, intercept, lam = train_model(X_boot, y_boot, current_lambda=fixed_lambda)
                elapsed = time.time() - s_t
                
                if fixed_lambda is None:
                    fixed_lambda = lam  # Save CV lambda for subsequent iterations
                    
                nz = np.sum(coefs != 0)
                if (k + 1) % 10 == 0 or k == 0 or n_iters == 1:
                    print(f"    [{clock_type}] Iter {k+1}/{n_iters} | CpGs={nz} | Lambda={fixed_lambda:.6f} | Time={elapsed:.1f}s")
                    
                coef_df = extract_coefficients(coefs, intercept, kept_cpg_names, clock_type, N_VAL, k + 1, flt)
                all_coefs.append(coef_df)
                
                # Free iteration memory
                del X_boot, y_boot, coefs
                gc.collect()
                
            # Free pool memory
            del X_pool, y_pool, kept_cpg_names, ids
            gc.collect()
            
    total_elapsed = time.time() - total_start
    print(f"\n" + "=" * 60)
    print(f"  Training Complete ({total_elapsed:.1f}s = {total_elapsed/60:.1f}m)")
    print("=" * 60)
    
    # ---- Save all coefficients ----
    master_df = pd.concat(all_coefs, ignore_index=True)
    out_file = RESULTS_DIR / "learning_curve_v2_meqtl_coefs.csv"
    master_df.to_csv(out_file, index=False)
    print(f"Exported coefficients to: {out_file}")
    print(f"Total models trained: {master_df.groupby(['Clock_Type', 'Filter', 'Iteration']).ngroups}")

if __name__ == "__main__":
    main()
