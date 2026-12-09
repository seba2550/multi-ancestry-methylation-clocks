import os
PROJECT_ROOT = os.environ.get("PROJECT_ROOT", ".")  # repo root; see README
"""
02_run_learning_curve_v2.py
Reworked Learning Curve: Trains EUR and AFR-Am ElasticNet clocks
on 80% training pools with K=50 bootstrap iterations, sequential execution.
Both clocks capped at the smaller training pool size.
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

ITERATIONS = 50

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
        # dim1 = n_cpgs, dim2 = n_samples -> reshape and transpose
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

def extract_coefficients(coefs, intercept, cpg_names, clock_type, n_val, k):
    mask = coefs != 0
    df = pd.DataFrame({
        "Clock_Type": [clock_type] * (mask.sum() + 1),
        "N": [n_val] * (mask.sum() + 1),
        "Iteration": [k] * (mask.sum() + 1),
        "cpg": ["(Intercept)"] + [cpg_names[i] for i in range(len(cpg_names)) if mask[i]],
        "coefficient": [intercept] + coefs[mask].tolist()
    })
    return df

def main():
    print("=" * 60)
    print("  Learning Curve v2: 80/20 Split, K=50, Sequential")
    print("=" * 60)
    
    # ---- Load split indices ----
    print("\nLoading train/test split indices...")
    eur_train_idx = load_split_indices(DATA_DIR / "split_eur_train_indices.txt")
    afr_train_idx = load_split_indices(DATA_DIR / "split_afr_train_indices.txt")
    
    print(f"  EUR train pool: {len(eur_train_idx)} samples")
    print(f"  AFR train pool: {len(afr_train_idx)} samples")
    
    # ---- Determine N increments (both capped at smaller pool) ----
    max_train = min(len(eur_train_idx), len(afr_train_idx))
    N_INCS = list(range(200, max_train, 200))
    if N_INCS[-1] != max_train:
        N_INCS.append(max_train)
    print(f"  Max training N (capped): {max_train}")
    print(f"  N increments: {N_INCS}")
    
    # ---- Process each clock sequentially ----
    datasets = [
        ("AFR-Am", DATA_DIR / "clock_combined_full_afr", afr_train_idx),
        ("EUR",    DATA_DIR / "clock_combined_full_eur", eur_train_idx),
    ]
    
    all_coefs = []
    total_start = time.time()
    
    for clock_type, prefix, train_indices in datasets:
        print(f"\n{'='*60}")
        print(f"  Loading {clock_type} data")
        print(f"{'='*60}")
        
        X_full, y_full, cpgs, ids = load_training_data(prefix)
        
        # Subset to training pool only
        X_pool = X_full[train_indices]
        y_pool = y_full[train_indices]
        pool_size = len(y_pool)
        
        # Free full matrix
        del X_full, y_full
        gc.collect()
        
        print(f"  Training pool: {pool_size} samples")
        print(f"  Age range: {y_pool.min():.1f} - {y_pool.max():.1f}")
        print(f"  Mean age: {y_pool.mean():.1f}")
        
        for n in N_INCS:
            if n > pool_size:
                print(f"  Skipping N={n} (exceeds pool size {pool_size})")
                continue
            
            # If n == pool_size, only 1 iteration (no resampling needed)
            n_iters = 1 if n == pool_size else ITERATIONS
            
            print(f"\n  --- {clock_type} | N={n} | Iterations={n_iters} ---")
            fixed_lambda = None
            
            for k in range(n_iters):
                seed = 42 + n + k + (1000 if clock_type == "EUR" else 0)
                rng = np.random.RandomState(seed)
                
                # Sample from the training pool (without replacement)
                boot_idx = rng.choice(pool_size, size=n, replace=False)
                X_boot = np.asfortranarray(X_pool[boot_idx])
                y_boot = y_pool[boot_idx]
                
                s_t = time.time()
                coefs, intercept, lam = train_model(X_boot, y_boot, current_lambda=fixed_lambda)
                elapsed = time.time() - s_t
                
                if fixed_lambda is None:
                    fixed_lambda = lam  # Reuse for subsequent iterations
                
                nz = np.sum(coefs != 0)
                if (k + 1) % 10 == 0 or k == 0 or n_iters == 1:
                    print(f"    [{k+1}/{n_iters}] CpGs={nz} | Lambda={fixed_lambda:.6f} | Time={elapsed:.1f}s")
                
                coef_df = extract_coefficients(coefs, intercept, cpgs, clock_type, n, k + 1)
                all_coefs.append(coef_df)
                
                # Cleanup
                del X_boot, y_boot, coefs
                gc.collect()
            
            gc.collect()
        
        # Free the training pool before loading next dataset
        del X_pool, y_pool, cpgs, ids
        gc.collect()
        print(f"\n  {clock_type} complete. Memory freed.")
    
    total_elapsed = time.time() - total_start
    print(f"\n{'='*60}")
    print(f"  Training Complete ({total_elapsed:.1f}s = {total_elapsed/3600:.1f}h)")
    print(f"{'='*60}")
    
    # ---- Save coefficients ----
    master_df = pd.concat(all_coefs, ignore_index=True)
    out_file = RESULTS_DIR / "learning_curve_v2_coefs.csv"
    master_df.to_csv(out_file, index=False)
    print(f"Exported coefficients to: {out_file}")
    print(f"Total models: {master_df.groupby(['Clock_Type', 'N', 'Iteration']).ngroups}")

if __name__ == "__main__":
    main()
