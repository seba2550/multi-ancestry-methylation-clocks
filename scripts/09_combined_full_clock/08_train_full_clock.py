"""
==============================================================================
train_full_clock.py
Full Ancestry Combined Clock Training (No train/test split)
==============================================================================

Trains a single ElasticNet model using ALL available EUR and AFR samples.
Uses a fixed lambda from prior combined clock analysis for speed and memory efficiency.
==============================================================================
"""

import os
import time
import sys
import gc
import numpy as np
import pandas as pd
from glmnet import ElasticNet
from pathlib import Path

# ---- Configuration ----
PROJECT_ROOT = Path(os.environ.get("PROJECT_ROOT", ".")) / "Aim_2_v2" / "two_clock_methylation"  # see README
EXPORT_DIR = PROJECT_ROOT / "full_dataset_analysis" / "data"
MODEL_DIR = PROJECT_ROOT / "full_dataset_analysis" / "models"
MODEL_DIR.mkdir(parents=True, exist_ok=True)

def transform_age(ages, adult_age=20):
    return np.array([
        np.log((a + 1) / (adult_age + 1)) if a < adult_age
        else (a - adult_age) / (1 + adult_age)
        for a in ages
    ])

def anti_transform_age(exps, adult_age=20):
    return np.array([
        (1 + adult_age) * np.exp(e) - 1 if e < 0
        else (1 + adult_age) * e + adult_age
        for e in exps
    ])

def load_training_data(prefix_name):
    """Load training data from binary export."""
    prefix = EXPORT_DIR / prefix_name
    print(f"Loading {prefix_name}...")
    
    with open(f"{prefix}_X_dims.txt") as f:
        lines = f.read().strip().split("\n")
        n_samples, n_features = int(lines[0]), int(lines[1])
        
    print(f"Reading {n_samples} samples x {n_features} features...")
    # Read row-major matrix
    X = np.fromfile(f"{prefix}_X.bin", dtype=np.float64).reshape(n_samples, n_features)
    
    with open(f"{prefix}_cpg_names.txt") as f:
        cpg_names = [line.strip() for line in f if line.strip()]
        
    y_df = pd.read_csv(f"{prefix}_y.csv")
    
    return X, y_df["age_raw"].values, cpg_names, y_df["sample_id"].values

def main():
    print("=" * 60)
    print("  Full Combined Clock Training (Fixed Lambda, single model)")
    print("=" * 60)

    start_total = time.time()

    # 1. Load Data
    X, y_raw, cpg_names, ids = load_training_data("clock_combined_full")

    print(f"  Memory allocated for X: {X.nbytes / 1e9:.2f} GB")
    print(f"  y_raw range: {y_raw.min():.1f} - {y_raw.max():.1f}")
    
    y_t = transform_age(y_raw)
    
    # Clean up any lingering objects before heavy CV
    gc.collect()

    LAMBDA_COMBINED = 0.010474566337054866
    print("\n  Training ElasticNet (alpha=0.5) with fixed lambda...")
    
    start_train = time.time()
    
    model = ElasticNet(
        alpha=0.5,
        lambda_path=np.array([LAMBDA_COMBINED]),
        n_splits=0,
        standardize=True,
        fit_intercept=True,
        max_iter=100000,
        tol=1e-7,
        random_state=42
    )

    model.fit(X, y_t)
    
    train_time = time.time() - start_train
    print(f"  Training completed in {train_time:.1f} seconds.")
    
    opt_lambda = LAMBDA_COMBINED
    best_idx = 0
    
    coefs = model.coef_path_[:, best_idx]
    intercept = float(model.intercept_path_[best_idx])
    n_nonzero = int(np.sum(coefs != 0))
    
    print(f"\n  Optimal Lambda: {opt_lambda:.6f}")
    print(f"  Non-zero CpGs:  {n_nonzero}")

    preds_t = X @ coefs + intercept
    preds_years = anti_transform_age(preds_t)
    mae = float(np.mean(np.abs(preds_years - y_raw)))
    r = float(np.corrcoef(preds_years, y_raw)[0, 1])

    print(f"  In-sample MAE:  {mae:.2f} years")
    print(f"  In-sample r:    {r:.4f}")

    # 3. Save coefficients
    mask = coefs != 0
    coef_df = pd.DataFrame({
        "cpg": ["(Intercept)"] + [cpg_names[i] for i in range(len(cpg_names)) if mask[i]],
        "coefficient": [intercept] + coefs[mask].tolist()
    })

    out_csv = MODEL_DIR / "Combined_Full_coef.csv"
    coef_df.to_csv(out_csv, index=False)
    print(f"  Model coefficients saved to: {out_csv}")
    
    # 4. Save summary
    summary_df = pd.DataFrame([{
        "model_name": "Combined_Full",
        "n_train": len(y_raw),
        "n_cpgs_nonzero": n_nonzero,
        "optimal_lambda": opt_lambda,
        "intercept": intercept,
        "insample_mae": mae,
        "insample_r": r,
        "training_time_sec": train_time
    }])
    summary_df.to_csv(MODEL_DIR / "Combined_Full_summary.csv", index=False)

    print(f"\n{'='*60}")
    print(f"  Total Script Time: {time.time() - start_total:.1f}s")
    print(f"{'='*60}")

if __name__ == "__main__":
    main()
