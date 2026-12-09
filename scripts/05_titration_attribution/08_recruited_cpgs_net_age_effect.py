import os
PROJECT_ROOT = os.environ.get("PROJECT_ROOT", ".")  # repo root; see README
"""
08_recruited_cpgs_net_age_effect.py
Quantifies the net and marginal effect of newly recruited CpGs on age predictions
for European (N=541) vs. African (N=413) test individuals across 50 paired resamples
for 1 AFR and 5 AFR conditions.
"""

import sys
import os
from pathlib import Path
import numpy as np
import pandas as pd

ROOT = Path(PROJECT_ROOT)
DATA = ROOT / "data/processed/learning_curve_data"
OUT = ROOT / "results/afr_composition_fixed_n"
CHECKPOINTS = OUT / "checkpoints"

def horvath_transform(t):
    """Horvath anti-log transform from pre-transform score to predicted age."""
    return np.where(t <= 0, 21.0 * np.exp(t) - 1.0, 21.0 * t + 20.0)

def main():
    print("Loading data infrastructure...", flush=True)
    # 1. Load CpG names for EUR and AFR
    eur_cpg_names = (DATA / "clock_combined_full_eur_cpg_names.txt").read_text().splitlines()
    afr_cpg_names = (DATA / "clock_combined_full_afr_cpg_names.txt").read_text().splitlines()
    
    eur_cpg_to_idx = {name: i for i, name in enumerate(eur_cpg_names)}
    afr_cpg_to_idx = {name: i for i, name in enumerate(afr_cpg_names)}
    
    # 2. Dimensions and memory-mapped matrices
    eur_dims = list(map(int, (DATA / "clock_combined_full_eur_X_dims.txt").read_text().splitlines()[:2]))
    afr_dims = list(map(int, (DATA / "clock_combined_full_afr_X_dims.txt").read_text().splitlines()[:2]))
    
    eur_X = np.memmap(str(DATA / "clock_combined_full_eur_X.bin"), dtype=np.float64, mode='r', shape=tuple(eur_dims))
    afr_X = np.memmap(str(DATA / "clock_combined_full_afr_X.bin"), dtype=np.float64, mode='r', shape=tuple(afr_dims))
    
    # 3. Metadata and test splits
    eur_meta = pd.read_csv(DATA / "clock_combined_full_eur_y.csv")
    afr_meta = pd.read_csv(DATA / "clock_combined_full_afr_y.csv")
    
    eur_test_meta = pd.read_csv(DATA / "split_eur_test.csv")
    afr_test_meta = pd.read_csv(DATA / "split_afr_test.csv")
    
    eur_test_idx = pd.Index(eur_meta.sample_id).get_indexer(eur_test_meta.sample_id)
    afr_test_idx = pd.Index(afr_meta.sample_id).get_indexer(afr_test_meta.sample_id)
    
    eur_actual_age = eur_meta.age_raw.iloc[eur_test_idx].to_numpy()
    afr_actual_age = afr_meta.age_raw.iloc[afr_test_idx].to_numpy()
    
    eur_sample_ids = eur_meta.sample_id.iloc[eur_test_idx].to_numpy()
    afr_sample_ids = afr_meta.sample_id.iloc[afr_test_idx].to_numpy()
    
    n_eur = len(eur_test_idx)
    n_afr = len(afr_test_idx)
    print(f"Test cohorts: EUR N={n_eur}, AFR N={n_afr}", flush=True)

    iterations = 50
    conditions = [1, 5]

    all_records = []

    for it in range(1, iterations + 1):
        if it % 10 == 0 or it == 1:
            print(f"Processing iteration {it}/{iterations}...", flush=True)

        # Baseline 0 AFR model
        base_file = CHECKPOINTS / f"afr0000_iter{it:02d}.csv"
        df_base = pd.read_csv(base_file)
        base_intercept = float(df_base[df_base.cpg == "(Intercept)"].coefficient.values[0])
        df_base_cpgs = df_base[df_base.cpg != "(Intercept)"].copy()
        base_cpg_names = df_base_cpgs.cpg.tolist()
        base_weights = df_base_cpgs.coefficient.to_numpy()
        
        base_eur_idx = [eur_cpg_to_idx[c] for c in base_cpg_names]
        base_afr_idx = [afr_cpg_to_idx[c] for c in base_cpg_names]
        
        eur_X_base = eur_X[base_eur_idx, :][:, eur_test_idx]
        afr_X_base = afr_X[base_afr_idx, :][:, afr_test_idx]
        
        base_lin_eur = eur_X_base.T @ base_weights
        base_lin_afr = afr_X_base.T @ base_weights
        
        pred_base_eur = horvath_transform(base_lin_eur + base_intercept)
        pred_base_afr = horvath_transform(base_lin_afr + base_intercept)
        
        base_set = set(base_cpg_names)

        for afr_n in conditions:
            stem = f"afr{afr_n:04d}_iter{it:02d}"
            df_target = pd.read_csv(CHECKPOINTS / f"{stem}.csv")
            target_intercept = float(df_target[df_target.cpg == "(Intercept)"].coefficient.values[0])
            df_target_cpgs = df_target[df_target.cpg != "(Intercept)"].copy()
            
            target_dict = dict(zip(df_target_cpgs.cpg, df_target_cpgs.coefficient))
            
            retained_cpgs = [c for c in target_dict if c in base_set]
            recruited_cpgs = [c for c in target_dict if c not in base_set]
            
            retained_weights = np.array([target_dict[c] for c in retained_cpgs])
            recruited_weights = np.array([target_dict[c] for c in recruited_cpgs])
            
            retained_eur_idx = [eur_cpg_to_idx[c] for c in retained_cpgs]
            retained_afr_idx = [afr_cpg_to_idx[c] for c in retained_cpgs]
            
            recruited_eur_idx = [eur_cpg_to_idx[c] for c in recruited_cpgs]
            recruited_afr_idx = [afr_cpg_to_idx[c] for c in recruited_cpgs]
            
            eur_X_ret = eur_X[retained_eur_idx, :][:, eur_test_idx] if len(retained_eur_idx) > 0 else np.zeros((0, n_eur))
            afr_X_ret = afr_X[retained_afr_idx, :][:, afr_test_idx] if len(retained_afr_idx) > 0 else np.zeros((0, n_afr))
            
            eur_X_rec = eur_X[recruited_eur_idx, :][:, eur_test_idx] if len(recruited_eur_idx) > 0 else np.zeros((0, n_eur))
            afr_X_rec = afr_X[recruited_afr_idx, :][:, afr_test_idx] if len(recruited_afr_idx) > 0 else np.zeros((0, n_afr))
            
            ret_lin_eur = eur_X_ret.T @ retained_weights if len(retained_weights) > 0 else np.zeros(n_eur)
            ret_lin_afr = afr_X_ret.T @ retained_weights if len(retained_weights) > 0 else np.zeros(n_afr)
            
            rec_lin_eur = eur_X_rec.T @ recruited_weights if len(recruited_weights) > 0 else np.zeros(n_eur)
            rec_lin_afr = afr_X_rec.T @ recruited_weights if len(recruited_weights) > 0 else np.zeros(n_afr)
            
            # Predictions
            t_full_eur = target_intercept + ret_lin_eur + rec_lin_eur
            t_full_afr = target_intercept + ret_lin_afr + rec_lin_afr
            pred_full_eur = horvath_transform(t_full_eur)
            pred_full_afr = horvath_transform(t_full_afr)
            
            t_ret_eur = target_intercept + ret_lin_eur
            t_ret_afr = target_intercept + ret_lin_afr
            pred_ret_eur = horvath_transform(t_ret_eur)
            pred_ret_afr = horvath_transform(t_ret_afr)
            
            t_rec_eur = target_intercept + rec_lin_eur
            t_rec_afr = target_intercept + rec_lin_afr
            pred_rec_eur = horvath_transform(t_rec_eur)
            pred_rec_afr = horvath_transform(t_rec_afr)
            
            t_base_eur = base_intercept + base_lin_eur
            t_base_afr = base_intercept + base_lin_afr
            
            # Store EUR individual observations
            for idx in range(n_eur):
                all_records.append(dict(
                    iteration=it,
                    afr_n=afr_n,
                    test_dataset="EUR_Test",
                    sample_id=eur_sample_ids[idx],
                    actual_age=eur_actual_age[idx],
                    pred_base=pred_base_eur[idx],
                    pred_ret=pred_ret_eur[idx],
                    pred_rec=pred_rec_eur[idx],
                    pred_full=pred_full_eur[idx],
                    raw_ret_score=ret_lin_eur[idx],
                    raw_rec_score=rec_lin_eur[idx],
                    delta_age_from_base=pred_full_eur[idx] - pred_base_eur[idx],
                    delta_age_from_recruited=pred_full_eur[idx] - pred_ret_eur[idx],
                    delta_pretransform_from_base=t_full_eur[idx] - t_base_eur[idx]
                ))
            
            # Store AFR individual observations
            for idx in range(n_afr):
                all_records.append(dict(
                    iteration=it,
                    afr_n=afr_n,
                    test_dataset="AFR_Test",
                    sample_id=afr_sample_ids[idx],
                    actual_age=afr_actual_age[idx],
                    pred_base=pred_base_afr[idx],
                    pred_ret=pred_ret_afr[idx],
                    pred_rec=pred_rec_afr[idx],
                    pred_full=pred_full_afr[idx],
                    raw_ret_score=ret_lin_afr[idx],
                    raw_rec_score=rec_lin_afr[idx],
                    delta_age_from_base=pred_full_afr[idx] - pred_base_afr[idx],
                    delta_age_from_recruited=pred_full_afr[idx] - pred_ret_afr[idx],
                    delta_pretransform_from_base=t_full_afr[idx] - t_base_afr[idx]
                ))

    print(f"Total pooled individual observations collected: {len(all_records)}", flush=True)
    df_all = pd.DataFrame(all_records)
    out_all_csv = OUT / "cpg_net_age_effects_all_iterations.csv"
    df_all.to_csv(out_all_csv, index=False)
    print(f"Saved: {out_all_csv}", flush=True)

    # Compute individual-level ensemble summary (mean across the 50 iterations per individual)
    print("Computing individual-level ensemble summary across 50 iterations...", flush=True)
    df_indiv = df_all.groupby(["afr_n", "test_dataset", "sample_id"]).agg(
        actual_age=("actual_age", "first"),
        mean_pred_base=("pred_base", "mean"),
        mean_pred_full=("pred_full", "mean"),
        mean_pred_ret=("pred_ret", "mean"),
        mean_pred_rec=("pred_rec", "mean"),
        mean_delta_age_from_base=("delta_age_from_base", "mean"),
        mean_delta_age_from_recruited=("delta_age_from_recruited", "mean"),
        mean_raw_rec_score=("raw_rec_score", "mean"),
        mean_raw_ret_score=("raw_ret_score", "mean"),
        mean_delta_pretransform=("delta_pretransform_from_base", "mean")
    ).reset_index()
    out_indiv_csv = OUT / "cpg_net_age_effects_individual_summary.csv"
    df_indiv.to_csv(out_indiv_csv, index=False)
    print(f"Saved: {out_indiv_csv}", flush=True)

    # Condition-level summary statistics
    print("\n=== SUMMARY STATISTICS BY ANCESTRY & CONDITION ===")
    summary = df_all.groupby(["afr_n", "test_dataset"]).agg(
        mean_delta_from_base=("delta_age_from_base", "mean"),
        median_delta_from_base=("delta_age_from_base", "median"),
        sd_delta_from_base=("delta_age_from_base", "std"),
        mean_delta_from_recruited=("delta_age_from_recruited", "mean"),
        median_delta_from_recruited=("delta_age_from_recruited", "median"),
        mean_raw_rec_score=("raw_rec_score", "mean"),
        median_raw_rec_score=("raw_rec_score", "median")
    ).reset_index()
    print(summary.to_string(index=False), flush=True)
    out_summary_csv = OUT / "cpg_net_age_effects_summary.csv"
    summary.to_csv(out_summary_csv, index=False)
    print(f"Saved: {out_summary_csv}", flush=True)

if __name__ == "__main__":
    main()
