#!/usr/bin/env python3
import os
PROJECT_ROOT = os.environ.get("PROJECT_ROOT", ".")  # repo root; see README
"""
16_recruited_cpg_ancestry_enrichment.py

Are CpGs recruited after adding 1 or 5 AFR training individuals more
ancestry-differential than expected from the genome-wide background, and do their
weights imply a larger AFR shift than the same weights placed on comparable CpGs?

Stage 1 (cached): per-CpG statistics for all 410,919 CpGs.
  EUR reference = full EUR training split (N = 2,170).
  AFR reference = AFR training split minus every AFR individual ever added in
                  any +1 or +5 AFR model (all 50 iterations), so no individual
                  that influenced a model is used to describe ancestry.
  Per CpG: d = mean_AFR - mean_EUR; pooled SD; std_d = d / pooled SD;
           EUR SD; EUR mean; Pearson r with age in EUR.
  Test sets are never used.

Stage 2 (per iteration, +1 and +5 AFR; sets = recruited, retained, dropped,
plus the 0-AFR model's CpGs as a reference):
  Test 1  Enrichment, all-CpG background: mean |std_d| of the set vs 10,000
          random same-size sets drawn from all CpGs.
  Test 2  Enrichment, matched background: same, but each set CpG is replaced by
          a random CpG from the same (EUR SD decile x |r_age| bin) stratum.
          |r_age| bins are finer in the upper tail where clock CpGs sit.
  Test 3  Direction, matched background: implied AFR shift S = 21 * sum(w * d)
          (years) vs. S computed with the same weights placed on matched random
          CpGs (one-sided, larger = more AFR-raising).
Outputs: results/afr_composition_fixed_n/recruited_attribution/
"""

from pathlib import Path
import numpy as np
import pandas as pd

ROOT = Path(PROJECT_ROOT)
DATA = ROOT / "data/processed/learning_curve_data"
RES = ROOT / "results/afr_composition_fixed_n"
CK = RES / "checkpoints"
OUT = RES / "recruited_attribution"
BG = OUT / "cpg_background_ancestry_stats.csv.gz"
N_NULL = 10000
BLOCK = 8000
rng = np.random.default_rng(20261112)


# ------------------------------------------------------------- stage 1
def open_pop(pop):
    names = np.array((DATA / f"clock_combined_full_{pop}_cpg_names.txt").read_text().splitlines())
    p, n = map(int, (DATA / f"clock_combined_full_{pop}_X_dims.txt").read_text().splitlines()[:2])
    X = np.memmap(DATA / f"clock_combined_full_{pop}_X.bin", dtype=np.float64, mode="r", shape=(p, n))
    age = pd.read_csv(DATA / f"clock_combined_full_{pop}_y.csv").age_raw.to_numpy()
    return names, X, age


def block_stats(X, cols, age=None):
    m, v, r = [], [], []
    a = None if age is None else (age[cols] - age[cols].mean()) / age[cols].std()
    for lo in range(0, X.shape[0], BLOCK):
        B = np.asarray(X[lo:lo + BLOCK][:, cols])
        mu, sd = B.mean(1), B.std(1, ddof=1)
        m.append(mu); v.append(sd ** 2)
        if a is not None:
            r.append(((B - mu[:, None]) @ a) / ((len(cols) - 1) * np.where(sd > 0, sd, np.nan)))
        if lo % (BLOCK * 10) == 0:
            print(f"  rows {lo:,}", flush=True)
    return np.concatenate(m), np.concatenate(v), (np.concatenate(r) if r else None)


if not BG.exists():
    print("Stage 1: computing background statistics for all CpGs", flush=True)
    man = pd.read_csv(RES / "sample_manifest.csv")
    ever_added = man[(man.Population == "AFR") & (man.Rank <= 5)].original_idx.unique()
    afr_train = np.loadtxt(DATA / "split_afr_train_indices.txt", dtype=int)
    eur_train = np.loadtxt(DATA / "split_eur_train_indices.txt", dtype=int)
    afr_ref = np.setdiff1d(afr_train, ever_added)
    print(f"  EUR reference N={len(eur_train)}; AFR reference N={len(afr_ref)} "
          f"({len(ever_added)} ever-added AFR excluded)", flush=True)
    en, eX, eage = open_pop("eur")
    an, aX, _ = open_pop("afr")
    em, ev, er = block_stats(eX, np.sort(eur_train), eage)
    am, av, _ = block_stats(aX, np.sort(afr_ref))
    ai = pd.Index(an).get_indexer(en)
    assert (ai >= 0).all()
    am, av = am[ai], av[ai]
    psd = np.sqrt((ev + av) / 2)
    bg = pd.DataFrame(dict(cpg=en, eur_mean=em, eur_sd=np.sqrt(ev), afr_mean=am, afr_sd=np.sqrt(av),
                           d=am - em, std_d=(am - em) / psd, r_age_eur=er))
    bg.to_csv(BG, index=False)
    print(f"  saved {BG}", flush=True)

bg = pd.read_csv(BG)
bg = bg[np.isfinite(bg.std_d) & np.isfinite(bg.r_age_eur)].reset_index(drop=True)
print(f"Background: {len(bg):,} CpGs with finite statistics", flush=True)

# strata: EUR SD decile x |r_age| bin (fine upper tail)
bg["abs_std_d"] = bg.std_d.abs()
bg["abs_r"] = bg.r_age_eur.abs()
sd_bin = pd.qcut(bg.eur_sd, 10, labels=False)
r_edges = np.unique(np.quantile(bg.abs_r, [0, .5, .75, .9, .95, .975, .99, .995, .999, 1]))
r_bin = np.clip(np.searchsorted(r_edges, bg.abs_r, side="right") - 1, 0, len(r_edges) - 2)
bg["stratum"] = sd_bin * 100 + r_bin
strata = {s: idx.to_numpy() for s, idx in bg.groupby("stratum").groups.items()}
row = pd.Series(np.arange(len(bg)), index=bg.cpg)
abs_sd_all = bg.abs_std_d.to_numpy()
d_all = bg.d.to_numpy()
strat_all = bg.stratum.to_numpy()
print(f"{len(strata)} strata; smallest has {min(len(v) for v in strata.values())} CpGs", flush=True)


def matched_draws(idx):
    """N_NULL x len(idx) matrix of background rows, stratum-matched to idx."""
    out = np.empty((N_NULL, len(idx)), dtype=np.int64)
    for j, i in enumerate(idx):
        pool = strata[strat_all[i]]
        out[:, j] = pool[rng.integers(0, len(pool), N_NULL)]
    return out


# ------------------------------------------------------------- stage 2
def load(k, it):
    d = pd.read_csv(CK / f"afr{k:04d}_iter{it:02d}.csv")
    d = d[d.cpg != "(Intercept)"]
    return dict(zip(d.cpg, d.coefficient))


rows = []
for it in range(1, 51):
    w0 = load(0, it)
    for k in [1, 5]:
        wk = load(k, it)
        sets = {
            "recruited": {c: wk[c] for c in wk if c not in w0},
            "retained": {c: wk[c] for c in wk if c in w0},
            "dropped": {c: w0[c] for c in w0 if c not in wk},
            "baseline_0afr": w0,
        }
        for name, ws in sets.items():
            cps = [c for c in ws if c in row.index]
            if len(cps) < 2:
                continue
            idx = row[cps].to_numpy()
            w = np.array([ws[c] for c in cps])
            obs_abs = abs_sd_all[idx].mean()
            rnd = rng.integers(0, len(bg), (N_NULL, len(idx)))
            null_all = abs_sd_all[rnd].mean(1)
            m = matched_draws(idx)
            null_match = abs_sd_all[m].mean(1)
            S_obs = 21.0 * (w * d_all[idx]).sum()
            S_null = 21.0 * (d_all[m] * w).sum(1)
            rows.append(dict(
                iteration=it, afr_n=k, cpg_set=name, n_cpgs=len(idx),
                mean_abs_std_d=obs_abs,
                pctile_vs_all=float(np.mean((abs_sd_all[idx][:, None] > abs_sd_all[rnd[0]][None, :]).mean(1))),
                null_all_mean=null_all.mean(), p_enrich_all=(1 + (null_all >= obs_abs).sum()) / (N_NULL + 1),
                fold_vs_all=obs_abs / null_all.mean(),
                null_match_mean=null_match.mean(), p_enrich_matched=(1 + (null_match >= obs_abs).sum()) / (N_NULL + 1),
                fold_vs_matched=obs_abs / null_match.mean(),
                shift_years=S_obs, null_shift_mean=S_null.mean(), null_shift_sd=S_null.std(),
                z_shift_matched=(S_obs - S_null.mean()) / S_null.std(),
                p_shift_matched=(1 + (S_null >= S_obs).sum()) / (N_NULL + 1)))
    if it % 10 == 0:
        print(f"iteration {it} done", flush=True)

res = pd.DataFrame(rows)
res.to_csv(OUT / "ancestry_enrichment_vs_background.csv", index=False)

# genome-wide reference numbers
print(f"\nGenome-wide |std_d|: median {bg.abs_std_d.median():.2f}, mean {bg.abs_std_d.mean():.2f}, "
      f"90th pct {bg.abs_std_d.quantile(.9):.2f}, 99th pct {bg.abs_std_d.quantile(.99):.2f}")
q = lambda s: f"{s.median():.2f} [{s.quantile(.025):.2f}, {s.quantile(.975):.2f}]"
for k in [1, 5]:
    print(f"\n=== +{k} AFR (median [2.5, 97.5 pct] across iterations) ===")
    for name in ["recruited", "retained", "dropped", "baseline_0afr"]:
        d = res[(res.afr_n == k) & (res.cpg_set == name)]
        if d.empty:
            continue
        print(f" {name:14s} n={d.n_cpgs.median():.0f}  mean|std_d| {q(d.mean_abs_std_d)}  "
              f"fold vs all {q(d.fold_vs_all)} (p<.05 {(d.p_enrich_all < .05).sum()}/50)  "
              f"fold vs matched {q(d.fold_vs_matched)} (p<.05 {(d.p_enrich_matched < .05).sum()}/50)  "
              f"pctile {q(d.pctile_vs_all)}")
        print(f" {'':14s} shift {q(d.shift_years)} yr vs matched null {q(d.null_shift_mean)}; "
              f"z {q(d.z_shift_matched)}; p<.05 {(d.p_shift_matched < .05).sum()}/50")
print("\nDone.")
