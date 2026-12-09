#!/usr/bin/env python3
import os
PROJECT_ROOT = os.environ.get("PROJECT_ROOT", ".")  # repo root; see README
"""
15_recruited_cpg_shift_attribution.py

Attributes each test individual's change in predicted age (0-AFR model -> 1- or
5-AFR model, same iteration) to four parts of the model change:

  I  intercept/offset change
  R  reweighting of CpGs retained from the 0-AFR model
  N  CpGs newly recruited in the k-AFR model
  D  CpGs dropped from the 0-AFR model

Coefficients in the checkpoints are on the raw beta scale, so the intercept
absorbs sum(w * mean_train(x)). Earlier scripts (07/08) summed w*x over recruited
CpGs without centering, which mixes that offset into the "recruited" effect and
moves EUR and AFR alike by ~10 years. Here every CpG is centered at the mean of
the 0-AFR model's training set (1,650 EUR individuals), so each component is a
deviation from the European reference the baseline clock was trained on, and

  eta_k(i) = eta_0(i) + I + R_i + N_i + D_i      (exact)

Predicted age is the Horvath anti-log transform of eta. The four parts are
converted to years with exact Shapley values over the 16 coalitions, so
phi_I + phi_R + phi_N + phi_D = pred_k(i) - pred_0(i) exactly.

Additional per-iteration analyses:
  * Weight-direction test: is sum_j w_j * d_j over recruited CpGs larger than
    under random sign flips of w? d_j = AFR minus EUR mean methylation, computed
    in held-in training pools only (AFR training pool minus the added individuals,
    vs the EUR training draw), so it is independent of the test sets.
  * Driver analysis: baseline-model residual of the added AFR training
    individual(s), and the recruited-CpG shift those individuals themselves receive.
  * Centering robustness: N recomputed with the k-AFR model's own training mean.

Outputs: results/afr_composition_fixed_n/recruited_attribution/
"""

from pathlib import Path
import itertools
import numpy as np
import pandas as pd

ROOT = Path(PROJECT_ROOT)
DATA = ROOT / "data/processed/learning_curve_data"
RES = ROOT / "results/afr_composition_fixed_n"
CK = RES / "checkpoints"
OUT = RES / "recruited_attribution"
OUT.mkdir(exist_ok=True)

ITERS = range(1, 51)
CONDS = [1, 5]
TOTAL = 1650
N_FLIPS = 10000
rng = np.random.default_rng(20261112)


def horvath(t):
    return np.where(t <= 0, 21.0 * np.exp(t) - 1.0, 21.0 * t + 20.0)


def load_model(k, it):
    d = pd.read_csv(CK / f"afr{k:04d}_iter{it:02d}.csv")
    b = float(d.loc[d.cpg == "(Intercept)", "coefficient"].iloc[0])
    d = d[d.cpg != "(Intercept)"]
    return b, dict(zip(d.cpg, d.coefficient))


# ---------------------------------------------------------------- load data
models = {(k, it): load_model(k, it) for k in [0] + CONDS for it in ITERS}
union = sorted(set().union(*[set(w) for _, w in models.values()]))
col = {c: j for j, c in enumerate(union)}
print(f"{len(union)} CpGs in the union of 0/1/5-AFR models", flush=True)


def extract(pop):
    names = (DATA / f"clock_combined_full_{pop}_cpg_names.txt").read_text().splitlines()
    p, n = map(int, (DATA / f"clock_combined_full_{pop}_X_dims.txt").read_text().splitlines()[:2])
    X = np.memmap(DATA / f"clock_combined_full_{pop}_X.bin", dtype=np.float64, mode="r", shape=(p, n))
    idx = pd.Index(names).get_indexer(union)
    assert (idx >= 0).all()
    order = np.argsort(idx)
    sub = np.empty((len(union), n))
    sub[order] = X[idx[order]]
    meta = pd.read_csv(DATA / f"clock_combined_full_{pop}_y.csv")
    test = pd.Index(meta.sample_id).get_indexer(pd.read_csv(DATA / f"split_{pop}_test.csv").sample_id)
    assert (test >= 0).all() and np.isfinite(sub).all()
    return sub.T, meta, test  # samples x CpGs


Xe, meta_e, test_e = extract("eur")
Xa, meta_a, test_a = extract("afr")
age_e, age_a = meta_e.age_raw.to_numpy(), meta_a.age_raw.to_numpy()
afr_train_pool = np.loadtxt(DATA / "split_afr_train_indices.txt", dtype=int)

man = pd.read_csv(RES / "sample_manifest.csv")
assert (meta_e.sample_id.iloc[man.query("Population=='EUR'").original_idx].values
        == man.query("Population=='EUR'").sample_id.values).all()


def train_sets(it, k):
    m = man[man.Iteration == it]
    e = m[(m.Population == "EUR") & (m.Rank <= TOTAL - k)].original_idx.to_numpy()
    a = m[(m.Population == "AFR") & (m.Rank <= k)].original_idx.to_numpy()
    return e, a


def vec(w, cpgs):
    v = np.zeros(len(union))
    for c in cpgs:
        v[col[c]] = w[c]
    return v


# Shapley weights for 4 players
PLAYERS = ["I", "R", "N", "D"]
COALITIONS = list(itertools.product([0, 1], repeat=4))


def shapley_years(eta0, comps):
    """comps: dict player -> array (n,). Returns dict player -> phi (n,)."""
    C = np.stack([comps[p] for p in PLAYERS])  # 4 x n
    val = {s: horvath(eta0 + (np.array(s)[:, None] * C).sum(0)) for s in COALITIONS}
    phi = {p: np.zeros_like(eta0) for p in PLAYERS}
    from math import factorial
    for j, p in enumerate(PLAYERS):
        for s in COALITIONS:
            if s[j]:
                continue
            size = sum(s)
            wgt = factorial(size) * factorial(3 - size) / factorial(4)
            s1 = list(s); s1[j] = 1
            phi[p] += wgt * (val[tuple(s1)] - val[s])
    return phi


# ---------------------------------------------------------------- main loop
indiv, iter_rows, align_rows, driver_rows, cpg_rows = [], [], [], [], []

for it in ITERS:
    b0, w0 = models[(0, it)]
    e0, _ = train_sets(it, 0)
    c0 = Xe[e0].mean(0)                         # EUR reference center
    v0 = vec(w0, w0)
    a0 = b0 + v0 @ c0                           # centered baseline offset

    for k in CONDS:
        bk, wk = models[(k, it)]
        ek, ak = train_sets(it, k)
        ret = [c for c in wk if c in w0]
        rec = [c for c in wk if c not in w0]
        drp = [c for c in w0 if c not in wk]
        vk = vec(wk, wk)
        ak_off = bk + vk @ c0
        vR = vec(wk, ret) - vec(w0, ret)
        vN = vec(wk, rec)
        vD = -vec(w0, drp)
        ck = np.vstack([Xe[ek], Xa[ak]]).mean(0)  # k-model's own training mean

        def decompose(X, ages, label, ids):
            Xc = X - c0
            eta0 = a0 + Xc @ v0
            etak = bk + X @ vk
            comps = dict(I=np.full(len(X), ak_off - a0), R=Xc @ vR, N=Xc @ vN, D=Xc @ vD)
            assert np.allclose(eta0 + sum(comps.values()), etak, atol=1e-9)
            phi = shapley_years(eta0, comps)
            p0, pk = horvath(eta0), horvath(etak)
            assert np.allclose(sum(phi.values()), pk - p0, atol=1e-8)
            return pd.DataFrame(dict(
                iteration=it, afr_n=k, test_dataset=label, sample_id=ids, age=ages,
                pred_0afr=p0, pred_kafr=pk, delta_pred=pk - p0,
                phi_intercept=phi["I"], phi_retained=phi["R"],
                phi_recruited=phi["N"], phi_dropped=phi["D"],
                lin_recruited_years=21.0 * comps["N"],
                lin_recruited_years_kcenter=21.0 * ((X - ck) @ vN)))

        de = decompose(Xe[test_e], age_e[test_e], "EUR_Test", meta_e.sample_id.iloc[test_e].values)
        da = decompose(Xa[test_a], age_a[test_a], "AFR_Test", meta_a.sample_id.iloc[test_a].values)
        indiv += [de, da]

        # ---- per-iteration summary
        row = dict(iteration=it, afr_n=k, n_retained=len(ret), n_recruited=len(rec), n_dropped=len(drp))
        for lab, d in [("EUR", de), ("AFR", da)]:
            for f in ["delta_pred", "phi_intercept", "phi_retained", "phi_recruited", "phi_dropped",
                      "lin_recruited_years_kcenter"]:
                row[f"{lab}_{f}"] = d[f].mean()
            row[f"{lab}_bias_0afr"] = (d.pred_0afr - d.age).mean()
            row[f"{lab}_bias_kafr"] = (d.pred_kafr - d.age).mean()
            row[f"{lab}_bias_kafr_minus_recruited"] = (d.pred_kafr - d.phi_recruited - d.age).mean()
            row[f"{lab}_mae_0afr"] = (d.pred_0afr - d.age).abs().mean()
            row[f"{lab}_mae_kafr"] = (d.pred_kafr - d.age).abs().mean()
            row[f"{lab}_mae_kafr_minus_recruited"] = (d.pred_kafr - d.phi_recruited - d.age).abs().mean()
        iter_rows.append(row)

        # ---- weight-direction (sign-flip) test, test-set independent
        afr_ref = np.setdiff1d(afr_train_pool, ak)
        d_j = Xa[afr_ref].mean(0) - Xe[ek].mean(0)
        sd_j = np.sqrt((Xa[afr_ref].var(0) + Xe[ek].var(0)) / 2)
        for setname, cps, wvec in [("recruited", rec, vN), ("retained", ret, vec(wk, ret)),
                                   ("dropped", drp, vec(w0, drp))]:
            if not cps:
                continue
            j = np.array([col[c] for c in cps])
            contrib = wvec[j] * d_j[j]                        # beta-scale shift (eta units)
            obs = contrib.sum()
            flips = rng.choice([-1.0, 1.0], size=(N_FLIPS, len(j))) @ contrib
            align_rows.append(dict(
                iteration=it, afr_n=k, cpg_set=setname, n_cpgs=len(j),
                ancestry_shift_years=21.0 * obs,
                null_mean=21.0 * flips.mean(), null_sd=21.0 * flips.std(),
                p_signflip=(1 + (flips >= obs).sum()) / (N_FLIPS + 1),
                frac_concordant=float(np.mean(contrib > 0)),
                mean_abs_std_diff=float(np.mean(np.abs(d_j[j] / sd_j[j])))))

        # ---- per-CpG contributions for recruited CpGs
        Xc_a = Xa[test_a] - c0
        Xc_e = Xe[test_e] - c0
        for c in rec:
            j = col[c]
            cpg_rows.append(dict(iteration=it, afr_n=k, cpg=c, weight=wk[c],
                                 afr_test_years=21.0 * wk[c] * Xc_a[:, j].mean(),
                                 eur_test_years=21.0 * wk[c] * Xc_e[:, j].mean(),
                                 std_ancestry_diff=d_j[j] / sd_j[j]))

        # ---- driver: added AFR training individual(s)
        Xadd = Xa[ak]
        eta0_add = a0 + (Xadd - c0) @ v0
        resid0 = horvath(eta0_add) - age_a[ak]
        driver_rows.append(dict(
            iteration=it, afr_n=k,
            added_mean_age=age_a[ak].mean(),
            added_mean_resid_0afr=resid0.mean(),
            added_lin_recruited_years=(21.0 * (Xadd - c0) @ vN).mean(),
            afr_test_phi_recruited=da.phi_recruited.mean(),
            eur_test_phi_recruited=de.phi_recruited.mean()))
    print(f"iteration {it} done", flush=True)

indiv = pd.concat(indiv, ignore_index=True)
iters = pd.DataFrame(iter_rows)
align = pd.DataFrame(align_rows)
driver = pd.DataFrame(driver_rows)
cpgs = pd.DataFrame(cpg_rows)

indiv.to_csv(OUT / "shift_attribution_individual.csv.gz", index=False)
iters.to_csv(OUT / "shift_attribution_by_iteration.csv", index=False)
align.to_csv(OUT / "weight_direction_signflip.csv", index=False)
driver.to_csv(OUT / "added_individual_driver.csv", index=False)
cpgs.to_csv(OUT / "recruited_cpg_contributions.csv", index=False)

# ---------------------------------------------------------------- console summary
q = lambda s: f"{s.mean():+.2f} [{s.quantile(.025):+.2f}, {s.quantile(.975):+.2f}]"
for k in CONDS:
    d = iters[iters.afr_n == k]
    print(f"\n=== {k} AFR (mean [2.5, 97.5 pct] across 50 iterations, years) ===")
    for f in ["delta_pred", "phi_intercept", "phi_retained", "phi_recruited", "phi_dropped"]:
        print(f"  {f:16s} EUR {q(d['EUR_' + f]):28s} AFR {q(d['AFR_' + f]):28s} "
              f"AFR-EUR {q(d['AFR_' + f] - d['EUR_' + f])}")
    did = d.AFR_phi_recruited - d.EUR_phi_recruited
    print(f"  iterations with recruited AFR-EUR > 0: {(did > 0).sum()}/50")
    print(f"  recruited share of AFR total shift: {(d.AFR_phi_recruited / d.AFR_delta_pred).median():.2f} (median)")
    print(f"  AFR bias 0afr {q(d.AFR_bias_0afr)} -> kafr {q(d.AFR_bias_kafr)} ; without recruited {q(d.AFR_bias_kafr_minus_recruited)}")
    print(f"  AFR MAE  0afr {q(d.AFR_mae_0afr)} -> kafr {q(d.AFR_mae_kafr)} ; without recruited {q(d.AFR_mae_kafr_minus_recruited)}")
    print(f"  EUR MAE  0afr {q(d.EUR_mae_0afr)} -> kafr {q(d.EUR_mae_kafr)} ; without recruited {q(d.EUR_mae_kafr_minus_recruited)}")
    print(f"  centering robustness (AFR recruited, k-model center): {q(d.AFR_lin_recruited_years_kcenter)}"
          f"  EUR: {q(d.EUR_lin_recruited_years_kcenter)}")
    a = align[align.afr_n == k]
    print(a.groupby("cpg_set").agg(shift=("ancestry_shift_years", "median"),
                                   p_lt_05=("p_signflip", lambda p: (p < .05).sum()),
                                   concord=("frac_concordant", "median"),
                                   n=("n_cpgs", "median")).to_string())
    dr = driver[driver.afr_n == k]
    print(f"  driver: corr(added resid_0afr, AFR-test recruited shift) = "
          f"{np.corrcoef(dr.added_mean_resid_0afr, dr.afr_test_phi_recruited)[0, 1]:+.2f}; "
          f"added individual's own recruited shift {q(dr.added_lin_recruited_years)}")
print("\nDone.")
