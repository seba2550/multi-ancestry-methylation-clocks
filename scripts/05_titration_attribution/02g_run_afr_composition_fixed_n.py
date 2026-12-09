"""Fixed-size AFR composition experiment (total training N=1650)."""
import os
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("OMP_NUM_THREADS", "1")
import argparse, fcntl, gc, hashlib, json, subprocess, time
from pathlib import Path
import numpy as np
import pandas as pd
from glmnet import ElasticNet

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data/processed/learning_curve_data"
OUT = ROOT / "results/afr_composition_fixed_n"
COUNTS = [0, 1, 5, 10, 25, 50, 100, 200, 825, 1650]
EUR_TOTAL, ITERATIONS = 1650, 50
ENDPOINT_ITERATIONS = 1
EXPECTED_MODELS = (len(COUNTS) - 1) * ITERATIONS + ENDPOINT_ITERATIONS
MATRIX_BLOCK = 16384
CONFIG = dict(version=1, total_n=1650, afr_counts=COUNTS, iterations=ITERATIONS,
              endpoint_iterations=ENDPOINT_ITERATIONS, alpha=.5, cv_folds=3, cv_seed=20260924,
              eur_seed="20260925 + zero-based iteration; shuffled then prefix",
              afr_seed="20260924 + zero-based iteration; permutation prefix",
              sampling="without replacement; fixed total N; nested replacement")

def atomic(path, obj):
    tmp = path.with_suffix('.tmp'); tmp.write_text(json.dumps(obj, indent=2)); tmp.replace(path)

def population(pop):
    pre = DATA / ('clock_combined_full_' + pop)
    d = Path(str(pre) + '_X_dims.txt').read_text().splitlines(); p, n = map(int, d[:2])
    names = np.array(Path(str(pre) + '_cpg_names.txt').read_text().splitlines())
    meta = pd.read_csv(str(pre) + '_y.csv')
    train = np.loadtxt(DATA / f'split_{pop}_train_indices.txt', dtype=int)
    testmeta = pd.read_csv(DATA / f'split_{pop}_test.csv'); test = pd.Index(meta.sample_id).get_indexer(testmeta.sample_id)
    assert d[2] == 'cpgs_samples' and len(names) == p and len(meta) == n and (test >= 0).all()
    X = np.memmap(str(pre) + '_X.bin', dtype=np.float64, mode='r', shape=(p, n))
    return dict(X=X, names=names, meta=meta, train=train, test=test)

def draws(eur, afr, it):
    base = np.random.RandomState(20260925 + it).choice(eur['train'], EUR_TOTAL, replace=False)
    base = np.random.RandomState(20260925 + it + 1000000).permutation(base)
    a = np.random.RandomState(20260924 + it).permutation(afr['train'])
    return base, a

def write_progress():
    """Update only the small live-progress files from completed checkpoints."""
    files = sorted((OUT/'checkpoints').glob('*.json'))
    records = [json.loads(f.read_text()) for f in files]
    metrics = pd.DataFrame([m for r in records for m in r['metrics']])
    n = len(files)
    counts = metrics.groupby('AFR_N').Iteration.nunique().to_dict() if not metrics.empty else {}
    atomic(OUT/'status.json', dict(completed_models=n, expected_models=EXPECTED_MODELS, complete=n==EXPECTED_MODELS))
    lines=['# Fixed-size AFR composition progress','','Completed: %d/%d models (%.1f%%)'%(n,EXPECTED_MODELS,100*n/EXPECTED_MODELS),'','| AFR N | EUR N | Completed |','|---:|---:|---:|']
    lines += [f'| {a} | {EUR_TOTAL-a} | {counts.get(a,0)} / {ENDPOINT_ITERATIONS if a==1650 else ITERATIONS} |' for a in COUNTS]
    (OUT/'progress.md').write_text('\n'.join(lines)+'\n')

def summarize():
    files = sorted((OUT/'checkpoints').glob('*.json'))
    if not files: return
    recs = [json.loads(f.read_text()) for f in files]
    metrics = pd.DataFrame([m for r in recs for m in r['metrics']]); metrics.to_csv(OUT/'metrics.csv', index=False)
    coefs = pd.concat([pd.read_csv(OUT/'checkpoints'/(f.stem+'.csv')) for f in files], ignore_index=True); coefs.to_csv(OUT/'coefficients.csv', index=False)
    base = metrics[metrics.AFR_N == 0][['Iteration','Test_Dataset','MAE']].rename(columns={'MAE':'Baseline_MAE'})
    paired = metrics.merge(base, on=['Iteration','Test_Dataset'], how='left'); paired['MAE_improvement'] = paired.Baseline_MAE - paired.MAE; paired.to_csv(OUT/'paired_changes.csv', index=False)
    gap = metrics.pivot(index=['AFR_N','Iteration'], columns='Test_Dataset', values='MAE').reset_index(); gap['AFR_minus_EUR_MAE'] = gap.AFR_Test - gap.EUR_Test; gap['absolute_MAE_gap'] = gap.AFR_minus_EUR_MAE.abs(); gap.to_csv(OUT/'accuracy_gap.csv', index=False)
    m = metrics.sort_values(['Test_Dataset','Iteration','AFR_N']).copy(); g=m.groupby(['Test_Dataset','Iteration']); m['EUR_replacements']=g.AFR_N.diff(); m['MAE_improvement_per_replacement']=-g.MAE.diff()/m.EUR_replacements; m.to_csv(OUT/'marginal_benefit.csv', index=False)
    summary = metrics.groupby(['AFR_N','EUR_N','Test_Dataset']).agg(n=('MAE','size'), mean_MAE=('MAE','mean'), lower_MAE=('MAE',lambda x:x.quantile(.025)), upper_MAE=('MAE',lambda x:x.quantile(.975)), mean_MedAE=('MedAE','mean'), mean_R=('Pearson_R','mean'), mean_CpGs=('Num_CpGs','mean')).reset_index(); summary.to_csv(OUT/'summary.csv', index=False)
    write_progress()
    n = len(files)
    if n % 10 == 0 or (recs and recs[-1]['metrics'][0]['AFR_N'] != 0 and recs[-1]['metrics'][0]['Iteration'] == 1): subprocess.run(['Rscript', str(ROOT/'scripts/03l_plot_afr_composition_fixed_n.R'), str(OUT)], check=False)

def main():
    ap=argparse.ArgumentParser(); ap.add_argument('--preflight',action='store_true'); ap.add_argument('--summarize-only',action='store_true'); ap.add_argument('--max-new-models',type=int); ap.add_argument('--summary-every',type=int,default=10); args=ap.parse_args()
    if args.summary_every < 1: ap.error('--summary-every must be positive')
    OUT.mkdir(parents=True, exist_ok=True); (OUT/'checkpoints').mkdir(exist_ok=True); lock=(OUT/'run.lock').open('w'); fcntl.flock(lock, fcntl.LOCK_EX|fcntl.LOCK_NB)
    if args.summarize_only: summarize(); return
    eur, afr = population('eur'), population('afr'); align=pd.Index(afr['names']).get_indexer(eur['names']); assert (align>=0).all() and len(afr['train'])>=1650
    cfg=dict(CONFIG,n_cpgs=len(align), inputs={});
    for f in sorted(DATA.glob('split_*')): cfg['inputs'][f.name]=hashlib.sha256(f.read_bytes()).hexdigest()
    if (OUT/'config.json').exists(): assert json.loads((OUT/'config.json').read_text()) == cfg, 'Inputs/config changed; use a new output directory'
    else: atomic(OUT/'config.json',cfg)
    manifest=[]
    for it in range(ITERATIONS):
        e,a=draws(eur,afr,it); manifest += [pd.DataFrame(dict(Iteration=it+1,Population='EUR',Rank=np.arange(1,1651),original_idx=e,sample_id=eur['meta'].sample_id.iloc[e].values,age=eur['meta'].age_raw.iloc[e].values)), pd.DataFrame(dict(Iteration=it+1,Population='AFR',Rank=np.arange(1,1651),original_idx=a,sample_id=afr['meta'].sample_id.iloc[a].values,age=afr['meta'].age_raw.iloc[a].values))]
    pd.concat(manifest).to_csv(OUT/'sample_manifest.csv',index=False); print(f'Validated {len(align)} CpGs; EUR train={len(eur["train"])}, AFR train={len(afr["train"])}; test EUR={len(eur["test"])}, AFR={len(afr["test"])}',flush=True)
    if args.preflight:return
    summarize(); made=0
    for afr_n in COUNTS:
        fixed=None; reps=ENDPOINT_ITERATIONS if afr_n==1650 else ITERATIONS
        for it in range(reps):
            stem=f'afr{afr_n:04d}_iter{it+1:02d}'; cp=OUT/'checkpoints'/(stem+'.json')
            if cp.exists(): fixed=json.loads(cp.read_text())['lambda']; continue
            e,a=draws(eur,afr,it); e=np.sort(e[:EUR_TOTAL-afr_n]); a=np.sort(a[:afr_n]); t0=time.time(); X=np.empty((EUR_TOTAL,len(align)),order='F');
            for lo in range(0,len(align),MATRIX_BLOCK):
                hi=min(lo+MATRIX_BLOCK,len(align)); X[:len(e),lo:hi]=eur['X'][lo:hi][:,e].T
                if afr_n: X[len(e):,lo:hi]=afr['X'][align[lo:hi]][:,a].T
            y=np.r_[eur['meta'].age_raw.iloc[e],afr['meta'].age_raw.iloc[a]]; yt=np.where(y<20,np.log((y+1)/21),(y-20)/21); kw=dict(alpha=.5,standardize=True,fit_intercept=True,random_state=20260924,n_jobs=1,max_iter=100000,tol=1e-7)
            tc=time.time(); model=ElasticNet(n_splits=3,**kw).fit(X,yt) if fixed is None else ElasticNet(n_splits=0,lambda_path=np.array([fixed]),**kw).fit(X,yt); fitsec=time.time()-tc
            if fixed is None: fixed=float(model.lambda_best_[0]); coef=np.asarray(model.coef_).reshape(-1); intercept=float(np.asarray(model.intercept_).reshape(-1)[0])
            else: coef=model.coef_path_[:,0]; intercept=float(model.intercept_path_[0])
            mask=np.flatnonzero(coef); weights=coef[mask]; del X,model; gc.collect(); rows=[]; predsec=0; 
            for name,data,idx in [('EUR_Test',eur,mask),('AFR_Test',afr,align[mask])]:
                ps=time.time(); pred_t=data['X'][idx][:,data['test']].T@weights+intercept; pred=np.where(pred_t<=0,21*np.exp(pred_t)-1,21*pred_t+20); actual=data['meta'].age_raw.iloc[data['test']].to_numpy(); predsec+=time.time()-ps; rows.append(dict(AFR_N=afr_n,EUR_N=EUR_TOTAL-afr_n,Total_N=EUR_TOTAL,Iteration=it+1,Test_Dataset=name,MAE=float(np.mean(abs(pred-actual))),MedAE=float(np.median(abs(pred-actual))),Pearson_R=float(np.corrcoef(pred,actual)[0,1]),Num_CpGs=len(mask)))
            pd.DataFrame(dict(AFR_N=afr_n,EUR_N=EUR_TOTAL-afr_n,Iteration=it+1,cpg=np.r_[['(Intercept)'],eur['names'][mask]],coefficient=np.r_[intercept,weights])).to_csv(OUT/'checkpoints'/(stem+'.csv'),index=False); atomic(cp,{'lambda':fixed,'metrics':rows,'timing':dict(total=time.time()-t0,fit=fitsec,prediction=predsec,matrix=time.time()-t0-fitsec-predsec),'provenance':'fixed-N runner'})
            made+=1; print(f'Completed {stem} ({made} new): {rows}',flush=True)
            write_progress()
            if made % args.summary_every == 0 or afr_n == 1650:
                summarize()
            if args.max_new_models and made>=args.max_new_models:return
    summarize(); print('All fixed-size models completed.',flush=True)
if __name__=='__main__': main()
