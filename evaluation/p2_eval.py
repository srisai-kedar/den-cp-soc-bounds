"""Phase-2 evaluator: applies the existing methods plus the new baselines and their guards to one
group under LOPO folds; writes per-method coverage/width/Winkler to results/p2_<key>.csv.

Development run only; nothing here is pre-registered. Numbers on groups already seen in earlier
rounds are not evidence of a new claim.
"""
from __future__ import annotations
import sys, os, gc, time
import numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(__file__))
sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', 'src'))
import methods as M
from evaluate import load_frame, winkler
from evaluate_sa import RUNS, lopo
from stress_eval import summarize
import new_baselines as NB

ROOT = os.path.join(os.path.dirname(__file__), '..')

# All methods in one table. Each value is a callable (cal, te) -> (l, u).
EXISTING = {
    'EKF': M.ekf_gauss,
    'SCP': M.scp,
    'Group-SCP': lambda c, t: M.scp_temp(c, t),
    'Mondrian-SOC': M.mondrian_soc,
    'DEN-CP v2 (SOC3)': lambda c, t: M.v2_den(c, t, soc_bins=M.SOC3),
    'DEN-CP-G': None,                                           # set below (needs guard wrapper)
}
NEW = {
    'iEKF':  NB.iekf,
    'cKF':   NB.ckf,
    'ACI':   NB.aci,
    'AgACI': NB.agaci,
    'CPID':  NB.cpid,
    'IntObs': NB.interval_observer,
}


def _guard_pair(base_fn, base_name):
    """Wrap any base method with the generic guard."""
    g = NB.guard(base_fn)
    return (f'G({base_name})', g)


def main(key: str, out: str | None = None, limit_folds: int | None = None):
    paths = [os.path.join(ROOT, p) for p in RUNS[key]]
    df = load_frame(paths)
    print(f'[{key}] frame {df.shape}, segments {df.seg.nunique()}, folds expected 4')

    # Build full method table.
    # DEN-CP-G in the paper = union of DEN-CP v2 (SOC3) with SCP.
    EXISTING['DEN-CP-G'] = NB.guard(lambda c, t, alpha=0.1: M.v2_den(c, t, soc_bins=M.SOC3))
    methods = dict(EXISTING)
    methods.update(NEW)
    for name, fn in list(NEW.items()):
        gname, gfn = _guard_pair(fn, name)
        methods[gname] = gfn

    t0 = time.time()
    rows = []
    folds = list(lopo(key, df))
    if limit_folds:
        folds = folds[:limit_folds]
    for i, (fold, cal, te) in enumerate(folds):
        tf = time.time()
        print(f'  fold {i+1}/{len(folds)}: cal {len(cal):,}, te {len(te):,}')
        for name, fn in methods.items():
            try:
                l, u = fn(cal, te)
            except Exception as e:
                print(f'    {name}: {type(e).__name__}: {e}'); continue
            y = te.s_true.values
            cov = (y >= l) & (y <= u)
            rows.append(pd.DataFrame(dict(
                method=name, fold=i, seg=te.seg.values, temp=te.temp.values,
                fam=te.family.values, s=y, cover=cov, w=winkler(l, u, y), width=u - l,
            )))
        print(f'  fold {i+1} done in {time.time()-tf:.1f}s')
        gc.collect()
    d = pd.concat(rows, ignore_index=True)
    # Summaries per method
    summ = []
    for name, g in d.groupby('method'):
        s = summarize(g); s['method'] = name; summ.append(s)
    S = pd.DataFrame(summ).set_index('method').sort_values('wink')
    S['valid'] = S['valid'].astype(bool)
    print(f'[{key}] {time.time()-t0:.1f}s total')
    print(S.round(2).to_string())
    out = out or os.path.join(ROOT, 'results', f'p2_{key}.csv')
    S.to_csv(out)
    print(f'[{key}] summary -> {out}')
    # Also persist raw points, light columns only
    d[['method','fold','seg','temp','fam','cover','w','width']].to_parquet(
        os.path.join(ROOT, 'results', f'p2_points_{key}.parquet'), index=False)
    return S


if __name__ == '__main__':
    key = sys.argv[1]
    lim = int(sys.argv[2]) if len(sys.argv) > 2 else None
    main(key, limit_folds=lim)
