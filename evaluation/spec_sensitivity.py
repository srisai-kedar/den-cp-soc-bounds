"""Misspecified envelope spec (x0.5, x2 vs the injected-fault bounds) for DEN-CP v2 on all eight groups (LOPO)."""
import sys, os, gc, numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(__file__))
import methods as M
from evaluate import load_frame, winkler
from evaluate_sa import RUNS, lopo
C = {'SCP': M.scp, 'DEN-CP v2 (spec x1)': lambda c, t: M.v2_den(c, t, soc_bins=M.SOC3),
     'DEN-CP v2 (spec x0.5)': lambda c, t: M.v2_den(c, t, soc_bins=M.SOC3, zcol='z_half'),
     'DEN-CP v2 (spec x2)': lambda c, t: M.v2_den(c, t, soc_bins=M.SOC3, zcol='z_double')}
rows = []
for key in ['a123', 'um', 'hg2', 'a26', 'st', 'pa', 'inr', 's30']:
    df = load_frame(RUNS[key]); parts = []
    for fold, cal, te in lopo(key, df):
        for n, f in C.items():
            l, u = f(cal, te); y = te.s_true.values
            parts.append(pd.DataFrame(dict(m=n, temp=te.temp.values, fam=te.family.values, s=y, cover=(y >= l) & (y <= u), w=winkler(l, u, y), width=u - l)))
    d = pd.concat(parts)
    for n, x in d.groupby('m'):
        tb = np.where(x.temp <= 0, 'cold', np.where(x.temp >= 40, 'hot', 'mild'))
        g = [x.cover.groupby(tb).mean(), x.cover.groupby(pd.cut(x.s, [-1, .1, .3, .7, .9, 2]), observed=True).mean(), x.cover.groupby(x.fam).mean()]
        worst = min(v.min() for v in g)
        rows.append(dict(set=key, method=n, cov=100 * x.cover.mean(), worst=100 * worst, wink=100 * x.w.mean(), width=100 * x.width.mean(),
                         valid=(x.cover.mean() >= .88) and (worst >= .80)))
    print(key, flush=True); del df, d, parts; gc.collect()
R = pd.DataFrame(rows); R.to_csv('results/spec_sensitivity.csv', index=False)
pd.set_option('display.width', 220)
print(R.pivot(index='method', columns='set', values=['cov', 'wink']).round(1).to_string())
print(R.groupby('method').valid.sum())
