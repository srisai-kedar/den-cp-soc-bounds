"""Pre-registered endpoints for the v2 confirmatory sets."""
import sys, os, gc, numpy as np, pandas as pd, pyarrow.parquet as pq, pyarrow.dataset as ds
sys.path.insert(0, os.path.dirname(__file__))
from stats import signflip, boot_ci, holm
pd.set_option('display.width', 250)
SETS = {'a26': 'A123 26650 LFP', 'st': 'Stanford 49Ah LFP', 'pa': 'Panasonic NCA'}
PROP = 'DEN-CP v2'
rows, U = [], {}
for k in SETS:
    D = ds.dataset(f'results/points_confirm2_{k}.parquet')
    meths = pq.read_table(f'results/points_confirm2_{k}.parquet', columns=['method']).column(0).unique().to_pylist()
    u = {}
    for m in meths:
        d = D.to_table(filter=ds.field('method') == m, columns=['temp', 's_true', 'family', 'cover', 'width', 'wink', 'seg', 'fold']).to_pandas()
        tb = np.where(d.temp <= 0, 'cold', np.where(d.temp >= 40, 'hot', 'mild'))
        g = [d.cover.groupby(tb).mean(), d.cover.groupby(pd.cut(d.s_true, [-1, .1, .3, .7, .9, 2]), observed=True).mean(), d.cover.groupby(d.family).mean()]
        worst = min(x.min() for x in g)
        rows.append(dict(set=k, method=m, cov=d.cover.mean(), worst=worst, low=d.cover[d.s_true < .3].mean(),
                         width=d.width.mean(), wink=d.wink.mean(), valid=(d.cover.mean() >= .88) and (worst >= .80)))
        u[m] = d.groupby(['seg', 'fold']).wink.mean().groupby('seg').mean()
        del d; gc.collect()
    U[k] = pd.DataFrame(u)
R = pd.DataFrame(rows).set_index(['set', 'method'])
print((R.drop(columns='valid') * 100).round(1).join(R.valid).to_string()); print()
UU = pd.concat(U, names=['set'])
T = []
for scope, Ux in list(U.items()) + [('pooled', UU)]:
    base = [c for c in Ux.columns if c != PROP]
    res = []
    for b in base:
        d = (Ux[b] - Ux[PROP]).dropna()
        res.append(dict(scope=scope, baseline=b, n=len(d), rel=d.mean() / Ux[b].mean(), ci_lo=boot_ci(d)[0], ci_hi=boot_ci(d)[1],
                        wins=(d > 0).mean(), p=signflip(d.values, 100_000)))
    r = pd.DataFrame(res); r['p_holm'] = holm(r.p.values); T.append(r)
T = pd.concat(T); print(T.round(4).to_string())
R.to_csv('results/confirm2_summary.csv'); T.to_csv('results/confirm2_tests.csv'); UU.to_csv('results/confirm2_units.csv')
