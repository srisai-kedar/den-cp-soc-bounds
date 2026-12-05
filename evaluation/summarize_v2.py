"""Memory-light v2 development summary: one (dataset, method) slice at a time."""
import sys, os, gc, numpy as np, pandas as pd, pyarrow.parquet as pq, pyarrow.dataset as ds
sys.path.insert(0, os.path.dirname(__file__))
from stats import signflip
pd.set_option('display.width', 250)
rows, units = [], {}
SUF = sys.argv[1] if len(sys.argv) > 1 else ''
for k in ['a123', 'um', 'hg2']:
    D = ds.dataset(f'results/points_v2dev_{k}{SUF}.parquet')
    meths = pq.read_table(f'results/points_v2dev_{k}{SUF}.parquet', columns=['method']).column(0).unique().to_pylist()
    U = {}
    for m in meths:
        d = D.to_table(filter=ds.field('method') == m, columns=['temp', 's_true', 'family', 'cover', 'width', 'wink', 'seg', 'fold']).to_pandas()
        tb = np.where(d.temp <= 0, 'cold', np.where(d.temp >= 40, 'hot', 'mild'))
        sreg = pd.cut(d.s_true, [-1, .1, .3, .7, .9, 2])
        g = [d.cover.groupby(tb).mean(), d.cover.groupby(sreg, observed=True).mean(), d.cover.groupby(d.family).mean()]
        rows.append(dict(set=k, method=m, cov=d.cover.mean(), worst=min(x.min() for x in g),
                         low=d.cover[d.s_true < .3].mean(), width=d.width.mean(), wink=d.wink.mean()))
        U[m] = d.groupby(['seg', 'fold']).wink.mean().groupby('seg').mean()
        del d; gc.collect()
    units[k] = pd.DataFrame(U)
R = pd.DataFrame(rows).set_index(['method', 'set']).unstack('set')
print((R * 100).round(1).to_string()); print()
for k, U in units.items():
    for c in [x for x in U.columns if x.startswith('V2')]:
        for b in [x for x in ['Mondrian-SOC', 'SCP x Mondrian(T,start,SOC5)', 'SCP x Mondrian(T,start,SOC3)', 'DEN-CP v1', 'SCP', 'CQR'] if x in U]:
            d = U[b] - U[c]
            print(k, c[:3], 'vs', f'{b:30s}', f'rel {d.mean()/U[b].mean()*100:+6.1f}%  wins {(d>0).mean():.2f}  p {signflip(d.values, 20000):.4f}')
pd.concat(units, names=['set']).to_csv(f'results/v2dev_units{SUF}.csv'); R.to_csv(f'results/v2dev_summary{SUF}.csv')
