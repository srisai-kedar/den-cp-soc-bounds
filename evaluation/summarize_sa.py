import sys, os, numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(__file__)); from stats import signflip
rows, units = [], []
for k in ['a123', 'um', 'hg2', 'a26', 'st', 'pa', 'inr', 's30']:
    d = pd.read_parquet(f'results/points_sa_{k}.parquet')
    for m, x in d.groupby('method'):
        tb = np.where(x.temp <= 0, 'cold', np.where(x.temp >= 40, 'hot', 'mild'))
        g = [x.cover.groupby(tb).mean(), x.cover.groupby(pd.cut(x.s, [-1, .1, .3, .7, .9, 2]), observed=True).mean(), x.cover.groupby(x.fam).mean()]
        w = min(v.min() for v in g)
        rows.append(dict(set=k, method=m, cov=x.cover.mean() * 100, worst=w * 100, wink=x.wink.mean() * 100, valid=(x.cover.mean() >= .88) and (w >= .80)))
        u = x.groupby(['seg', 'fold']).wink.mean().groupby('seg').mean().rename('w').reset_index(); u['set'] = k; u['method'] = m; units.append(u)
R = pd.DataFrame(rows); U = pd.concat(units).pivot_table(index=['set', 'seg'], columns='method', values='w')
pd.set_option('display.width', 220)
print(R.pivot(index='method', columns='set', values=['cov', 'worst', 'wink']).round(1).to_string())
print(R.pivot(index='method', columns='set', values='valid').to_string())
for c in ['SA-v2', 'SA-v1', 'DEN-CP v2']:
    d = U['SCP'] - U[c]
    print(c, 'vs SCP pooled: rel %+.1f%% wins %.2f median %+.1f%% p %.4f' % (d.mean() / U['SCP'].mean() * 100, (d > 0).mean(), (d / U['SCP']).median() * 100, signflip(d.values, 50000)),
          '| valid groups', int(R[(R.method == c)].valid.sum()), '/ 8')
R.to_csv('results/sa_dev_summary.csv', index=False); U.to_csv('results/sa_dev_units.csv')
