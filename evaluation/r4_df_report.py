"""Round 4 (EXPLORATORY): report for the drive-identified pipeline vs the original runs (nominal scenario)."""
import sys, os, glob, numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(__file__))
from evaluate import load_frame
from evaluate_sa import RUNS, lopo
ROOT = os.path.join(os.path.dirname(__file__), '..')
pd.set_option('display.width', 230)
ORDER = ['EKF', 'SCP', 'Group-SCP', 'DEN-CP v2', 'DEN-CP-G', 'AdaZ', 'ACI-run(Group-SCP)', 'ACI-run(AdaZ)',
         'ACIsub(Group-SCP)', 'ACIsub(AdaZ)', 'G-ACI-run(Group-SCP)', 'G-ACI-run(AdaZ)', 'G-ACIsub(Group-SCP)', 'G-ACIsub(AdaZ)']
GROUPS = ['a123', 'a26', 'hg2', 'inr', 'pa', 's30', 'st', 'um']

# estimator error, original vs drive-fit
est_new = pd.concat(pd.read_csv(f) for f in glob.glob(f'{ROOT}/results/r4_df_estimator_*.csv'))
f = f'{ROOT}/results/r4_df_estimator_original.csv'
if not os.path.exists(f):
    rows = []
    for k in GROUPS:
        for p, cal, te in lopo(k, load_frame([f'{ROOT}/{x}' for x in RUNS[k]])):
            e = te.s_hat - te.s_true; rows.append(dict(set=k, fold=str(p), rmse=float(np.sqrt((e ** 2).mean()))))
    pd.DataFrame(rows).to_csv(f, index=False)
est_old = pd.read_csv(f)
E = pd.DataFrame({'original': est_old.groupby('set').rmse.mean(), 'drive-fit': est_new.groupby('set').rmse.mean()}) * 100
print('Estimator RMSE on test runs, mean over folds (SOC %). a123, a26 unchanged by design')
print(E.round(2).T.to_string())

R = pd.concat(pd.read_csv(f) for f in glob.glob(f'{ROOT}/results/r4_df_eval_[a-z0-9]*.csv') if 'units' not in f)
U = pd.concat(pd.read_csv(f) for f in glob.glob(f'{ROOT}/results/r4_df_eval_units_*.csv'))
old = pd.concat([pd.read_csv(f) for f in glob.glob(f'{ROOT}/results/r4_p2_[a-z0-9]*.csv') if 'units' not in f and 'picks' not in f] +
                [pd.read_csv(f) for f in glob.glob(f'{ROOT}/results/r4_p2b_[a-z0-9]*.csv') if 'units' not in f])
old = old[old.scenario == 'nominal'].drop_duplicates(['set', 'method'])
print('\nValidity count over 8 groups (nominal): original pipeline -> drive-fit pipeline')
v = pd.DataFrame({'original': old.groupby('method').valid.sum(), 'drive-fit': R.groupby('method').valid.sum()})
print(v.reindex(ORDER).fillna(-1).astype(int).to_string())
t = R.pivot(index='method', columns='set', values='cov').round(1).astype(str) + '/' + \
    R.pivot(index='method', columns='set', values='worst').round(0).astype(int).astype(str)
print('\nCoverage / worst group, drive-fit pipeline'); print(t.reindex(ORDER).to_string())
u = U.pivot_table(index=['set', 'seg', 'fold'], columns='m', values='w').groupby(level=[0, 1]).mean()
for ref in ['Group-SCP', 'DEN-CP-G']:
    rows = {m: (u[ref] - u[m]).groupby(level=0).mean() / u[ref].groupby(level=0).mean() for m in ORDER if m != ref}
    t = 100 * pd.DataFrame(rows).T; t['mean'] = t.mean(axis=1); t['n_worse_5pct'] = (t.drop(columns='mean') < -5).sum(axis=1)
    print(f'\nWinkler gain (%) vs {ref}, drive-fit pipeline (positive = better)'); print(t.round(1).to_string())
W = R.pivot(index='method', columns='set', values='width')
print('\nMean width (% SOC), drive-fit pipeline'); print(W.reindex(ORDER).round(1).to_string())
