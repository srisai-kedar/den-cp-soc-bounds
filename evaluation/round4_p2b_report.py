"""Round 4 Phase 2b report (EXPLORATORY)."""
import glob, os, pandas as pd
ROOT = os.path.join(os.path.dirname(__file__), '..')
pd.set_option('display.width', 230)
R = pd.concat(pd.read_csv(f) for f in sorted(glob.glob(f'{ROOT}/results/r4_p2b_[a-z0-9]*.csv')) if 'units' not in f)
U = pd.concat(pd.read_csv(f) for f in sorted(glob.glob(f'{ROOT}/results/r4_p2b_units_*.csv')))
ORDER = ['SCP', 'Group-SCP', 'DEN-CP-G', 'ACI-run(Group-SCP)', 'ACI-run(AdaZ)', 'ACIsub(Group-SCP)', 'ACIsub(AdaZ)',
         'G-ACI-run(Group-SCP)', 'G-ACI-run(AdaZ)', 'G-ACIsub(Group-SCP)', 'G-ACIsub(AdaZ)']
print('Validity count, groups:', R.set.nunique())
print(R.groupby(['method', 'scenario']).valid.sum().unstack()[['nominal', 'drift', 'off2x']].loc[ORDER].to_string())
for sc in ['nominal', 'off2x']:
    x = R[R.scenario == sc]
    t = x.pivot(index='method', columns='set', values='cov').round(1).astype(str) + '/' + \
        x.pivot(index='method', columns='set', values='worst').round(0).astype(int).astype(str)
    print(f'\nCoverage / worst group, {sc}'); print(t.loc[ORDER].to_string())
    u = U[U.scenario == sc].pivot_table(index=['set', 'seg', 'fold'], columns='m', values='w').groupby(level=[0, 1]).mean()
    rows = {}
    for ref in ['Group-SCP', 'DEN-CP-G']:
        for m in ORDER:
            if m == ref: continue
            rows[(ref, m)] = (u[ref] - u[m]).groupby(level=0).mean() / u[ref].groupby(level=0).mean()
    t = 100 * pd.DataFrame(rows).T; t['mean'] = t.mean(axis=1); t['n_worse_5pct'] = (t.drop(columns='mean') < -5).sum(axis=1)
    print(f'\nWinkler gain (%), {sc}, vs reference (positive = better)'); print(t.round(1).to_string())
