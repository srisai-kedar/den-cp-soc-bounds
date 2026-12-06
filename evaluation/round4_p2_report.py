"""Round 4 Phase 2 report: validity counts per scenario, Winkler gains vs Group-SCP per group (nominal),
fold-level scale picks. EXPLORATORY."""
import glob, os, numpy as np, pandas as pd
ROOT = os.path.join(os.path.dirname(__file__), '..')
pd.set_option('display.width', 220)
R = pd.concat(pd.read_csv(f) for f in sorted(glob.glob(f'{ROOT}/results/r4_p2_[a-z0-9]*.csv'))
              if 'units' not in f and 'picks' not in f)
U = pd.concat(pd.read_csv(f) for f in sorted(glob.glob(f'{ROOT}/results/r4_p2_units_*.csv')))
K = pd.concat(pd.read_csv(f) for f in sorted(glob.glob(f'{ROOT}/results/r4_p2_picks_*.csv')))
ORDER = ['SCP', 'Group-SCP', 'DEN-CP v2', 'DEN-CP-G', 'AdaZ', 'ACI-run(Group-SCP)', 'ACI-run(AdaZ)']

print('Validity count (coverage >= 88% and worst group >= 80%), groups:', R.set.nunique())
print(R.groupby(['method', 'scenario']).valid.sum().unstack()[['nominal', 'drift', 'off2x']].loc[ORDER].to_string())
for sc in ['nominal', 'drift', 'off2x']:
    print(f'\nCoverage / worst-group, {sc}')
    x = R[R.scenario == sc]
    t = x.pivot(index='method', columns='set', values='cov').round(1).astype(str) + '/' + \
        x.pivot(index='method', columns='set', values='worst').round(0).astype(int).astype(str)
    print(t.loc[ORDER].to_string())
for sc in ['nominal', 'off2x']:
    u = U[U.scenario == sc].pivot_table(index=['set', 'seg', 'fold'], columns='m', values='w').groupby(level=[0, 1]).mean()
    rows = {}
    for m in ORDER:
        if m == 'Group-SCP':
            continue
        g = ((u['Group-SCP'] - u[m]).groupby(level=0).mean() / u['Group-SCP'].groupby(level=0).mean())
        rows[m] = g
    t = 100 * pd.DataFrame(rows).T
    t['mean'] = t.mean(axis=1); t['n_worse_5pct'] = (t.drop(columns='mean') < -5).sum(axis=1)
    print(f'\nWinkler gain vs Group-SCP (%), {sc} (positive = better)')
    print(t.round(1).to_string())
print('\nScale picks (nominal)')
print(K[K.scenario == 'nominal'].groupby('set').pick.agg(lambda s: ', '.join(s)).to_string())
