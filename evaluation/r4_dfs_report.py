"""Round 4 (EXPLORATORY): stress-test report, drive-identified pipeline (nominal rows from r4_df_eval)."""
import glob, os, pandas as pd
ROOT = os.path.join(os.path.dirname(__file__), '..')
pd.set_option('display.width', 230)
ORDER = ['SCP', 'Group-SCP', 'DEN-CP v2', 'DEN-CP-G', 'AdaZ', 'ACI-run(Group-SCP)', 'ACI-run(AdaZ)', 'ACIsub(Group-SCP)',
         'ACIsub(AdaZ)', 'G-ACI-run(Group-SCP)', 'G-ACI-run(AdaZ)', 'G-ACIsub(Group-SCP)', 'G-ACIsub(AdaZ)']
N = pd.concat(pd.read_csv(f) for f in glob.glob(f'{ROOT}/results/r4_df_eval_[a-z0-9]*.csv') if 'units' not in f); N['scenario'] = 'nominal'
S = pd.concat(pd.read_csv(f) for f in glob.glob(f'{ROOT}/results/r4_dfs_eval_[a-z0-9]*.csv') if 'units' not in f)
R = pd.concat([N, S])
print('Validity count over 8 groups, drive-fit pipeline (nominal / drift / off2x)')
print(R.groupby(['method', 'scenario']).valid.sum().unstack()[['nominal', 'drift', 'off2x']].reindex(ORDER).to_string())
x = R[R.scenario == 'off2x']
t = x.pivot(index='method', columns='set', values='cov').round(1).astype(str) + '/' + \
    x.pivot(index='method', columns='set', values='worst').round(0).astype(int).astype(str)
print('\nCoverage / worst group at 2x offset'); print(t.reindex(ORDER).to_string())
U = pd.concat(pd.read_csv(f) for f in glob.glob(f'{ROOT}/results/r4_dfs_eval_units_*.csv'))
for sc in ['drift', 'off2x']:
    u = U[U.scenario == sc].pivot_table(index=['set', 'seg', 'fold'], columns='m', values='w').groupby(level=[0, 1]).mean()
    rows = {m: (u['DEN-CP-G'] - u[m]).groupby(level=0).mean() / u['DEN-CP-G'].groupby(level=0).mean() for m in ORDER if m != 'DEN-CP-G'}
    t = 100 * pd.DataFrame(rows).T; t['mean'] = t.mean(axis=1); t['n_worse_5pct'] = (t.drop(columns='mean') < -5).sum(axis=1)
    print(f'\nWinkler gain (%) vs the guard, {sc}'); print(t.round(1).to_string())
