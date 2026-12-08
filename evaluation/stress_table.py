"""Table III: fault-form stress test summary (from results/stress_all.csv, Amendment 12). Since draft v7 also the mean
width and mean interval score at 2x offset, each averaged over the eight groups with equal weight (% SOC)."""
import pandas as pd
X = pd.read_csv('results/stress_all.csv')
# post-hoc exploratory controls (r5_cqr_controls.py): CQR and guarded CQR, same protocol and summarize()
R = pd.read_csv('results/r5_cqr_all.csv'); X = pd.concat([X, R[R.method.isin(['CQR', 'CQR-G'])]], ignore_index=True)
pv = X.pivot_table(index=['method', 'set'], columns='scenario', values='cov')
W2 = X[X.scenario == 'off2x'].groupby('method')[['width', 'wink']].mean()
vc = X.groupby(['method', 'scenario']).valid.sum().unstack('scenario')
ROWS = [('EKF', r'EKF $\pm1.645\sqrt{P}$'), ('CQR', 'CQR$^{*}$'), ('SCP', 'SCP'), ('Mondrian-SOC', 'Mondrian-SOC'), ('SCP, DEN-CP groups', 'Group-SCP'),
        ('DEN-CP v2', r'\textbf{DEN-CP v2}'), ('DEN-CP-G', 'DEN-CP-G'), ('CQR-G', 'CQR-G$^{*}$')]
out, rows = [], []
for m, lab in ROWS:
    p = pv.loc[m]; dd = (p.drift - p.nominal).abs().max(); d2 = (p.nominal - p.off2x).max()
    rows.append(dict(method=m, valid_nom=vc.loc[m, 'nominal'], valid_drift=vc.loc[m, 'drift'], valid_2x=vc.loc[m, 'off2x'],
                     max_abs_dcov_drift=dd, max_drop_2x=d2, min_cov_2x=p.off2x.min(),
                     width_2x=W2.loc[m, 'width'], wink_2x=W2.loc[m, 'wink']))
    out.append(f"{lab} & {vc.loc[m,'nominal']} / {vc.loc[m,'drift']} / {vc.loc[m,'off2x']} & {dd:.1f} & {d2:.1f} & {p.off2x.min():.1f} & {W2.loc[m,'width']:.1f} & {W2.loc[m,'wink']:.1f} \\\\")
pd.DataFrame(rows).to_csv('results/stress_table.csv', index=False)
open('paper/table_stress.tex', 'w').write('\n'.join(out) + '\n'); print('\n'.join(out))
