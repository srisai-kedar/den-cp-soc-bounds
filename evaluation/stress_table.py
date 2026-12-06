"""Table III of draft v5: fault-form stress test summary (from results/stress_all.csv, Amendment 12)."""
import pandas as pd
X = pd.read_csv('results/stress_all.csv')
pv = X.pivot_table(index=['method', 'set'], columns='scenario', values='cov')
vc = X.groupby(['method', 'scenario']).valid.sum().unstack('scenario')
ROWS = [('EKF', r'EKF $\pm1.645\sqrt{P}$'), ('SCP', 'SCP'), ('Mondrian-SOC', 'Mondrian-SOC'), ('SCP, DEN-CP groups', 'SCP, DEN-CP groups'),
        ('DEN-CP v2', r'\textbf{DEN-CP v2}'), ('DEN-CP-G', 'DEN-CP-G')]
out, rows = [], []
for m, lab in ROWS:
    p = pv.loc[m]; dd = (p.drift - p.nominal).abs().max(); d2 = (p.nominal - p.off2x).max()
    rows.append(dict(method=m, valid_nom=vc.loc[m, 'nominal'], valid_drift=vc.loc[m, 'drift'], valid_2x=vc.loc[m, 'off2x'],
                     max_abs_dcov_drift=dd, max_drop_2x=d2, min_cov_2x=p.off2x.min()))
    out.append(f"{lab} & {vc.loc[m,'nominal']} / {vc.loc[m,'drift']} / {vc.loc[m,'off2x']} & {dd:.1f} & {d2:.1f} & {p.off2x.min():.1f} \\\\")
pd.DataFrame(rows).to_csv('results/stress_table.csv', index=False)
open('paper/table_stress.tex', 'w').write('\n'.join(out) + '\n'); print('\n'.join(out))
