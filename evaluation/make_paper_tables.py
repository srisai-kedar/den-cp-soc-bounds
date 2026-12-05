"""Table I of the manuscript, generated from results/paper_main_table.csv."""
import pandas as pd
P = pd.read_csv('results/paper_main_table.csv')
CELLS = ['a123', 'um', 'hg2', 'a26', 'st', 'pa']
ROWS = [('EKF', r'EKF $\pm1.645\sqrt{P}$'), ('Sage-Husa AEKF', r'AEKF$^{\ddagger}$'), ('CQR', r'CQR~\cite{romano2019}'), ('SCP', 'SCP'), ('Mondrian-SOC', 'Mondrian-SOC'),
        ('DEN-CP v1', 'DEN-CP v1'), ('DEN-CP v2', r'\textbf{DEN-CP v2}'), ('Guarded v2 (expl.)', r'Guarded v2$^{\dagger}$')]
L = []
for m, lab in ROWS:
    cells = []
    for c in CELLS:
        r = P[(P.cell == c) & (P.method == m)].iloc[0]
        cov = f'{100*r["cov"]:.1f}'
        if round(100 * r['cov'], 1) < 88.0: cov = r'\textit{' + cov + '}'
        cells += [cov, f'{100*r["worst"]:.0f}', f'{100*r["wink"]:.1f}']
    L.append(lab + ' & ' + ' & '.join(cells) + r' \\')
open('paper/table_main_rows.tex', 'w').write('\n'.join(L) + '\n')
print('\n'.join(L))
