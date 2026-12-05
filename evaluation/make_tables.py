"""LaTeX tables straight from result files (every number traceable to results/*.parquet)."""
import sys, os, numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(__file__))
from summarize import summarize
from stats import unit_table, compare
R = 'results'
SETS = [('A123 (dev.)', f'{R}/points_main.parquet'), ('UM LFP (conf.)', f'{R}/points_confirm_um.parquet'),
        ('LG HG2 (conf.)', f'{R}/points_confirm_hg2.parquet')]
ORDER = ['EKF-3s', 'SCP', 'SCP-sqrtP', 'Mondrian-SOC', 'CQR', 'DE-GRU', 'DE-GRU+CP', 'SCP-Mondrian(T,start)', 'DEN-CP']
NAME = {'EKF-3s': r'EKF $\pm1.645\sqrt{P}$', 'SCP': 'SCP', 'SCP-sqrtP': r'SCP-$\sqrt{P}$', 'Mondrian-SOC': 'Mondrian-SOC',
        'CQR': 'CQR', 'DE-GRU': 'DE-GRU', 'DE-GRU+CP': 'DE-GRU+CP', 'SCP-Mondrian(T,start)': r'SCP-Mondrian($T$,start)',
        'DEN-CP': r'\textbf{DEN-CP (ours)}'}
os.makedirs('tables', exist_ok=True)

# ---- Table I: validity and efficiency
S = {n: summarize(p) for n, p in SETS}
lines = [r'\begin{tabular}{l' + 'rrr' * 3 + '}', r'\toprule',
         ' & ' + ' & '.join(rf'\multicolumn{{3}}{{c}}{{{n}}}' for n, _ in SETS) + r' \\',
         ' '.join(rf'\cmidrule(lr){{{2+3*i}-{4+3*i}}}' for i in range(3)),
         'Method' + r' & Cov. & Worst & W.S.' * 3 + r' \\', r'\midrule']
for m in ORDER:
    cells = []
    for n, _ in SETS:
        s = S[n].loc[m]
        cells += [f'{100*s["cov"]:.1f}', f'{100*s["worst"]:.1f}', f'{100*s["wink"]:.1f}']
    lines.append(NAME[m] + ' & ' + ' & '.join(cells) + r' \\')
lines += [r'\bottomrule', r'\end{tabular}']
open('tables/table1_main.tex', 'w').write('\n'.join(lines))

# ---- Table II: paired tests vs each baseline (positive = DEN-CP better)
lines = [r'\begin{tabular}{l' + 'rr' * 3 + '}', r'\toprule',
         ' & ' + ' & '.join(rf'\multicolumn{{2}}{{c}}{{{n}}}' for n, _ in SETS) + r' \\',
         ' '.join(rf'\cmidrule(lr){{{2+2*i}-{3+2*i}}}' for i in range(3)),
         r'Baseline' + r' & $\Delta$W.S. & $p_{\mathrm{Holm}}$' * 3 + r' \\', r'\midrule']
C = {}
for n, p in SETS:
    U = unit_table(p)
    C[n] = compare(U, [c for c in ORDER if c != 'DEN-CP' and c in U.columns]).set_index('baseline')
for m in ORDER[:-1]:
    cells = []
    for n, _ in SETS:
        c = C[n].loc[m]
        pv = c.p_holm
        cells += [f'{100*c.rel:+.0f}\\%', ('$<$0.001' if pv < 0.001 else f'{pv:.3f}')]
    lines.append(NAME[m] + ' & ' + ' & '.join(cells) + r' \\')
lines += [r'\bottomrule', r'\end{tabular}']
open('tables/table2_tests.tex', 'w').write('\n'.join(lines))
pd.concat(C, names=['set']).to_csv('tables/table2_tests.csv')
pd.concat(S, names=['set']).to_csv('tables/table1_main.csv')
print(open('tables/table1_main.tex').read())
print(open('tables/table2_tests.tex').read())
