import sys, os, pandas as pd
sys.path.insert(0, os.path.dirname(__file__))
from summarize import summarize
S = pd.concat([summarize('results/points_main.parquet').loc[['DEN-CP']], summarize('results/points_ablation.parquet')])
rows = [('DEN-CP (full)', 'DEN-CP'), ('scalar model error (no SOC map)', 'scalar model-error (no SOC map)'),
        ('no model-error term', 'z w/o model-error term'), ('no gain contraction (open loop)', 'z w/o gain contraction'),
        ('Mondrian on $T$ only (no start type)', 'DEN-CP Mondrian(T) only'), ('no Mondrian', 'DEN-CP w/o temp-Mondrian'),
        ('sensor spec $\\times0.5$', 'spec x0.5'), ('sensor spec $\\times2$', 'spec x2'),
        ('$c_0=0.0025$', 'c0=0.0025'), ('$c_0=0.01$', 'c0=0.01')]
L = [r'\begin{tabular}{lrrrr}', r'\toprule', r'Variant & Cov. & Worst & Width & W.S. \\', r'\midrule']
for lab, k in rows:
    s = S.loc[k]; L.append(f'{lab} & {100*s["cov"]:.1f} & {100*s["worst"]:.1f} & {100*s["width"]:.1f} & {100*s["wink"]:.1f} \\\\')
L += [r'\bottomrule', r'\end{tabular}']
open('tables/table3_ablation.tex', 'w').write('\n'.join(L)); S.to_csv('tables/table3_ablation.csv'); print('\n'.join(L))
