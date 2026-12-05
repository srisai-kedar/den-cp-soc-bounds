"""What the envelope adds over per-group split conformal (Amendment 12, exploratory unless stated).
A) v1 vs SCP with v1's groups (T band x start) on its two confirmatory cells (single-profile folds of the v1 plan).
B) v2 vs SCP with v2's groups (T band x start x SOC3) on all eight groups, LOPO; Holm over the eight groups.
C) v2 on the guard-confirmatory cells INR and 30T (pre-specified comparator, test not pre-registered) against the
   baselines of the v2 tests; Holm over baselines within each cell, as in Table II.
Unit of inference: per-segment mean Winkler score (mean over runs/time within segment and fold, then over folds).
Relative change = mean(base - prop) / mean(base) over segments, the estimator of Table II."""
import sys, os, numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(__file__))
from stats import unit_table, signflip, holm

def rel_test(U, base, prop):
    d = (U[base] - U[prop]).dropna()
    return dict(n=len(d), rel=d.mean() / U[base].loc[d.index].mean(), wins=(d > 0).mean(),
                median_rel=((U[base] - U[prop]) / U[base]).loc[d.index].median(), p=signflip(d.values, 100_000))

rows = []
for k in ['um', 'hg2']:
    U = unit_table(f'results/points_confirm_{k}.parquet')
    for b in ['SCP', 'SCP-Mondrian(T,start)']:
        rows.append(dict(part='A', group=k, prop='DEN-CP v1', base=b, **rel_test(U, b, 'DEN-CP')))
A = pd.DataFrame(rows)
A.loc[A.base == 'SCP-Mondrian(T,start)', 'p_holm'] = holm(A[A.base == 'SCP-Mondrian(T,start)'].p.values)

SRC = {'a123': ('results/points_v2dev_a123_lopo.parquet', 'V2b: DEN x Mondrian(T,start,SOC3)'),
       'um': ('results/points_v2dev_um_lopo.parquet', 'V2b: DEN x Mondrian(T,start,SOC3)'),
       'hg2': ('results/points_v2dev_hg2_lopo.parquet', 'V2b: DEN x Mondrian(T,start,SOC3)'),
       'a26': ('results/points_confirm2_a26.parquet', 'DEN-CP v2'), 'st': ('results/points_confirm2_st.parquet', 'DEN-CP v2'),
       'pa': ('results/points_confirm2_pa.parquet', 'DEN-CP v2'), 'inr': ('results/points_confirm3_inr.parquet', 'DEN-CP v2'),
       's30': ('results/points_confirm3_s30.parquet', 'DEN-CP v2')}
GO = 'SCP x Mondrian(T,start,SOC3)'
rows, C = [], []
for k, (f, v2) in SRC.items():
    U = unit_table(f)
    rows.append(dict(part='B', group=k, prop='DEN-CP v2', base=GO, **rel_test(U, GO, v2)))
    if k in ('inr', 's30'):
        r = pd.DataFrame([dict(part='C', group=k, prop='DEN-CP v2', base=b, **rel_test(U, b, v2))
                          for b in ['SCP', 'Mondrian-SOC', GO, 'EKF', 'CQR']])
        r['p_holm'] = holm(r.p.values); C.append(r)
B = pd.DataFrame(rows); B['p_holm'] = holm(B.p.values)
R = pd.concat([A, B] + C, ignore_index=True)
R.to_csv('results/envelope_isolation.csv', index=False)
pd.set_option('display.width', 200)
print(R.round(4).to_string())
