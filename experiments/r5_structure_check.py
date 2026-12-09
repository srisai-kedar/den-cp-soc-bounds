"""Round 5 structure-only check of the CALB loader (allowed before Part B by Part A section 3): record counts,
durations, capacities, discharged fraction, pseudo-OCV range. No estimator, envelope or interval is run.
Output: results/r5_structure_calb.csv and a printed summary."""
import sys, os, numpy as np, pandas as pd
ROOT = os.path.join(os.path.dirname(__file__), '..')
sys.path.insert(0, os.path.join(ROOT, 'src'))
import data_r5 as D

rows = []
for T in D.CALB_T:
    for c in D.cells(T):
        Q = D.capacity(c, T); ch = D.calb_characterisation(c, T)
        for p in D.CALB_PROFILES:
            f = f'{D._dir(T, "DV_" + p)}/{c}.mat'
            if not os.path.exists(f):
                rows.append(dict(T=T, cell=c, profile=p, present=False)); continue
            t, I, V, Tc = D._load(f)
            dis = -np.sum(I * np.diff(t, prepend=t[0])) / 3600
            rows.append(dict(T=T, cell=c, profile=p, present=True, hours=(t[-1] - t[0]) / 3600, Q=Q, dis_frac=dis / Q,
                             kept=dis >= D.MIN_DISCHARGE_FRAC * Q, V0=V[0], Vend=V[-1], ocv_lo=ch['ocv'][0], ocv_hi=ch['ocv'][-1]))
d = pd.DataFrame(rows); d.to_csv(f'{ROOT}/results/r5_structure_calb.csv', index=False)
print(d.groupby(['T', 'profile']).agg(present=('present', 'sum'), kept=('kept', 'sum'), hours=('hours', 'mean'),
                                       dis_frac_min=('dis_frac', 'min'), dis_frac_max=('dis_frac', 'max')).round(2).to_string())
print(d.groupby('T').Q.describe().round(2).to_string())
s = D.calb_segments(); print('segments kept:', len(s))
