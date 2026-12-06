"""Kalman-bound rows of Table I on LG HG2 (Amendment 12) and Samsung 30T (Amendment 16) restricted to the records of the LOPO folds (Amendment 12).
The Kalman bounds need no calibration and were scored on all 60 HG2 test records; the conformal rows use the 24
records of the leave-one-profile-out profiles. This rescoring puts all rows of the HG2 column on the same records."""
import sys, os, pickle, numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(__file__))
from evaluate import load_frame
from evaluate_v2 import PROFILES

SETS = {'hg2': ('results/confirm_runs_hg2.pkl', PROFILES['hg2']),
        's30': ('results/confirm3_runs_s30.pkl', ['UDDS', 'HWFET', 'LA92', 'US06'])}   # LOPO test profiles (evaluate_sa.lopo)
rows = []
for KEY, (src, profs) in SETS.items():
    f = load_frame([src]); f = f[(f.run_idx % 2 == 1) & f.profile.isin(profs)]
    def score(name, a, P):
        y = f.s_true.values; w = 1.6448536 * np.sqrt(P); l = np.clip(a - w, 0, 1); u = np.clip(a + w, 0, 1)
        cov = (y >= l) & (y <= u); wink = (u - l) + 20 * np.maximum(l - y, 0) + 20 * np.maximum(y - u, 0)
        tb = np.where(f.temp <= 0, 'cold', np.where(f.temp >= 40, 'hot', 'mild')); c = pd.Series(cov)
        worst = min(c.groupby(tb).mean().min(), c.groupby(pd.cut(y, [-1, .1, .3, .7, .9, 2]), observed=True).mean().min(), c.groupby(f.family.values).mean().min())
        rows.append(dict(cell=KEY, method=name, n_seg=f.seg.nunique(), cov=cov.mean(), worst=worst, width=(u - l).mean(), wink=wink.mean()))
    score('EKF', f.s_hat.values, f.P.values)
    for pre, name in [('aekf', 'Sage-Husa AEKF'), ('baekft', 'Bias-augmented EKF')]:
        A = {(a['seg'], a['run']): a for a in pickle.load(open(f'results/{pre}_runs_{KEY}.pkl', 'rb'))}
        ah = np.empty(len(f)); aP = np.empty(len(f))
        for (seg, run), idx in f.groupby(['seg', 'run'], sort=False).indices.items():
            a = A[(seg, run)]; assert len(a['a_hat']) == len(idx) and np.allclose(a['s_true'], f.s_true.values[idx])
            ah[idx], aP[idx] = a['a_hat'], a['a_P']
        score(name, ah, aP)


R = pd.DataFrame(rows); R.to_csv('results/kalman_hg2_lopo.csv', index=False); print(R.round(4).to_string())
