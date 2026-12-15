"""EXPLORATORY (post-hoc, reviewer-requested; not pre-registered).
Fair-Kalman controls on all eight groups, same nominal LOPO folds and test runs as Table II / r5_cqr_controls.py:
  EKF        : s_hat +/- 1.645 sqrt(P)                           (check: must reproduce Table II EKF row)
  SCP        : global split conformal on |e|                       (check: must reproduce Table II SCP row)
  SCP-sqrtP  : split conformal on |e|/sqrt(P), interval s_hat +/- q sqrt(P)  (conformally rescaled Kalman covariance)
Also per group, on the same test points: EKF SOC RMSE (%), and the SOC-state normalized estimation error squared
NEES = mean(e^2 / P) (a consistent filter gives ~1), with the share of points where |e| > 1.645 sqrt(P).
Usage: python evaluation/r5_fair_kalman.py <group> -> results/r5_fairk_<group>.csv, results/r5_fairk_seg_<group>.csv
"""
import sys, os, gc, numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(__file__))
import methods as M
from evaluate import load_frame, winkler
from evaluate_sa import RUNS, lopo
from stress_eval import summarize
ROOT = os.path.join(os.path.dirname(__file__), '..')

MET = {'EKF': M.ekf_gauss, 'SCP': M.scp, 'SCP-sqrtP': M.scp_sqrtP}


def main(key):
    df = load_frame([f'{ROOT}/{p}' for p in RUNS[key]])
    parts, diag = [], []
    for fold, cal, te in lopo(key, df):
        y = te.s_true.values
        e = te.s_hat.values - y
        diag.append(pd.DataFrame(dict(e2=e ** 2, nees=e ** 2 / te.P.values,
                                      out=np.abs(e) > M.Z90 * np.sqrt(te.P.values))))
        for n, f in MET.items():
            l, u = f(cal, te)
            parts.append(pd.DataFrame(dict(m=n, seg=te.seg.values, temp=te.temp.values, fam=te.family.values, s=y,
                                           cover=(y >= l) & (y <= u), w=winkler(l, u, y), width=u - l)))
    d = pd.concat(parts); g = pd.concat(diag)
    rows = [dict(set=key, method=n, **summarize(x)) for n, x in d.groupby('m')]
    R = pd.DataFrame(rows)
    R['rmse'] = 100 * np.sqrt(g.e2.mean()); R['nees'] = g.nees.mean(); R['nees_med'] = g.nees.median()
    R['out90'] = 100 * g.out.mean()
    R.to_csv(f'{ROOT}/results/r5_fairk_{key}.csv', index=False)
    d.groupby(['m', 'seg']).w.mean().reset_index().to_csv(f'{ROOT}/results/r5_fairk_seg_{key}.csv', index=False)
    print(R.round(3).to_string(), flush=True)


if __name__ == '__main__':
    main(sys.argv[1])
