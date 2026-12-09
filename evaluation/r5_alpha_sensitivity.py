"""EXPLORATORY (post hoc): do the paper's validity conclusions hold at other nominal levels?
Nominal scenario, same LOPO folds as stress_eval.py, alpha in {0.05, 0.20} (the paper uses 0.10).
Validity bar scaled with the level: coverage >= 100(1-alpha) - 2 and worst subgroup >= 100(1-alpha) - 10
(at alpha = 0.10 this is the paper's 88 / 80 bar). Subgroups as stress_eval.summarize.
Usage: python evaluation/r5_alpha_sensitivity.py <group> -> results/r5_alpha_<group>.csv"""
import sys, os, numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(__file__))
import methods as M
from evaluate import load_frame, winkler
from evaluate_sa import RUNS, lopo
ROOT = os.path.join(os.path.dirname(__file__), '..')


def guard(cal, te, a):
    l2, u2 = M.v2_den(cal, te, alpha=a, soc_bins=M.SOC3)
    q = M.cq(np.abs(cal.s_hat - cal.s_true), a)
    h = np.maximum(np.maximum(te.s_hat.values - l2, u2 - te.s_hat.values), q)
    return M._clip(te.s_hat.values - h, te.s_hat.values + h)


def summ(x, a):
    tb = np.where(x.temp <= 0, 'cold', np.where(x.temp >= 40, 'hot', 'mild'))
    g = [x.cover.groupby(tb).mean(), x.cover.groupby(pd.cut(x.s, [-1, .1, .3, .7, .9, 2]), observed=True).mean(), x.cover.groupby(x.fam).mean()]
    worst = 100 * min(v.min() for v in g); cov = 100 * x.cover.mean(); nom = 100 * (1 - a)
    return dict(cov=cov, worst=worst, width=100 * x.width.mean(), valid=bool(round(cov, 1) >= nom - 2 and worst >= nom - 10))


def main(key):
    df = load_frame([f'{ROOT}/{p}' for p in RUNS[key]]); rows = []
    for a in [0.05, 0.20]:
        meth = {'EKF': lambda c, t: M.ekf_gauss(c, t, alpha=a), 'SCP': lambda c, t: M.scp(c, t, alpha=a),
                'Group-SCP': lambda c, t: M.v2_scp(c, t, alpha=a, soc_bins=M.SOC3),
                'DEN-CP v2': lambda c, t: M.v2_den(c, t, alpha=a, soc_bins=M.SOC3), 'DEN-CP-G': lambda c, t: guard(c, t, a)}
        parts = []
        for fold, cal, te in lopo(key, df):
            y = te.s_true.values
            for n, f in meth.items():
                l, u = f(cal, te)
                parts.append(pd.DataFrame(dict(m=n, temp=te.temp.values, fam=te.family.values, s=y, cover=(y >= l) & (y <= u), width=u - l)))
        d = pd.concat(parts)
        rows += [dict(set=key, alpha=a, method=n, **summ(x, a)) for n, x in d.groupby('m')]
    pd.DataFrame(rows).to_csv(f'{ROOT}/results/r5_alpha_{key}.csv', index=False); print(key, flush=True)


if __name__ == '__main__':
    main(sys.argv[1])
