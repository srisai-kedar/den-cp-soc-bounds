"""Round 6 evaluation (pre-registered, ANALYSIS_PLAN.round6.md). Same nominal LOPO folds, test runs and
validity bar as Table II.
Part K  (Kalman variants; results/r6_runs_<variant>_<g>.pkl):
        covariance bound s_hat +/- 1.645 sqrt(P) and SCP-sqrtP, plus SOC RMSE and mean NEES (e^2/P) on the test points.
Part C  (original runs): CQR and CQR-G (reproduction of Table II), cross-fitted CQR (CQR-CF) and CQR-CF-G, DEN-CP-G.
        CQR-CF: two quantile-GBM pairs, one trained on calibration runs with run_idx%4==0 and one on run_idx%4==2;
        each scores the other half, scores are pooled (all calibration runs of both halves), and the test quantiles
        are the mean of the two models' predictions. CQR-CF-G: union with the global SCP interval.
Usage: python evaluation/r6_eval.py K <variant> <group> | C <group> | tests
"""
import sys, os, json, numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(__file__))
import methods as M
from evaluate import load_frame, winkler
from evaluate_sa import RUNS, lopo
from stress_eval import guard, summarize
from stats import signflip, holm
from sklearn.ensemble import HistGradientBoostingRegressor
ROOT = os.path.join(os.path.dirname(__file__), '..')
A = M.ALPHA
GROUPS = ['a123', 'um', 'hg2', 'a26', 'st', 'pa', 'inr', 's30']


def _mk(q, seed=0):
    return HistGradientBoostingRegressor(loss='quantile', quantile=q, max_iter=300, learning_rate=0.05,
                                         max_leaf_nodes=31, random_state=seed)


def cqr_cf(cal, te):
    idx = cal.run_idx.values
    halves = [cal[idx % 4 == 0], cal[idx % 4 == 2]]
    Xt = M._feats(te); E, lt, ht = [], [], []
    for a, b in [(0, 1), (1, 0)]:
        tr, cc = halves[a], halves[b]
        y = (tr.s_true - tr.s_hat).values; Xtr = M._feats(tr)
        lo, hi = _mk(A / 2), _mk(1 - A / 2); lo.fit(Xtr, y); hi.fit(Xtr, y)
        Xc = M._feats(cc); yc = (cc.s_true - cc.s_hat).values
        E.append(np.maximum(lo.predict(Xc) - yc, yc - hi.predict(Xc)))
        lt.append(lo.predict(Xt)); ht.append(hi.predict(Xt))
    q = M.cq(np.concatenate(E), A)
    sh = te.s_hat.values
    l, u = M._clip(sh + np.mean(lt, 0) - q, sh + np.mean(ht, 0) + q)
    qs = M.cq(np.abs(cal.s_hat - cal.s_true), A)
    return {'CQR-CF': (l, u), 'CQR-CF-G': M._clip(np.minimum(l, sh - qs), np.maximum(u, sh + qs))}


def cqr_g(cal, te):
    l, u = M.cqr(cal, te); sh = te.s_hat.values
    qs = M.cq(np.abs(cal.s_hat - cal.s_true), A)
    return {'CQR': (l, u), 'CQR-G': M._clip(np.minimum(l, sh - qs), np.maximum(u, sh + qs))}


def _rows(parts, key, extra=None):
    d = pd.concat(parts)
    R = pd.DataFrame([dict(set=key, method=n, **summarize(x)) for n, x in d.groupby('m')])
    if extra: R = R.assign(**extra)
    seg = d.groupby(['m', 'seg']).w.mean().reset_index()
    return R, seg


def _part(name, te, lu):
    l, u = lu; y = te.s_true.values
    return pd.DataFrame(dict(m=name, seg=te.seg.values, temp=te.temp.values, fam=te.family.values, s=y,
                             cover=(y >= l) & (y <= u), w=winkler(l, u, y), width=u - l))


def part_k(variant, key):
    df = load_frame([f'{ROOT}/results/r6_runs_{variant}_{key}.pkl'])
    parts, e2, nees = [], [], []
    for fold, cal, te in lopo(key, df):
        e = te.s_hat.values - te.s_true.values
        e2.append(e ** 2); nees.append(e ** 2 / np.maximum(te.P.values, 1e-12))
        parts.append(_part('Cov', te, M.ekf_gauss(cal, te)))
        parts.append(_part('SCP-sqrtP', te, M.scp_sqrtP(cal, te)))
    e2, nees = np.concatenate(e2), np.concatenate(nees)
    R, seg = _rows(parts, key, dict(variant=variant, rmse=100 * np.sqrt(e2.mean()), nees=nees.mean(),
                                    nees_med=float(np.median(nees))))
    R.to_csv(f'{ROOT}/results/r6_K_{variant}_{key}.csv', index=False)
    print(R.round(3).to_string(), flush=True)


def part_c(key):
    df = load_frame([f'{ROOT}/{p}' for p in RUNS[key]])
    parts = []
    for fold, cal, te in lopo(key, df):
        for n, lu in {**cqr_g(cal, te), **cqr_cf(cal, te), 'DEN-CP-G': guard(cal, te)}.items():
            parts.append(_part(n, te, lu))
    R, seg = _rows(parts, key)
    R.to_csv(f'{ROOT}/results/r6_C_{key}.csv', index=False)
    seg.assign(set=key).to_csv(f'{ROOT}/results/r6_Cseg_{key}.csv', index=False)
    print(R.round(3).to_string(), flush=True)


def tests():
    S = pd.concat([pd.read_csv(f'{ROOT}/results/r6_Cseg_{k}.csv') for k in GROUPS])
    U = S.pivot_table(index=['set', 'seg'], columns='m', values='w')
    out = {}
    for x, b in [('CQR-CF-G', 'DEN-CP-G'), ('CQR-CF', 'CQR'), ('CQR-CF-G', 'CQR-G')]:
        d = (U[b] - U[x]).dropna().values              # positive favours x
        rel = float(np.mean((U[b] - U[x]).dropna() / U[b].dropna()))
        out[f'{x} vs {b}'] = dict(n=len(d), mean_rel_gain=rel, wins=float(np.mean(d > 0)),
                                  p=float(signflip(d, n=100_000, seed=2027)))
    json.dump(out, open(f'{ROOT}/results/r6_tests.json', 'w'), indent=1)
    print(json.dumps(out, indent=1))


if __name__ == '__main__':
    a = sys.argv[1:]
    {'K': lambda: part_k(a[1], a[2]), 'C': lambda: part_c(a[1]), 'tests': tests}[a[0]]()
