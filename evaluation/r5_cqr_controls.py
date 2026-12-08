"""EXPLORATORY (post-hoc, reviewer-requested controls; not pre-registered).
Guarded and grouped CQR against SCP, Group-SCP, DEN-CP v2 and DEN-CP-G on all eight groups, under the same three
scenarios and protocol as stress_eval.py (calibrate on nominal even runs; test nominal / drift / 2x offset).
  CQR      : as in methods.cqr (quantile GBMs on run_idx%4==0, conformal correction on run_idx%4==2)
  CQR-G    : union of the CQR interval and the global SCP interval  [s_hat - q_SCP, s_hat + q_SCP]
  Group-CQR: CQR whose conformal correction is computed per DEN-CP group (T band x start x SOC3), fallback as v2
  Group-CQR-G: union of Group-CQR and the global SCP interval
Usage: python evaluation/r5_cqr_controls.py <group>   -> results/r5_cqr_<group>.csv
"""
import sys, os, gc, numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(__file__))
import methods as M
from evaluate import load_frame, winkler
from evaluate_sa import RUNS, lopo
from stress_eval import guard, summarize
from sklearn.ensemble import HistGradientBoostingRegressor
ROOT = os.path.join(os.path.dirname(__file__), '..')
A = M.ALPHA


def cqr_family(cal, te, seed=0):
    idx = cal.run_idx.values
    tr, cc = cal[idx % 4 == 0], cal[idx % 4 == 2]
    y = (tr.s_true - tr.s_hat).values
    mk = lambda q: HistGradientBoostingRegressor(loss='quantile', quantile=q, max_iter=300, learning_rate=0.05,
                                                 max_leaf_nodes=31, random_state=seed)
    lo, hi = mk(A / 2), mk(1 - A / 2)
    Xtr = M._feats(tr); lo.fit(Xtr, y); hi.fit(Xtr, y)
    Xc, Xt = M._feats(cc), M._feats(te)
    yc = (cc.s_true - cc.s_hat).values
    lc, hc, lt, ht = lo.predict(Xc), hi.predict(Xc), lo.predict(Xt), hi.predict(Xt)
    E = np.maximum(lc - yc, yc - hc)
    sh = te.s_hat.values
    out = {}
    q = M.cq(E, A)
    out['CQR'] = M._clip(sh + lt - q, sh + ht + q)
    # per-group correction, same keys and fallback rule as DEN-CP v2
    kc, kt = M.vkey(cc, M.SOC3), M.vkey(te, M.SOC3)
    kc2, kt2 = M.okey(cc), M.okey(te)
    qg = np.empty(len(te))
    for g in np.unique(kt):
        m = kc == g
        if m.sum() >= 50:
            qg[kt == g] = M.cq(E[m], A)
        else:
            g2 = kt2[kt == g][0]; m2 = kc2 == g2
            qg[kt == g] = M.cq(E[m2] if m2.any() else E, A)
    out['Group-CQR'] = M._clip(sh + lt - qg, sh + ht + qg)
    qs = M.cq(np.abs(cal.s_hat - cal.s_true), A)       # global SCP half-width (all calibration runs, as the guard)
    for n in ['CQR', 'Group-CQR']:
        l, u = out[n]
        out[n + '-G'] = M._clip(np.minimum(l, sh - qs), np.maximum(u, sh + qs))
    return out


OTHER = {'SCP': M.scp, 'SCP, DEN-CP groups': lambda c, t: M.v2_scp(c, t, soc_bins=M.SOC3),
         'DEN-CP v2': lambda c, t: M.v2_den(c, t, soc_bins=M.SOC3), 'DEN-CP-G': guard}


def main(key):
    rows = []
    nom = load_frame([f'{ROOT}/{p}' for p in RUNS[key]])
    for scen in ['nominal', 'drift', 'off2x']:
        if scen == 'nominal':
            df = nom
        else:
            st = load_frame([f'{ROOT}/results/stress_runs_{scen}_{key}.pkl'])
            st = st[st.run_idx % 2 == 1]
            df = pd.concat([nom[nom.run_idx % 2 == 0], st], ignore_index=True); del st
        parts, seg = [], []
        for fold, cal, te in lopo(key, df):
            res = cqr_family(cal, te)
            for n, f in OTHER.items():
                res[n] = f(cal, te)
            y = te.s_true.values
            for n, (l, u) in res.items():
                parts.append(pd.DataFrame(dict(m=n, seg=te.seg.values, temp=te.temp.values, fam=te.family.values, s=y,
                                               cover=(y >= l) & (y <= u), w=winkler(l, u, y), width=u - l)))
        d = pd.concat(parts)
        for n, x in d.groupby('m'):
            rows.append(dict(set=key, scenario=scen, method=n, **summarize(x)))
        if scen == 'nominal':   # per-segment interval score for paired tests later
            d.groupby(['m', 'seg']).w.mean().reset_index().to_csv(f'{ROOT}/results/r5_cqr_seg_{key}.csv', index=False)
        print(key, scen, flush=True)
        if scen != 'nominal': del df
        del d, parts; gc.collect()
    pd.DataFrame(rows).to_csv(f'{ROOT}/results/r5_cqr_{key}.csv', index=False)


if __name__ == '__main__':
    main(sys.argv[1])
