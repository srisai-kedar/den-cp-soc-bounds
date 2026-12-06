"""Round 4, Phase 2b (EXPLORATORY): guarded and per-subgroup per-drive ACI.

E4  G-ACI(X): half-width = max(ACI-run(X) half-width, global SCP quantile), i.e. the DEN-CP-G guard applied to
    the per-drive ACI interval instead of to v2.
E5  ACIsub(X): per-drive ACI with a separate alpha for each operating subgroup known at run time
    (temperature band x start type, the okey of DEN-CP v1); each alpha is updated only by drives of its subgroup.
    G-ACIsub(X): E5 with the guard.
X in {Group-SCP, AdaZ}; AdaZ and the per-drive ACI as in round4_p2_adaptive.py (eta = 0.1, alpha in [0.005, 0.5]).
"""
import sys, os, gc, numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(__file__))
import methods as M
import round4_p2_adaptive as A
from evaluate import load_frame, winkler
from evaluate_sa import RUNS, lopo
from stress_eval import summarize, guard

ROOT = os.path.join(os.path.dirname(__file__), '..')


def runs_in_order(te):
    keys = (te.seg + '#' + te.family + '#' + te.run_idx.astype(str)).values
    runs = pd.Series(np.arange(len(te))).groupby(keys, sort=False).apply(np.array)
    return runs.loc[sorted(runs.index, key=lambda k: (k.split('#')[0], int(k.split('#')[2]), k.split('#')[1]))]


def aci(te, cells, sub=None):
    """Per-drive ACI. sub: array of subgroup labels per test row (constant within a drive) or None."""
    h = np.empty(len(te)); y = te.s_true.values; s = te.s_hat.values
    alpha = {}
    for rows in runs_in_order(te).values:
        g = None if sub is None else sub[rows[0]]
        a = alpha.get(g, A.ALPHA)
        hr = cells.half(a, rows); h[rows] = hr
        lo, hi = np.clip(s[rows] - hr, 0, 1), np.clip(s[rows] + hr, 0, 1)
        miss = 1 - ((y[rows] >= lo) & (y[rows] <= hi)).mean()
        alpha[g] = float(np.clip(a + A.ETA * (A.ALPHA - miss), 0.005, 0.5))
    return h


def run_fold(cal, te):
    cal, te = cal.reset_index(drop=True), te.reset_index(drop=True)
    best = A.select(cal)
    g0, gb = A.Cells(cal, te, ('none', 0.0)), A.Cells(cal, te, best)
    q = M.cq(np.abs(cal.s_hat - cal.s_true).values)
    sub = M.okey(te)
    H = {'ACI-run(Group-SCP)': aci(te, g0), 'ACI-run(AdaZ)': aci(te, gb),
         'ACIsub(Group-SCP)': aci(te, g0, sub), 'ACIsub(AdaZ)': aci(te, gb, sub)}
    out = {'SCP': M.scp(cal, te), 'Group-SCP': A.interval(te, g0.half(A.ALPHA)), 'DEN-CP-G': guard(cal, te)}
    for n, h in list(H.items()):
        out[n] = A.interval(te, h)
        out['G-' + n] = A.interval(te, np.maximum(h, q))
    return out, best, te


def main(key):
    A.KEY = key
    rows, units = [], []
    nom = load_frame([f'{ROOT}/{p}' for p in RUNS[key]])
    for scen in ['nominal', 'drift', 'off2x']:
        if scen == 'nominal':
            df = nom
        else:
            st = load_frame([f'{ROOT}/results/stress_runs_{scen}_{key}.pkl'])
            df = pd.concat([nom[nom.run_idx % 2 == 0], st[st.run_idx % 2 == 1]], ignore_index=True); del st
        parts = []
        for fold, cal, te in lopo(key, df):
            out, best, te = run_fold(cal, te)
            y = te.s_true.values
            for n, (l, u) in out.items():
                parts.append(pd.DataFrame(dict(m=n, seg=te.seg.values, fold=str(fold), temp=te.temp.values,
                                               fam=te.family.values, s=y, cover=(y >= l) & (y <= u),
                                               w=winkler(l, u, y), width=u - l)))
            print(key, scen, fold, best, flush=True)
        d = pd.concat(parts)
        for n, x in d.groupby('m'):
            rows.append(dict(set=key, scenario=scen, method=n, **summarize(x)))
        u = d.groupby(['m', 'seg', 'fold']).w.mean().reset_index(); u['set'] = key; u['scenario'] = scen
        units.append(u)
        if scen != 'nominal':
            del df
        del d, parts; gc.collect()
    pd.DataFrame(rows).to_csv(f'{ROOT}/results/r4_p2b_{key}.csv', index=False)
    pd.concat(units).to_csv(f'{ROOT}/results/r4_p2b_units_{key}.csv', index=False)


if __name__ == '__main__':
    main(sys.argv[1])
