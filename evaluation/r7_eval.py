"""Round 7 (pre-registered, ANALYSIS_PLAN.round7.md). Same nominal LOPO folds, test runs and validity bar as Table II.
Q1  memory-budgeted CQR: quantile GBM pairs sized to a model-parameter budget (MCU storage model: 8 bytes per
    split node = feature u8 + pad u8 + right-child u16 + threshold float32; 4 bytes per leaf = float32), guarded
    with the global SCP interval exactly like CQR-G. Fixed configurations (no tuning):
        budget  leaves  trees/quantile  learning rate
        0.5 KB    4          6          0.5
        2 KB      8         11          0.5
        8 KB      8         46          15/46
        32 KB    16         89          15/89
    learning rate = min(0.5, 15 / trees), i.e. the full model's total shrinkage 300 x 0.05 = 15, capped at 0.5;
    early stopping off so the size is fixed. Training/conformal split as CQR (run_idx%4==0 / ==2), seed 0.
Q2  width-matched SCP (SCP-W): per fold, the mean width w of DEN-CP-G's intervals on the calibration points; SCP-W is
    s_hat +/- w/2 (clipped to [0,1]).
Usage: python evaluation/r7_eval.py G <group>   |   python evaluation/r7_eval.py tests
"""
import sys, os, json, numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(__file__))
import methods as M
from evaluate import load_frame, winkler
from evaluate_sa import RUNS, lopo
from stress_eval import guard, summarize
from stats import compare, holm
from sklearn.ensemble import HistGradientBoostingRegressor
ROOT = os.path.join(os.path.dirname(__file__), '..')
A = M.ALPHA
GROUPS = ['a123', 'um', 'hg2', 'a26', 'st', 'pa', 'inr', 's30']
BUDGETS = {'0.5KB': (4, 6), '2KB': (8, 11), '8KB': (8, 46), '32KB': (16, 89)}


def model_bytes(m):
    b = 0
    for it in m._predictors:
        for p in it:
            leaf = p.nodes['is_leaf'].astype(bool)
            b += 8 * int((~leaf).sum()) + 4 * int(leaf.sum())
    return b


def cqr_budget(cal, te, leaves, trees):
    idx = cal.run_idx.values
    tr, cc = cal[idx % 4 == 0], cal[idx % 4 == 2]
    y = (tr.s_true - tr.s_hat).values; Xtr = M._feats(tr)
    lr = min(0.5, 15.0 / trees)
    mk = lambda q: HistGradientBoostingRegressor(loss='quantile', quantile=q, max_iter=trees, learning_rate=lr,
                                                 max_leaf_nodes=leaves, early_stopping=False, random_state=0)
    lo, hi = mk(A / 2), mk(1 - A / 2); lo.fit(Xtr, y); hi.fit(Xtr, y)
    Xc = M._feats(cc); yc = (cc.s_true - cc.s_hat).values
    q = M.cq(np.maximum(lo.predict(Xc) - yc, yc - hi.predict(Xc)), A)
    Xt = M._feats(te); sh = te.s_hat.values
    l, u = M._clip(sh + lo.predict(Xt) - q, sh + hi.predict(Xt) + q)
    qs = M.cq(np.abs(cal.s_hat - cal.s_true), A)
    return (l, u), M._clip(np.minimum(l, sh - qs), np.maximum(u, sh + qs)), model_bytes(lo) + model_bytes(hi)


def scp_w(cal, te):
    lc, uc = guard(cal, cal)
    w = float(np.mean(uc - lc)); sh = te.s_hat.values
    return M._clip(sh - w / 2, sh + w / 2), w


def _part(name, te, lu):
    l, u = lu; y = te.s_true.values
    return pd.DataFrame(dict(m=name, seg=te.seg.values, temp=te.temp.values, fam=te.family.values, s=y,
                             cover=(y >= l) & (y <= u), w=winkler(l, u, y), width=u - l))


def part_g(key):
    df = load_frame([f'{ROOT}/{p}' for p in RUNS[key]])
    parts, sizes, wcal = [], [], []
    for fold, cal, te in lopo(key, df):
        parts.append(_part('DEN-CP-G', te, guard(cal, te)))
        parts.append(_part('SCP', te, M.scp(cal, te)))
        lu, w = scp_w(cal, te); wcal.append(w); parts.append(_part('SCP-W', te, lu))
        for b, (L, n) in BUDGETS.items():
            raw, g, nb = cqr_budget(cal, te, L, n)
            parts.append(_part(f'CQR-{b}', te, raw)); parts.append(_part(f'CQR-G-{b}', te, g))
            sizes.append(dict(set=key, fold=fold, budget=b, bytes=nb))
    d = pd.concat(parts)
    R = pd.DataFrame([dict(set=key, method=n, **summarize(x)) for n, x in d.groupby('m')])
    R.to_csv(f'{ROOT}/results/r7_G_{key}.csv', index=False)
    d.groupby(['m', 'seg']).w.mean().reset_index().assign(set=key).to_csv(f'{ROOT}/results/r7_Gseg_{key}.csv', index=False)
    pd.DataFrame(sizes).to_csv(f'{ROOT}/results/r7_bytes_{key}.csv', index=False)
    print(R.round(3).to_string(), '\nmean cal width DEN-CP-G', np.round(wcal, 4), flush=True)


def tests():
    S = pd.concat([pd.read_csv(f'{ROOT}/results/r7_Gseg_{k}.csv') for k in GROUPS])
    U = S.pivot_table(index=['set', 'seg'], columns='m', values='w')
    out = {}
    q1 = []
    for b in BUDGETS:                          # proposed = CQR-G-b, baseline = DEN-CP-G (positive rel favours CQR-G-b)
        r = compare(U, ['DEN-CP-G'], proposed=f'CQR-G-{b}').iloc[0]; q1.append((b, r))
    ph = holm(np.array([r.p for _, r in q1]))
    for (b, r), p in zip(q1, ph):
        out[f'CQR-G-{b} vs DEN-CP-G'] = dict(n=int(r.n_units), rel=float(r.rel), wins=float(r.wins), p=float(r.p), p_holm=float(p))
    r = compare(U, ['SCP-W'], proposed='DEN-CP-G').iloc[0]
    out['DEN-CP-G vs SCP-W'] = dict(n=int(r.n_units), rel=float(r.rel), wins=float(r.wins), p=float(r.p))
    json.dump(out, open(f'{ROOT}/results/r7_tests.json', 'w'), indent=1)
    print(json.dumps(out, indent=1))


if __name__ == '__main__':
    a = sys.argv[1:]
    part_g(a[1]) if a[0] == 'G' else tests()
