"""Round 8 development step (exploratory, Amendment 28): budgeted guarded CQR with the envelope z as an extra feature."""
import sys, os, numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(__file__))
import methods as M, r7_eval as R7
from evaluate import load_frame
from evaluate_sa import RUNS, lopo
from stress_eval import summarize
from sklearn.ensemble import HistGradientBoostingRegressor
ROOT = os.path.join(os.path.dirname(__file__), '..'); A = M.ALPHA


def cqr_budget_z(cal, te, leaves, trees):
    idx = cal.run_idx.values; tr, cc = cal[idx % 4 == 0], cal[idx % 4 == 2]
    f = lambda d: M._feats(d, ('z',))
    y = (tr.s_true - tr.s_hat).values; lr = min(0.5, 15.0 / trees)
    mk = lambda q: HistGradientBoostingRegressor(loss='quantile', quantile=q, max_iter=trees, learning_rate=lr,
                                                 max_leaf_nodes=leaves, early_stopping=False, random_state=0)
    lo, hi = mk(A / 2), mk(1 - A / 2); lo.fit(f(tr), y); hi.fit(f(tr), y)
    yc = (cc.s_true - cc.s_hat).values
    q = M.cq(np.maximum(lo.predict(f(cc)) - yc, yc - hi.predict(f(cc))), A)
    sh = te.s_hat.values; l, u = M._clip(sh + lo.predict(f(te)) - q, sh + hi.predict(f(te)) + q)
    qs = M.cq(np.abs(cal.s_hat - cal.s_true), A)
    return M._clip(np.minimum(l, sh - qs), np.maximum(u, sh + qs)), R7.model_bytes(lo) + R7.model_bytes(hi)


def main(key):
    df = load_frame([f'{ROOT}/{p}' for p in RUNS[key]]); parts = []; nb = []
    for fold, cal, te in lopo(key, df):
        for b in ['0.5KB', '2KB']:
            L, n = R7.BUDGETS[b]; g, by = cqr_budget_z(cal, te, L, n); nb.append(by)
            parts.append(R7._part(f'CQRz-G-{b}', te, g))
    d = pd.concat(parts)
    pd.DataFrame([dict(set=key, method=n, **summarize(x)) for n, x in d.groupby('m')]).to_csv(f'{ROOT}/results/r8dev_{key}.csv', index=False)
    d.groupby(['m', 'seg']).w.mean().reset_index().assign(set=key).to_csv(f'{ROOT}/results/r8dev_seg_{key}.csv', index=False)
    print(key, 'max bytes', max(nb), flush=True)


if __name__ == '__main__':
    main(sys.argv[1])
