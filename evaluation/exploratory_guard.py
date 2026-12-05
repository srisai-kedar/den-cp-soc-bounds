"""EXPLORATORY (post hoc, labelled as such in the paper): guarded DEN-CP v2.
Half-width = max(v2 half-width, pooled split-conformal half-width), both calibrated on the same calibration set.
Rationale (from the confirmatory failure): never narrower than the robust pooled bound."""
import sys, os, numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(__file__))
import methods as M
from evaluate import load_frame, folds, winkler
from evaluate_v2 import fold_iter
ROOT = os.path.join(os.path.dirname(__file__), '..')

def guard(cal, te):
    l2, u2 = M.v2_den(cal, te, soc_bins=M.SOC3)
    q = M.cq(np.abs(cal.s_hat - cal.s_true))
    h = np.maximum((u2 - l2) / 2, q)                    # half-width before clipping
    hv = np.maximum(te.s_hat.values - l2, u2 - te.s_hat.values)
    h = np.maximum(hv, q)
    return M._clip(te.s_hat.values - h, te.s_hat.values + h)

SETS = {'a123': ('dev', [f'{ROOT}/results/runs_A123-007_to_A123-008.pkl', f'{ROOT}/results/runs_A123-008_to_A123-007.pkl']),
        'um': ('dev', [f'{ROOT}/results/confirm_runs_um.pkl']), 'hg2': ('dev', [f'{ROOT}/results/confirm_runs_hg2.pkl']),
        'a26': ('c2', [f'{ROOT}/results/confirm2_runs_a26.pkl']), 'st': ('c2', [f'{ROOT}/results/confirm2_runs_st.pkl']),
        'pa': ('c2', [f'{ROOT}/results/confirm2_runs_pa.pkl'])}
METH = {'SCP': M.scp, 'DEN-CP v2': lambda c, t: M.v2_den(c, t, soc_bins=M.SOC3), 'Guarded v2 (exploratory)': guard}

def lopo(key, df):
    if key in ('a123', 'um', 'hg2'):
        yield from fold_iter(key, df, 'lopo')
    else:
        for p in sorted(df.profile.unique()):
            yield p, df[(df.profile != p) & (df.run_idx % 2 == 0)], df[(df.profile == p) & (df.run_idx % 2 == 1)]

rows, units = [], []
for key, (_, paths) in SETS.items():
    df = load_frame(paths)
    for fold, cal, te in lopo(key, df):
        for n, f in METH.items():
            l, u = f(cal, te); y = te.s_true.values
            d = pd.DataFrame(dict(seg=te.seg.values, temp=te.temp.values, fam=te.family.values, s=y,
                                  cover=(y >= l) & (y <= u), width=u - l, wink=winkler(l, u, y)))
            tb = np.where(d.temp <= 0, 'cold', np.where(d.temp >= 40, 'hot', 'mild'))
            rows.append(dict(set=key, fold=fold, method=n, n=len(d), cov_sum=d.cover.sum(), wink_sum=d.wink.sum(), width_sum=d.width.sum()))
            g = d.groupby('seg').agg(wink=('wink', 'mean'), cover=('cover', 'mean')); g['set'] = key; g['fold'] = fold; g['method'] = n
            units.append(g.reset_index())
            # group coverage pieces
            for gk, gv in [('tb', tb), ('sreg', pd.cut(d.s, [-1, .1, .3, .7, .9, 2]).astype(str)), ('fam', d.fam.values)]:
                for lev, c in d.cover.groupby(gv):
                    rows.append(dict(set=key, fold=fold, method=n, group=f'{gk}={lev}', n=len(c), cov_sum=c.sum()))
    del df
    print(key, flush=True)
R = pd.DataFrame(rows); U = pd.concat(units)
R.to_csv(f'{ROOT}/results/exploratory_guard_rows.csv', index=False); U.to_csv(f'{ROOT}/results/exploratory_guard_units.csv', index=False)
