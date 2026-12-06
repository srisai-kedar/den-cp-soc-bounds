"""Round 4, Phase 2 (EXPLORATORY): adaptive use of the envelope and per-drive adaptive correction.

E1  AdaZ: the scale is chosen per LOPO fold from {none, (z+c)^g, (z_open+c)^g : g in 1/4, 1/2, 1}, c = 0.005,
    by inner leave-one-profile-out on the CALIBRATION data only (inner cal = run_idx % 4 == 0 of the other
    calibration profiles, inner validation = run_idx % 4 == 2 of the held-out one), minimising mean Winkler.
    'none' is Group-SCP exactly; g = 1 with z is DEN-CP v2 exactly. Same Mondrian keys and fallback as v2.
E2  z_open (open-loop envelope, no Kalman contraction) is one of the candidates.
E3  ACI-run: per-drive adaptive conformal (Gibbs & Candes 2021) on top of Group-SCP and AdaZ. Test drives are
    processed in order (segment, run_idx); after each drive its miss rate is revealed (the true SOC is known
    only afterwards, e.g. at the next full charge), and alpha_{r+1} = alpha_r + eta (alpha - miss_r),
    eta = 0.1 fixed a priori, alpha clipped to [0.005, 0.5]. alpha restarts at 0.10 in every fold.
Scenarios as in the fault-form stress test: nominal, drift, off2x (calibrate on nominal, test on faulted runs).
Folds: evaluation/evaluate_sa.lopo (the paper's LOPO folds).
"""
import sys, os, gc, numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(__file__))
import methods as M
from evaluate import load_frame, winkler
from evaluate_sa import RUNS, lopo
from stress_eval import summarize, guard

ROOT = os.path.join(os.path.dirname(__file__), '..')
C = 0.005
GAMMAS = [0.25, 0.5, 1.0]
CANDS = [('none', 0.0)] + [(z, g) for z in ('z', 'z_open') for g in GAMMAS]
ETA, ALPHA = 0.1, M.ALPHA


KEY = None


def prof(d):
    return d.profile.str.split('_').str[0].values if KEY == 'inr' else d.profile.values


def scale(d, cand):
    z, g = cand
    return np.ones(len(d)) if z == 'none' else (d[z].values + C) ** g


class Cells:
    """Mondrian (T x start x SOC3) with v2's fallback; quantile at any alpha."""

    def __init__(self, cal, te, cand):
        sc = np.abs(cal.s_hat - cal.s_true).values / scale(cal, cand)
        self.st = scale(te, cand)
        kc, kt = M.vkey(cal, M.SOC3), M.vkey(te, M.SOC3)
        kc2, kt2 = M.okey(cal), M.okey(te)
        self.arrays, self.idx = [], np.empty(len(te), int)
        for g in np.unique(kt):
            m = kc == g
            if m.sum() >= 50:
                s = sc[m]
            else:
                g2 = kt2[kt == g][0]; m2 = kc2 == g2
                s = sc[m2] if m2.any() else sc
            self.idx[kt == g] = len(self.arrays); self.arrays.append(np.sort(s))

    def half(self, alpha, rows=None):
        rows = np.arange(len(self.idx)) if rows is None else rows
        alpha = np.broadcast_to(alpha, rows.shape)
        h = np.empty(len(rows))
        for j in np.unique(self.idx[rows]):
            m = self.idx[rows] == j; s = self.arrays[j]; n = len(s)
            k = np.ceil((n + 1) * (1 - alpha[m])).astype(int)
            h[m] = np.where(k > n, np.inf, s[np.clip(k, 1, n) - 1])
        return h * self.st[rows]


def interval(te, h):
    return M._clip(te.s_hat.values - h, te.s_hat.values + h)


def select(cal):
    p = prof(cal); profs = np.unique(p)
    score = {c: [] for c in CANDS}
    for q in profs:
        ci = cal[(p != q) & (cal.run_idx.values % 4 == 0)]
        va = cal[(p == q) & (cal.run_idx.values % 4 == 2)]
        if len(ci) == 0 or len(va) == 0:
            continue
        y = va.s_true.values
        for c in CANDS:
            l, u = interval(va, Cells(ci, va, c).half(ALPHA))
            score[c].append(winkler(l, u, y).mean())
    return min(CANDS, key=lambda c: np.mean(score[c]))


def aci(te, cells):
    order = te.reset_index(drop=True)
    keys = (order.seg + '#' + order.family + '#' + order.run_idx.astype(str)).values
    runs = pd.Series(np.arange(len(order))).groupby(keys, sort=False).apply(np.array)
    runs = runs.loc[sorted(runs.index, key=lambda k: (k.split('#')[0], int(k.split('#')[2]), k.split('#')[1]))]
    h = np.empty(len(order)); a = ALPHA; y = order.s_true.values; s = order.s_hat.values
    for rows in runs.values:
        hr = cells.half(a, rows); h[rows] = hr
        lo, hi = np.clip(s[rows] - hr, 0, 1), np.clip(s[rows] + hr, 0, 1)
        miss = 1 - ((y[rows] >= lo) & (y[rows] <= hi)).mean()
        a = float(np.clip(a + ETA * (ALPHA - miss), 0.005, 0.5))
    return h


def run_fold(cal, te):
    cal, te = cal.reset_index(drop=True), te.reset_index(drop=True)
    best = select(cal)
    g0, gb = Cells(cal, te, ('none', 0.0)), Cells(cal, te, best)
    out = {'SCP': M.scp(cal, te), 'Group-SCP': interval(te, g0.half(ALPHA)),
           'DEN-CP v2': M.v2_den(cal, te, soc_bins=M.SOC3), 'DEN-CP-G': guard(cal, te),
           'AdaZ': interval(te, gb.half(ALPHA)),
           'ACI-run(Group-SCP)': interval(te, aci(te, g0)), 'ACI-run(AdaZ)': interval(te, aci(te, gb))}
    return out, best, te


def main(key):
    global KEY
    KEY = key
    rows, units, picks = [], [], []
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
            picks.append(dict(set=key, scenario=scen, fold=str(fold), pick=f'{best[0]}^{best[1]}'))
            y = te.s_true.values
            for n, (l, u) in out.items():
                d = pd.DataFrame(dict(m=n, seg=te.seg.values, fold=str(fold), temp=te.temp.values, fam=te.family.values,
                                      s=y, cover=(y >= l) & (y <= u), w=winkler(l, u, y), width=u - l))
                parts.append(d)
            print(key, scen, fold, best, flush=True)
        d = pd.concat(parts)
        for n, x in d.groupby('m'):
            rows.append(dict(set=key, scenario=scen, method=n, **summarize(x)))
        u = d.groupby(['m', 'seg', 'fold']).w.mean().reset_index(); u['set'] = key; u['scenario'] = scen
        units.append(u)
        if scen != 'nominal':
            del df
        del d, parts; gc.collect()
    pd.DataFrame(rows).to_csv(f'{ROOT}/results/r4_p2_{key}.csv', index=False)
    pd.concat(units).to_csv(f'{ROOT}/results/r4_p2_units_{key}.csv', index=False)
    pd.DataFrame(picks).to_csv(f'{ROOT}/results/r4_p2_picks_{key}.csv', index=False)


if __name__ == '__main__':
    main(sys.argv[1])
