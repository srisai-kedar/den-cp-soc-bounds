"""EXPLORATORY, DEVELOPMENT ONLY (round 5, step 1). Candidate redesigns in which the physics is used for grouping or
selection instead of as a divisor, compared with Group-SCP (SCP with DEN-CP v2's groups) on the eight existing groups.
Nothing here is confirmatory; the eight groups are now development data. A candidate is carried forward only if it
beats Group-SCP clearly here; it must then be frozen and tested once on untouched data under a registered plan.

Candidates (all use absolute-error scores unless stated; bin edges come from calibration data only):
  Thr3      : Mondrian on T band x start x tertile of Ah throughput since run start (last OCV anchor / wake)
  SOC3xThr2 : Group-SCP keys x median split of throughput
  Z3        : T band x start x tertile of the drift envelope z      (z used as a ranking, not a scale)
  SOC3xZ2   : Group-SCP keys x median split of z
  Sel       : per Group-SCP group, choose between the Group-SCP score and the DEN-CP score (|e|/(c0+z)) on half
              of the calibration runs (run_idx % 4 == 0), then calibrate the chosen score on the other half (== 2)
Baselines: SCP, Group-SCP, DEN-CP v2, DEN-CP-G.
Guarded versions (-G) take the union with the global SCP interval, as DEN-CP-G.
Usage: python evaluation/r5_redesign_dev.py <group> [nominal|drift|off2x] -> results/r5_dev_<group>.csv, results/r5_dev_seg_<group>.csv
"""
import sys, os, numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(__file__))
import methods as M
from evaluate import load_frame, winkler
from evaluate_sa import RUNS, lopo
from stress_eval import guard, summarize
ROOT = os.path.join(os.path.dirname(__file__), '..')
A, SOC3, C0 = M.ALPHA, M.SOC3, M.C0


def qbins(cal_x, te_x, k):
    edges = np.unique(np.quantile(cal_x, np.linspace(0, 1, k + 1)[1:-1]))
    return np.digitize(cal_x, edges).astype(str), np.digitize(te_x, edges).astype(str)


def cat(a, b):
    return np.char.add(np.char.add(np.asarray(a).astype(str), '|'), np.asarray(b).astype(str))


def mond(cal, te, kc, kt):
    sc = np.abs(cal.s_hat - cal.s_true).values
    return M._mond_fallback(cal, te, kc, kt, sc, np.ones(len(te)), A, M.okey(cal), M.okey(te))


def candidates(cal, te):
    oc, ot = M.okey(cal), M.okey(te)
    gc, gt = M.vkey(cal, SOC3), M.vkey(te, SOC3)
    out = {}
    for name, col, k, base in [('Thr3', 'ah', 3, 'o'), ('SOC3xThr2', 'ah', 2, 'g'), ('Z3', 'z', 3, 'o'), ('SOC3xZ2', 'z', 2, 'g')]:
        bc, bt = qbins(cal[col].values, te[col].values, k)
        kc, kt = (cat(oc, bc), cat(ot, bt)) if base == 'o' else (cat(gc, bc), cat(gt, bt))
        out[name] = mond(cal, te, kc, kt)
    # selection guard
    e = np.abs(cal.s_hat - cal.s_true).values
    sc = {'abs': (e, np.ones(len(cal)), np.ones(len(te))),
          'den': (e / (C0 + cal.z.values), C0 + cal.z.values, C0 + te.z.values)}
    sel, cl = cal.run_idx.values % 4 == 0, cal.run_idx.values % 4 == 2
    w = np.empty(len(te)); choice = {}
    for g in np.unique(gt):
        mt = gt == g
        ms, mc = sel & (gc == g), cl & (gc == g)
        if ms.sum() < 50 or mc.sum() < 50:           # same fallback rule as v2: coarser key, absolute score
            o = ot[mt][0]; m2 = cl & (oc == o)
            w[mt] = M.cq(e[m2] if m2.any() else e[cl], A); choice[g] = 'fallback'; continue
        best = min(sc, key=lambda n: np.mean(M.cq(sc[n][0][ms], A) * sc[n][1][ms]))
        choice[g] = best
        w[mt] = M.cq(sc[best][0][mc], A) * sc[best][2][mt]
    sh = te.s_hat.values
    out['Sel'] = M._clip(sh - w, sh + w)
    qs = M.cq(np.abs(cal.s_hat - cal.s_true), A)       # guarded versions: union with the global SCP interval
    for n in ['SOC3xThr2', 'Sel']:
        l, u = out[n]; out[n + '-G'] = M._clip(np.minimum(l, sh - qs), np.maximum(u, sh + qs))
    out['SCP'] = M.scp(cal, te)
    out['Group-SCP'] = M.v2_scp(cal, te, soc_bins=SOC3)
    out['DEN-CP v2'] = M.v2_den(cal, te, soc_bins=SOC3)
    out['DEN-CP-G'] = guard(cal, te)
    return out, choice


def main(key, scen='nominal'):
    df = load_frame([f'{ROOT}/{p}' for p in RUNS[key]])
    if scen != 'nominal':      # same protocol as stress_eval.py: calibrate on nominal even runs, test on stressed odd runs
        st = load_frame([f'{ROOT}/results/stress_runs_{scen}_{key}.pkl']); st = st[st.run_idx % 2 == 1]
        df = pd.concat([df[df.run_idx % 2 == 0], st], ignore_index=True)
    parts, picks = [], []
    for fold, cal, te in lopo(key, df):
        res, ch = candidates(cal, te)
        picks += list(ch.values())
        y = te.s_true.values
        for n, (l, u) in res.items():
            parts.append(pd.DataFrame(dict(m=n, seg=te.seg.values, temp=te.temp.values, fam=te.family.values, s=y,
                                           cover=(y >= l) & (y <= u), w=winkler(l, u, y), width=u - l)))
    d = pd.concat(parts)
    rows = [dict(set=key, method=n, **summarize(x)) for n, x in d.groupby('m')]
    sfx = '' if scen == 'nominal' else '_' + scen
    pd.DataFrame(rows).to_csv(f'{ROOT}/results/r5_dev{sfx}_{key}.csv', index=False)
    d.groupby(['m', 'seg']).w.mean().reset_index().to_csv(f'{ROOT}/results/r5_dev{sfx}_seg_{key}.csv', index=False)
    print(key, 'Sel choices', pd.Series(picks).value_counts().to_dict(), flush=True)


if __name__ == '__main__':
    main(*sys.argv[1:])
