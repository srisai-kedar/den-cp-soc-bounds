"""Round 4, Phase 1 (EXPLORATORY): does the drift envelope z carry information about the SOC error
beyond the calibration groups (temperature band x start type x SOC3)?

All eight groups have already been seen; nothing here is confirmatory.

D1  Signal: within each Mondrian cell of v2 (calibration half of each LOPO fold), Spearman rank correlation
    between a candidate scale and |error|, and the ratio of the 90% |error| quantile in the top vs bottom
    tercile of the scale. Pooled over cells weighted by size.
D2  Clock test: the same for elapsed time t, charge throughput ah, EKF sqrt(P) and the envelope variants.
D3  What each scale buys: v2-style normalised Mondrian conformal (same keys, same fallback) with each scale,
    against the same keys with no scale (Group-SCP). Per-segment mean Winkler, relative gain pooled over
    segments as in Table II. Coverage reported too.
D4  Error structure: share of error variance explained by the run-level mean (slow bias vs fast noise).

Scales are made comparable by dividing by their calibration median and adding c = 0.1 (10% of the median).
The original v2 (z + 0.005) is included unchanged as a reference.
"""
import sys, os, gc, numpy as np, pandas as pd
from scipy.stats import spearmanr
sys.path.insert(0, os.path.dirname(__file__))
import methods as M
from evaluate import load_frame, winkler

ROOT = os.path.join(os.path.dirname(__file__), '..')
A123 = [f'{ROOT}/results/runs_A123-007_to_A123-008.pkl', f'{ROOT}/results/runs_A123-008_to_A123-007.pkl']
GROUPS = {'a123': A123, 'um': [f'{ROOT}/results/confirm_runs_um.pkl'], 'hg2': [f'{ROOT}/results/confirm_runs_hg2.pkl'],
          'a26': [f'{ROOT}/results/confirm2_runs_a26.pkl'], 'st': [f'{ROOT}/results/confirm2_runs_st.pkl'],
          'pa': [f'{ROOT}/results/confirm2_runs_pa.pkl'], 'inr': [f'{ROOT}/results/confirm3_runs_inr.pkl'],
          's30': [f'{ROOT}/results/confirm3_runs_s30.pkl']}
PROFILES = {'um': ['DST', 'FUDS', 'UDDS', 'WLTS', 'US06'], 'hg2': ['UDDS', 'HWFET', 'LA92', 'US06'],
            'a123': ['DST', 'US06', 'FUDS'], 's30': ['UDDS', 'HWFET', 'LA92', 'US06']}
SCALES = ['z', 'z_scalar', 'z_open', 'z_nomodel', 't', 'ah', 'sqrtP']


def folds(key, df):
    dirs = [('A123-007', 'A123-008'), ('A123-008', 'A123-007')] if key == 'a123' else [(None, None)]
    for A, B in dirs:
        d = df if A is None else df[(df.model_cell == A) & (df.cell == B)]
        for p in PROFILES.get(key, sorted(d.profile.unique())):
            yield f'{key}|{A}|{p}', d[(d.profile != p) & (d.run_idx % 2 == 0)], d[(d.profile == p) & (d.run_idx % 2 == 1)]


def scaled(cal, te, col):
    med = np.median(cal[col].values)
    return cal[col].values / med + 0.1, te[col].values / med + 0.1


def mond_scale(cal, te, sc_cal, sc_te):
    kc, kt = M.vkey(cal, M.SOC3), M.vkey(te, M.SOC3)
    s = np.abs(cal.s_hat - cal.s_true).values / sc_cal
    return M._mond_fallback(cal, te, kc, kt, s, sc_te, M.ALPHA, M.okey(cal), M.okey(te))


def signal(cal, col):
    k = M.vkey(cal, M.SOC3); e = np.abs(cal.s_hat - cal.s_true).values; x = cal[col].values
    rho, w, ratio = [], [], []
    for g in np.unique(k):
        m = k == g
        if m.sum() < 300 or np.ptp(x[m]) == 0:
            continue
        r = spearmanr(x[m], e[m]).correlation
        lo, hi = np.quantile(x[m], [1 / 3, 2 / 3])
        q_lo, q_hi = np.quantile(e[m][x[m] <= lo], 0.9), np.quantile(e[m][x[m] >= hi], 0.9)
        rho.append(r); w.append(m.sum()); ratio.append(q_hi / max(q_lo, 1e-9))
    w = np.array(w)
    return np.average(rho, weights=w), np.average(np.log(ratio), weights=w)


def main():
    sig, pts, struct = [], [], []
    for key, paths in GROUPS.items():
        df = load_frame(paths)
        df['sqrtP'] = np.sqrt(df.P)
        df['ah'] = df['ah'].abs()
        e = df.s_hat - df.s_true
        struct.append(dict(group=key, run_share=df.assign(e=e).groupby('run_key').e.transform('mean').var() / e.var(),
                           mean_abs_err=e.abs().mean()))
        for fold, cal, te in folds(key, df):
            for col in SCALES:
                r, lr = signal(cal, col)
                sig.append(dict(group=key, fold=fold, scale=col, rho=r, log_q90_ratio=lr))
            y = te.s_true.values
            base = te[['seg']].copy(); base['fold'] = fold
            meths = {'Group-SCP': M.v2_scp(cal, te, soc_bins=M.SOC3),
                     'v2 (z+0.005, paper)': M.v2_den(cal, te, soc_bins=M.SOC3)}
            for col in SCALES:
                meths[f'scale:{col}'] = mond_scale(cal, te, *scaled(cal, te, col))
            for n, (l, u) in meths.items():
                r = base.copy(); r['method'] = n; r['cover'] = (y >= l) & (y <= u); r['wink'] = winkler(l, u, y)
                pts.append(r.groupby(['seg', 'fold', 'method'], as_index=False)[['cover', 'wink']].mean())
            print(fold, flush=True)
        del df; gc.collect()
    S = pd.DataFrame(sig); P = pd.concat(pts, ignore_index=True); T = pd.DataFrame(struct)
    P['group'] = P.fold.str.split('|').str[0]
    S.to_csv(f'{ROOT}/results/r4_diag_signal.csv', index=False)
    P.to_csv(f'{ROOT}/results/r4_diag_units.csv', index=False)
    T.to_csv(f'{ROOT}/results/r4_diag_structure.csv', index=False)
    report(S, P, T)


def report(S, P, T):
    pd.set_option('display.width', 220)
    print('\nD1/D2 within-cell Spearman rho(scale, |err|), mean over folds')
    print(S.groupby(['scale', 'group']).rho.mean().unstack().round(2).to_string())
    print('\nD1/D2 within-cell log(q90 top tercile / q90 bottom tercile), mean over folds')
    print(S.groupby(['scale', 'group']).log_q90_ratio.mean().unstack().round(2).to_string())
    U = P.groupby(['group', 'seg', 'method']).wink.mean().unstack()
    cov = P.groupby(['group', 'method']).cover.mean().unstack()
    rows = []
    for g in U.index.get_level_values(0).unique():
        u = U.loc[g]
        for m in u.columns:
            if m == 'Group-SCP':
                continue
            rows.append(dict(group=g, method=m, gain_vs_groupscp=((u['Group-SCP'] - u[m]).mean() / u['Group-SCP'].mean())))
    G = pd.DataFrame(rows)
    pooled = U.groupby(level=0).mean()  # group means, then pooled over groups equally
    print('\nD3 relative Winkler gain vs Group-SCP (positive = narrower/better)')
    t = G.pivot(index='method', columns='group', values='gain_vs_groupscp')
    t['mean_over_groups'] = t.mean(axis=1)
    print((100 * t).round(1).to_string())
    print('\nD3 coverage')
    print((100 * cov).round(1).to_string())
    print('\nD4 error structure')
    print(T.round(3).to_string())


if __name__ == '__main__':
    if len(sys.argv) > 1 and sys.argv[1] == 'report':
        report(pd.read_csv(f'{ROOT}/results/r4_diag_signal.csv'), pd.read_csv(f'{ROOT}/results/r4_diag_units.csv'),
               pd.read_csv(f'{ROOT}/results/r4_diag_structure.csv'))
    else:
        main()
