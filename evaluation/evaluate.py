"""Run every interval method on every fold and store point- and unit-level metrics."""
import sys, os, pickle, json
import numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(__file__))
import methods as M

ROOT = os.path.join(os.path.dirname(__file__), '..')
ZCOLS = ['z', 'z_scalar', 'z_open', 'z_nomodel', 'z_half', 'z_double']


def load_frame(paths, gru_paths=()):
    gru = {}
    for gp in gru_paths:
        if os.path.exists(gp):
            for g in pickle.load(open(gp, 'rb')):
                gru[(g['seg'], g['run'])] = g
    rows = []
    for p in paths:
        for r in pickle.load(open(p, 'rb')):
            n = len(r['t'])
            d = {k: r[k] for k in ['t', 's_true', 's_hat', 'P', 'I', 'V', 'T', 'ah'] + ZCOLS}
            d.update({k: np.repeat(r[k], n) for k in ['cell', 'temp', 'profile', 'mode', 'run', 'seg', 'model_cell']})
            g = gru.get((r['seg'], r['run']))
            if g is not None:
                d['g_mu'], d['g_var'] = g['mu'], np.maximum(g['var'], 1e-10)
            rows.append(pd.DataFrame(d))
    df = pd.concat(rows, ignore_index=True)
    # run index within (segment, mode family): anchor runs 0..19; wake runs frac_idx*5+j
    key = df['run'].str.split('-', expand=True)
    j = key[1].astype(int)
    fam = np.where(df['mode'] == 'anchor', 'anchor', 'wake')
    frac_idx = np.where(fam == 'anchor', 0, key[0].astype(int) % 100)
    df['run_idx'] = np.where(fam == 'anchor', j, frac_idx * 5 + j)
    df['family'] = fam
    df['P'] = np.maximum(df['P'], 1e-12)
    df['run_key'] = df['seg'] + '#' + df['run']
    return df


def winkler(l, u, y, alpha=M.ALPHA):
    return (u - l) + 2 / alpha * np.maximum(l - y, 0) + 2 / alpha * np.maximum(y - u, 0)


METHODS = {
    'EKF-3s': M.ekf_gauss,
    'SCP': M.scp,
    'SCP-sqrtP': M.scp_sqrtP,
    'Mondrian-SOC': M.mondrian_soc,
    'CQR': M.cqr,
    'DEN-CP': M.den_cp,
}
METHODS_EXTRA = {'SCP-Mondrian(T,start)': M.scp_temp, 'DE-GRU': M.degru, 'DE-GRU+CP': M.degru_cp}
ABLATIONS = {
    'DEN-CP w/o temp-Mondrian': lambda c, t: M.den_cp(c, t, temp_mondrian=False),
    'scalar model-error (no SOC map)': lambda c, t: M.den_cp(c, t, zcol='z_scalar'),
    'z w/o gain contraction': lambda c, t: M.den_cp(c, t, zcol='z_open'),
    'z w/o model-error term': lambda c, t: M.den_cp(c, t, zcol='z_nomodel'),
    'spec x0.5': lambda c, t: M.den_cp(c, t, zcol='z_half'),
    'spec x2': lambda c, t: M.den_cp(c, t, zcol='z_double'),
    'c0=0': lambda c, t: M.den_cp(c, t, c0=1e-4),
    'c0=0.0025': lambda c, t: M.den_cp(c, t, c0=0.0025),
    'c0=0.01': lambda c, t: M.den_cp(c, t, c0=0.01),
    'DEN-CP Mondrian(T) only': lambda c, t: M.den_cp(c, t, family=False),
    'SCP + Mondrian(T) only': lambda c, t: M.scp_temp(c, t, family=False),
    'CQR + z feature': M.cqr_z,
}


def folds(df):
    for (A, B) in [('A123-007', 'A123-008'), ('A123-008', 'A123-007')]:
        d = df[(df.model_cell == A) & (df.cell == B)]
        for p in ['DST', 'US06', 'FUDS']:
            cal = d[(d.profile == p) & (d.run_idx % 2 == 0)]
            te = d[(d.profile != p) & (d.run_idx % 2 == 1)]
            yield f'{A}->{B}|cal={p}', cal, te


def main(which='main'):
    df = load_frame([f'{ROOT}/results/runs_A123-007_to_A123-008.pkl',
                     f'{ROOT}/results/runs_A123-008_to_A123-007.pkl'],
                    [f'{ROOT}/results/degru_A123-007_to_A123-008.pkl',
                     f'{ROOT}/results/degru_A123-008_to_A123-007.pkl'])
    meths = {**METHODS, **METHODS_EXTRA} if which == 'main' else ABLATIONS
    out = []
    for fold, cal, te in folds(df):
        base = te[['seg', 'temp', 'profile', 'family', 'mode', 'run', 's_true', 's_hat']].copy()
        meths_f = {k: v for k, v in meths.items() if 'GRU' not in k or 'g_mu' in te}
        base['fold'] = fold
        for name, f in meths_f.items():
            l, u = f(cal, te)
            y = te.s_true.values
            r = base.copy()
            r['method'] = name
            r['lo'], r['hi'] = l, u
            r['cover'] = (y >= l) & (y <= u)
            r['width'] = u - l
            r['wink'] = winkler(l, u, y)
            out.append(r)
            print(fold, name, f"cov={r.cover.mean():.3f} width={r.width.mean()*100:.2f} wink={r.wink.mean()*100:.2f}", flush=True)
    res = pd.concat(out, ignore_index=True)
    res.to_parquet(f'{ROOT}/results/points_{which}.parquet')


if __name__ == '__main__':
    main(sys.argv[1] if len(sys.argv) > 1 else 'main')
