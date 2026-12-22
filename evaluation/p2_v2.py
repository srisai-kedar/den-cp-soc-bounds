"""Development evaluation v2 (corrected baselines). Usage: p2_v2.py <group>. Not confirmatory."""
import sys, os, gc, glob, numpy as np, pandas as pd
R = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'); sys.path[:0] = [f'{R}/src', f'{R}/evaluation']
import methods as M, new_baselines as B
from evaluate import load_frame, winkler
from evaluate_sa import RUNS, lopo
from stress_eval import summarize
def half(f):                       # half-width of a repository method, before clipping
    def g(c, t):
        t2 = t.assign(); old = M._clip; M._clip = lambda l, u: (l, u)
        try: l, u = f(c, t2)
        finally: M._clip = old
        return np.minimum((u - l) / 2, 1.0)
    return g
BASE = {'EKF': half(M.ekf_gauss), 'iEKF': B.h_iekf, 'cKF': B.h_ckf, 'Envelope': B.h_env, 'Mondrian-SOC': half(M.mondrian_soc),
        'Group-SCP': half(lambda c, t: M.v2_scp(c, t, soc_bins=M.SOC3)), 'DEN-CP v2': half(lambda c, t: M.v2_den(c, t, soc_bins=M.SOC3)),
        'ACI': B.h_aci, 'AgACI': B.h_agaci, 'PID': B.h_pid}
OLD = set(RUNS)
def compact(path):
    """Compact npz written from the round-4/5 pickles: rows s_true, s_hat, P, z (float32) + one record per run."""
    d = np.load(path); m, x = d['m'], d['x'].astype(float); n = m[:, 6].astype(int)
    f = pd.DataFrame(dict(s_true=x[0], s_hat=x[1], P=np.maximum(x[2], 1e-12), z=x[3]))
    for j, c in enumerate(['seg', 'temp', 'profile', 'mode', 'run', 'run_idx']):
        v = m[:, j].astype(int) if c in ('temp', 'run_idx') else m[:, j].astype(object)
        f[c] = pd.Categorical.from_codes(np.repeat(np.unique(v, return_inverse=True)[1], n), np.unique(v)) if v.dtype == object else np.repeat(v, n)
    f['family'] = np.where(f['mode'] == 'anchor', 'anchor', 'wake')
    return f
def folds(key, sc, nom=None):
    if key in OLD:
        df = nom
        if sc != 'nominal':
            s = load_frame([f'{R}/results/stress_runs_{sc}_{key}.pkl'])
            df = pd.concat([nom[nom.run_idx % 2 == 0], s[s.run_idx % 2 == 1]], ignore_index=True)
        yield from lopo(key, df); return
    pre = f'{R}/data/compact/c_r{5 if key == "calb" else 4}c_{key}_'
    for f in sorted(glob.glob(pre + '*.npz')):
        p = f[len(pre):-4]
        if p.endswith(('_drift', '_off2x')): continue
        d = compact(f); c = d[d.profile != p].reset_index(drop=True)
        t = d[d.profile == p] if sc == 'nominal' else compact(f'{pre}{p}_{sc}.npz')
        if len(t): yield p, c, t.reset_index(drop=True)
def main(key):
    nom = load_frame([f'{R}/{p}' for p in RUNS[key]]) if key in OLD else None; rows, units = [], []
    for sc in ('nominal', 'drift', 'off2x'):
        P, meta = {}, []
        for fold, c, t in folds(key, sc, nom):
            y = t.s_true.values; H = {'SCP': B.h_scp(c, t)}
            for n, f in BASE.items():
                h = f(c, t); g = B.guard_h(h, c); H[n], H[f'G({n})'], H[f'W({n})'] = h, g, B.widen_h(h, g.mean())
            for n, h in H.items():
                l, u = B.band(t, h)
                P.setdefault(n, []).append(((y >= l) & (y <= u), winkler(l, u, y).astype('f4'), (u - l).astype('f4')))
            meta.append(pd.DataFrame(dict(seg=t.seg.values, temp=t.temp.values, fam=t.family.values, s=y)))
            del H, c, t; gc.collect()
        X = pd.concat(meta, ignore_index=True)
        for k in ('seg', 'fam'): X[k] = X[k].astype('category')
        for n in list(P):
            p = P.pop(n); x = X.assign(cover=np.concatenate([q[0] for q in p]), w=np.concatenate([q[1] for q in p]).astype(float), width=np.concatenate([q[2] for q in p]).astype(float))
            rows.append(dict(group=key, scenario=sc, method=n, **summarize(x)))
            units.append(x.groupby('seg', observed=True)[['cover', 'w', 'width']].mean().reset_index().assign(method=n, scenario=sc, group=key))
        del P, X; gc.collect()
    pd.DataFrame(rows).to_csv(f'{R}/results/p2v2_{key}.csv', index=False)
    pd.concat(units).to_csv(f'{R}/results/p2v2_units_{key}.csv', index=False)
if __name__ == '__main__': main(sys.argv[1])
