"""Phase-2 evaluator for round-4/5 groups (tg, pana, murata, m50, calb): applies all methods
(existing + new + guards) to nominal, drift, off2x under their own LOPO folds.
"""
from __future__ import annotations
import sys, os, gc, time
import numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(__file__))
sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', 'src'))
import methods as M
from evaluate import load_frame, winkler
from stress_eval import summarize
import new_baselines as NB

ROOT = os.path.join(os.path.dirname(__file__), '..')

METH = {
    'EKF': M.ekf_gauss, 'SCP': M.scp, 'Group-SCP': lambda c, t: M.scp_temp(c, t),
    'Mondrian-SOC': M.mondrian_soc,
    'DEN-CP v2': lambda c, t: M.v2_den(c, t, soc_bins=M.SOC3),
    'DEN-CP-G': NB.guard(lambda c, t, alpha=0.1: M.v2_den(c, t, soc_bins=M.SOC3)),
    'iEKF': NB.iekf, 'cKF': NB.ckf, 'ACI': NB.aci,
    'AgACI': NB.agaci, 'CPID': NB.cpid, 'IntObs': NB.interval_observer,
}
for n in ('iEKF', 'cKF', 'ACI', 'AgACI', 'CPID', 'IntObs'):
    METH[f'G({n})'] = NB.guard(METH[n])


def folds(g, scen, only_profile=None):
    """Mirror of r4_confirm_eval.folds: per-profile LOPO on r4c/r5c pickles."""
    pre = f'r{4 if g != "calb" else 5}c_{g}_'
    ps = sorted(f[len(pre):-4] for f in os.listdir(f'{ROOT}/results')
                if f.startswith(pre) and f.endswith('.pkl') and not f.endswith(('_drift.pkl', '_off2x.pkl')))
    if only_profile is not None:
        ps = [p for p in ps if p == only_profile]
    for p in ps:
        nom = load_frame([f'{ROOT}/results/{pre}{p}.pkl'])
        cal = nom[(nom.profile != p) & (nom.run_idx % 2 == 0)]
        if scen == 'nominal':
            te = nom[(nom.profile == p) & (nom.run_idx % 2 == 1)]
        else:
            st_path = f'{ROOT}/results/{pre}{p}_{scen}.pkl'
            if not os.path.exists(st_path): continue
            st = load_frame([st_path])
            te = st[(st.profile == p) & (st.run_idx % 2 == 1)]
        if len(te) == 0 or len(cal) == 0: continue
        yield p, cal, te


def main(g, scens=('nominal', 'drift', 'off2x'), only_profile=None):
    if isinstance(scens, str): scens = (scens,)
    rows = []
    parts_all = []
    t0 = time.time()
    for scen in scens:
        tsc = time.time()
        parts = []
        for p, cal, te in folds(g, scen, only_profile=only_profile):
            for n, f in METH.items():
                try: l, u = f(cal, te)
                except Exception as e: print(f'    {scen} {p} {n}: {type(e).__name__}: {e}'); continue
                y = te.s_true.values
                parts.append(pd.DataFrame(dict(m=n, temp=te.temp.values, fam=te.family.values, s=y,
                                               cover=(y >= l) & (y <= u), w=winkler(l, u, y), width=u - l)))
            print(f'  [{g}:{scen}] fold {p} done', flush=True)
        if not parts:
            print(f'  [{g}:{scen}] no data'); continue
        d = pd.concat(parts); del parts
        d['scenario'] = scen
        parts_all.append(d.copy())
        for n, x in d.groupby('m'):
            s = summarize(x); s['method'] = n; s['scenario'] = scen; rows.append(s)
        del d; gc.collect()
        print(f'  [{g}:{scen}] {time.time()-tsc:.1f}s')
    S = pd.DataFrame(rows)
    suf = '' if (len(scens) == 3 and only_profile is None) else f'_{only_profile or ""}_{"_".join(scens) if len(scens)<3 else ""}'.rstrip('_')
    out = os.path.join(ROOT, 'results', f'p2_stress_{g}{suf}.csv')
    S.to_csv(out, index=False)
    # Also save raw points (for later concat across profile-runs)
    if parts_all:
        D = pd.concat(parts_all, ignore_index=True)
        pout = os.path.join(ROOT, 'results', f'p2_points_{g}{suf}.parquet')
        D.to_parquet(pout, index=False)
    print(f'[{g}] total {time.time()-t0:.1f}s -> {out}')


if __name__ == '__main__':
    args = sys.argv[1:]
    g = args[0]
    only_profile = None
    scens = ('nominal', 'drift', 'off2x')
    if len(args) > 1:
        # Allow: p2_r4r5.py <group> [profile] [scen1 [scen2 ...]]
        rest = args[1:]
        if rest[0] not in ('nominal', 'drift', 'off2x'):
            only_profile = rest[0]; rest = rest[1:]
        if rest:
            scens = tuple(rest)
    main(g, scens=scens, only_profile=only_profile)
