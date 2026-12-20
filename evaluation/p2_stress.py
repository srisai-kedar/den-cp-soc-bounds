"""Phase-2 stress evaluator: applies all methods (existing + new + guards) to nominal, drift and off2x
scenarios of one group under LOPO folds. Mirrors evaluation/stress_eval.py but with the extended
method table. Development only; not pre-registered.
"""
from __future__ import annotations
import sys, os, gc, time
import numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(__file__))
sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', 'src'))
import methods as M
from evaluate import load_frame, winkler
from evaluate_sa import RUNS, lopo
from stress_eval import summarize
import new_baselines as NB

ROOT = os.path.join(os.path.dirname(__file__), '..')

def _methods():
    base = {
        'EKF': M.ekf_gauss,
        'SCP': M.scp,
        'Group-SCP': lambda c, t: M.scp_temp(c, t),
        'Mondrian-SOC': M.mondrian_soc,
        'DEN-CP v2': lambda c, t: M.v2_den(c, t, soc_bins=M.SOC3),
        'DEN-CP-G': NB.guard(lambda c, t, alpha=0.1: M.v2_den(c, t, soc_bins=M.SOC3)),
    }
    new = {'iEKF': NB.iekf, 'cKF': NB.ckf, 'ACI': NB.aci,
           'AgACI': NB.agaci, 'CPID': NB.cpid, 'IntObs': NB.interval_observer}
    out = dict(base); out.update(new)
    for n, f in new.items():
        out[f'G({n})'] = NB.guard(f)
    return out


def main(key: str):
    METH = _methods()
    nom_paths = [os.path.join(ROOT, p) for p in RUNS[key]]
    nom = load_frame(nom_paths)
    rows = []
    t0 = time.time()
    for scen in ('nominal', 'drift', 'off2x'):
        tsc = time.time()
        if scen == 'nominal':
            df = nom
        else:
            sp = os.path.join(ROOT, f'results/stress_runs_{scen}_{key}.pkl')
            if not os.path.exists(sp):
                print(f'  [{key}:{scen}] missing {sp}, skipped'); continue
            st = load_frame([sp])
            st = st[st.run_idx % 2 == 1]
            df = pd.concat([nom[nom.run_idx % 2 == 0], st], ignore_index=True); del st
        parts = []
        for fold, cal, te in lopo(key, df):
            for n, f in METH.items():
                try: l, u = f(cal, te)
                except Exception as e: print(f'    {scen} {n}: {type(e).__name__}: {e}'); continue
                y = te.s_true.values
                parts.append(pd.DataFrame(dict(m=n, temp=te.temp.values, fam=te.family.values, s=y,
                                               cover=(y >= l) & (y <= u), w=winkler(l, u, y), width=u - l)))
        d = pd.concat(parts); del parts
        for n, x in d.groupby('m'):
            s = summarize(x); s['method'] = n; s['scenario'] = scen; rows.append(s)
        del d; gc.collect()
        if scen != 'nominal': del df
        print(f'  [{key}:{scen}] {time.time()-tsc:.1f}s')
    S = pd.DataFrame(rows)
    out = os.path.join(ROOT, 'results', f'p2_stress_{key}.csv')
    S.to_csv(out, index=False)
    print(f'[{key}] total {time.time()-t0:.1f}s -> {out}')
    for scen in S.scenario.unique():
        print(f'  {scen}: valid methods:', ', '.join(sorted(S[(S.scenario==scen) & (S.valid)].method)))


if __name__ == '__main__':
    main(sys.argv[1])
