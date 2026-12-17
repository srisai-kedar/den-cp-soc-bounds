"""Round 9 (pre-registered, ANALYSIS_PLAN.round9.md): do the recommended memory-budgeted guarded CQRs hold under
sensor faults? Same protocol as Table III / stress_eval.py / r5_cqr_controls.py: calibrate on nominal even runs,
test on the held-out profile's odd runs of the nominal, drifting-offset and 2x-offset replays.
Methods: CQR-G-0.5KB and CQR-G-2KB (exactly r7_eval.cqr_budget), CQR-G (full, r5_cqr_controls.cqr_family) and
DEN-CP-G (stress_eval.guard); CQR-G and DEN-CP-G must reproduce Table III.
Usage: python evaluation/r9_eval.py G <group>  |  python evaluation/r9_eval.py tests
"""
import sys, os, gc, json, numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(__file__))
import methods as M, r7_eval as R7
from evaluate import load_frame, winkler
from evaluate_sa import RUNS, lopo
from stress_eval import guard, summarize
from r5_cqr_controls import cqr_family
from stats import compare, holm
ROOT = os.path.join(os.path.dirname(__file__), '..')
GROUPS = ['a123', 'um', 'hg2', 'a26', 'st', 'pa', 'inr', 's30']
SCEN = ['nominal', 'drift', 'off2x']


def part_g(key):
    nom = load_frame([f'{ROOT}/{p}' for p in RUNS[key]]); rows = []
    for scen in SCEN:
        if scen == 'nominal':
            df = nom
        else:
            st = load_frame([f'{ROOT}/results/stress_runs_{scen}_{key}.pkl']); st = st[st.run_idx % 2 == 1]
            df = pd.concat([nom[nom.run_idx % 2 == 0], st], ignore_index=True); del st
        parts = []
        for fold, cal, te in lopo(key, df):
            res = {'DEN-CP-G': guard(cal, te), 'CQR-G': cqr_family(cal, te)['CQR-G']}
            for b in ['0.5KB', '2KB']:
                L, n = R7.BUDGETS[b]; res[f'CQR-G-{b}'] = R7.cqr_budget(cal, te, L, n)[1]
            for n, lu in res.items():
                parts.append(R7._part(n, te, lu))
        d = pd.concat(parts)
        rows += [dict(set=key, scenario=scen, method=n, **summarize(x)) for n, x in d.groupby('m')]
        d.groupby(['m', 'seg']).w.mean().reset_index().assign(set=key, scenario=scen).to_csv(
            f'{ROOT}/results/r9_seg_{scen}_{key}.csv', index=False)
        print(key, scen, flush=True)
        del d, parts; gc.collect()
    pd.DataFrame(rows).to_csv(f'{ROOT}/results/r9_G_{key}.csv', index=False)


def tests():
    out, keys, ps = {}, [], []
    for scen in ['drift', 'off2x']:
        S = pd.concat([pd.read_csv(f'{ROOT}/results/r9_seg_{scen}_{k}.csv') for k in GROUPS])
        U = S.pivot_table(index=['set', 'seg'], columns='m', values='w')
        for b in ['0.5KB', '2KB']:
            r = compare(U, ['DEN-CP-G'], proposed=f'CQR-G-{b}').iloc[0]
            keys.append(f'{scen}|CQR-G-{b} vs DEN-CP-G'); ps.append(r.p)
            out[keys[-1]] = dict(n=int(r.n_units), rel=float(r.rel), wins=float(r.wins), p=float(r.p))
    for k, p in zip(keys, holm(np.array(ps))):
        out[k]['p_holm'] = float(p)
    json.dump(out, open(f'{ROOT}/results/r9_tests.json', 'w'), indent=1)
    print(json.dumps(out, indent=1))


if __name__ == '__main__':
    a = sys.argv[1:]
    part_g(a[1]) if a[0] == 'G' else tests()
