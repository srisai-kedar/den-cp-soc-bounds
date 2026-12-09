"""Round 5 CONFIRMATORY tests (ANALYSIS_PLAN.round5.partA.md section 4; family = CALB only, ROUND5_LOG deviation 1).
Fixed sequence, one-sided, alpha = 0.05; each hypothesis tested only if the previous one passed.
H1: PG = Sel-G meets the validity bar (stress_eval.summarize: coverage >= 88.0 after rounding to 0.1, worst subgroup
    >= 80) on the pooled nominal test points AND on >= floor(2/3 * number of confirmatory datasets) datasets (here 1 of 1).
H2: d_r = (W_GroupSCP - W_Sel) / W_GroupSCP per test record, sign-flip test of mean(d_r) > 0, 100 000 draws, seed 2027.
H3: same with X = Sel-G, B = DEN-CP-G.
Secondary (no claim): the same statistics for Sel and Sel-G against SCP and DEN-CP v2, and per scenario.
Output: results/r5c_tests.json."""
import sys, os, json, numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(__file__))
from stress_eval import summarize
ROOT = os.path.join(os.path.dirname(__file__), '..')


def signflip_one_sided(d, B=100000, seed=2027):
    d = np.asarray(d, float); rng = np.random.default_rng(seed)
    f = rng.choice([-1.0, 1.0], size=(B, len(d)))
    return float((np.sum((f * d).mean(1) >= d.mean() - 1e-15) + 1) / (B + 1))


def rel(U, x, b):
    w = U.pivot(index='seg', columns='m', values='w')
    return ((w[b] - w[x]) / w[b]).dropna()


def main():
    U = pd.read_csv(f'{ROOT}/results/r5c_units_calb.csv'); Un = U[U.scenario == 'nominal']
    P = pd.read_pickle(f'{ROOT}/results/r5c_points_calb.pkl'); Pn = P[P.scenario == 'nominal']
    h1s = summarize(Pn); res = dict(family=['calb'], n_records=int(Un.seg.nunique()))
    res['H1'] = dict(pooled={k: (float(v) if not isinstance(v, (bool, np.bool_)) else bool(v)) for k, v in h1s.items()},
                     datasets_valid=int(bool(h1s['valid'])), datasets_needed=1)
    res['H1_pass'] = bool(h1s['valid'])
    for h, x, b in [('H2', 'Sel', 'Group-SCP'), ('H3', 'Sel-G', 'DEN-CP-G')]:
        d = rel(Un, x, b)
        res[h] = dict(x=x, b=b, n=int(len(d)), mean_rel_gain=float(d.mean()), wins=float((d > 0).mean()),
                      p=signflip_one_sided(d))
    res['H2_pass'] = res['H1_pass'] and res['H2']['p'] < 0.05
    res['H3_pass'] = res['H2_pass'] and res['H3']['p'] < 0.05
    res['H2_tested'] = res['H1_pass']; res['H3_tested'] = res['H2_pass']
    sec = {}
    for scen in U.scenario.unique():
        Us = U[U.scenario == scen]
        for x, b in [('Sel', 'SCP'), ('Sel', 'DEN-CP v2'), ('Sel-G', 'SCP'), ('Sel', 'Group-SCP'), ('Sel-G', 'DEN-CP-G')]:
            d = rel(Us, x, b)
            sec[f'{scen}|{x} vs {b}'] = dict(n=int(len(d)), mean_rel_gain=float(d.mean()), wins=float((d > 0).mean()),
                                            p=signflip_one_sided(d))
    res['secondary'] = sec
    json.dump(res, open(f'{ROOT}/results/r5c_tests.json', 'w'), indent=1)
    print(json.dumps({k: res[k] for k in ['n_records', 'H1_pass', 'H2', 'H2_pass', 'H3', 'H3_pass']}, indent=1))


if __name__ == '__main__':
    main()
