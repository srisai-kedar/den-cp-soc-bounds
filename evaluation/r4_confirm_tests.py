"""Round 4 CONFIRMATORY tests (frozen by the locked plan; see evaluation/ANALYSIS_PLAN.round4.md).

PRIMARY groups: tg, pana, murata. Proposed P = 'G-ACI-run(AdaZ)'. Fixed-sequence testing, one-sided, alpha = 0.05:
  H1 (validity): P passes the validity bar (coverage >= 88.0% after rounding to 0.1, worst subgroup >= 80% over
      temperature band, SOC band and start type; stress_eval.summarize) on the pooled primary test points AND on
      at least two of the three primary groups. No p-value; a pass/fail criterion.
  H2 (efficiency vs SCP): unit = test record (each record is tested in exactly one fold). d_r = (W_SCP - W_P) / W_SCP,
      W = mean Winkler score of the record's test points. Sign-flip test of mean(d_r) > 0, 100 000 draws, seed 2026.
  H3 (envelope): as H2 with the comparator 'G-ACI-run(Group-SCP)' (P without the envelope).
  H2 is tested only if H1 passes, H3 only if H2 passes; each at alpha = 0.05 (fixed sequence, no splitting).
SECONDARY (reported, no confirmatory claim): the same three criteria on M50LT; per-group results; validity counts
  and record-level gains in the drift and off2x scenarios; comparisons with the guard 'DEN-CP-G', Group-SCP and the
  EKF bound; per-group mean relative Winkler gains."""
import sys, os, json, numpy as np, pandas as pd
ROOT = os.path.join(os.path.dirname(__file__), '..')
P, ABL = 'G-ACI-run(AdaZ)', 'G-ACI-run(Group-SCP)'
PRIMARY = ['tg', 'pana', 'murata']


def signflip_onesided(d, n=100_000, seed=2026):
    d = np.asarray(d, float); rng = np.random.default_rng(seed)
    obs = d.mean()
    s = rng.choice([-1.0, 1.0], size=(n, len(d)))
    null = (s * d).mean(1)
    return float((1 + np.sum(null >= obs)) / (n + 1))


def rel(u, base, prop):
    x = u.pivot_table(index=['group', 'seg', 'fold'], columns='m', values='w')
    return ((x[base] - x[prop]) / x[base]).dropna()


def pooled_summary(points_groups):
    sys.path.insert(0, os.path.dirname(__file__))
    from stress_eval import summarize
    return summarize(points_groups)


def evaluate(groups, label):
    E = pd.concat(pd.read_csv(f'{ROOT}/results/r4c_eval_{g}.csv') for g in groups)
    U = pd.concat(pd.read_csv(f'{ROOT}/results/r4c_units_{g}.csv') for g in groups)
    nom, Un = E[E.scenario == 'nominal'], U[U.scenario == 'nominal']
    out = dict(set=label, groups=groups)
    # H1: per-group validity of P and pooled validity (pooled = record-weighted from the per-point summaries is not
    # available here, so the pooled criterion is recomputed from points in r4_confirm_pooled.py; see main()).
    pv = nom[nom.method == P].set_index('group')
    out['H1_groups_valid'] = int(pv.valid.sum()); out['H1_group_detail'] = pv[['cov', 'worst', 'valid']].round(2).to_dict('index')
    d2, d3 = rel(Un, 'SCP', P), rel(Un, ABL, P)
    out['H2_n'], out['H2_mean_rel_gain'], out['H2_p'] = len(d2), float(d2.mean()), signflip_onesided(d2.values)
    out['H3_n'], out['H3_mean_rel_gain'], out['H3_p'] = len(d3), float(d3.mean()), signflip_onesided(d3.values)
    # secondary
    sec = {}
    for scen in ['nominal', 'drift', 'off2x']:
        e = E[E.scenario == scen]
        if len(e):
            sec[f'valid_count_{scen}'] = e.groupby('method').valid.sum().astype(int).to_dict()
        u = U[U.scenario == scen]
        if len(u):
            sec[f'mean_rel_gain_vs_guard_{scen}'] = {m: float(rel(u, 'DEN-CP-G', m).mean()) for m in [P, ABL, 'Group-SCP', 'SCP']}
    out['secondary'] = sec
    return out


def main(sets=None, out='r4c_tests.json'):
    import r4_confirm_pooled as PL
    res = {}
    for label, groups in (sets or [('primary', PRIMARY), ('secondary_m50', ['m50'])]):
        if not all(os.path.exists(f'{ROOT}/results/r4c_eval_{g}.csv') for g in groups):
            continue
        r = evaluate(groups, label)
        pooled = PL.pooled(groups, P)
        r['H1_pooled'] = pooled
        r['H1_pass'] = bool(pooled['valid'] and r['H1_groups_valid'] >= min(2, len(groups)))
        r['H2_pass'] = bool(r['H1_pass'] and r['H2_p'] < 0.05)
        r['H3_pass'] = bool(r['H2_pass'] and r['H3_p'] < 0.05)
        res[label] = r
    json.dump(res, open(f'{ROOT}/results/{out}', 'w'), indent=1, default=str)
    print(json.dumps(res, indent=1, default=str))


if __name__ == '__main__':
    sys.path.insert(0, os.path.dirname(__file__))
    if len(sys.argv) > 2 and sys.argv[1] == '--dry':          # dry run on old groups, e.g. --dry um
        main([('dry_run', sys.argv[2:])], 'r4c_tests_dryrun.json')
    else:
        main()
