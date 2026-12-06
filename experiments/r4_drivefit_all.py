"""Round 4 (EXPLORATORY, A5): drive-data model identification for UM, HG2, Panasonic, INR and 30T.

Per group, per temperature, per LOPO fold p (the paper's folds, evaluation/evaluate_sa.lopo):
  model for record q = identify() on the group's drive records at q's temperature whose profile is neither p nor
  q's profile (only p excluded when q's profile is p); same OCV, capacity and identify() grid as the original
  characterisation model of that temperature; residual map from the fit records.
  EKF noise (r, q_soc) chosen once per (fold, temperature) on the records excluding p only (10 s averages,
  anchor at the known start SOC, 4 seeds; same grid as the original build()).
  If fewer than 2 fit records remain, the original characterisation model and noise are used (logged).
Record set, seeds and start mode are taken from the original runs file, so the sensor corruption is identical.
A123 is excluded (its models are already identified on drive data of the other cell); A123 26650 is excluded
(1-3 records per temperature, nothing left to fit after the exclusions). Output: one runs file per fold,
results/r4_df_<key>_<fold>.pkl (not committed), and results/r4_df_<key>_log.txt.
"""
import sys, os, pickle, itertools, numpy as np
ROOT = os.path.join(os.path.dirname(__file__), '..')
sys.path.insert(0, os.path.join(ROOT, 'src')); sys.path.insert(0, os.path.dirname(__file__))
sys.path.insert(0, os.path.join(ROOT, 'evaluation'))
import sim
from ecm import identify
from build_models import residual_map
from confirm2_runs import GRID_R, GRID_Q, decimate, run_segment_s0
from r4_st_drivefit import tune

CFG = {'um': ('confirm_segments', 'confirm_runs_um', 'confirm_models_um', 2.5, ['DST', 'FUDS', 'UDDS', 'WLTS', 'US06']),
       'hg2': ('confirm_segments', 'confirm_runs_hg2', 'confirm_models_hg2', 3.0, ['UDDS', 'HWFET', 'LA92', 'US06']),
       'pa': ('confirm2_segments', 'confirm2_runs_pa', 'confirm2_models_pa', 2.9, None),
       'inr': ('confirm3_segments', 'confirm3_runs_inr', 'confirm3_models_inr', 2.0, ['DST', 'FUDS', 'US06', 'BJDST']),
       's30': ('confirm3_segments', 'confirm3_runs_s30', 'confirm3_models_s30', 3.0, ['UDDS', 'HWFET', 'LA92', 'US06'])}


def prof(key, s):
    return s['profile'].split('_')[0] if key == 'inr' else s['profile']


def main(key, scen='nominal'):
    """scen in nominal / drift / off2x. For a stress scenario only the test-profile records of each fold are
    generated (with the fault of experiments/stress_runs.py); model fitting and EKF tuning stay nominal."""
    import stress_runs as SR
    fault = {'nominal': SR._nominal, 'drift': SR.corrupt_drift, 'off2x': SR.corrupt_off2x}[scen]
    sf, rf, mf, qnom, folds = CFG[key]
    sim.B_MAX = 0.025 * qnom / 1.1
    segs = {f"{s['cell']}|{s['temp']}|{s['profile']}": s for s in pickle.load(open(f'{ROOT}/data/proc/{sf}.pkl', 'rb'))[key]}
    orig = pickle.load(open(f'{ROOT}/results/{mf}.pkl', 'rb'))
    seeds = {}
    for r in pickle.load(open(f'{ROOT}/results/{rf}.pkl', 'rb')):
        if r['mode'] == 'anchor':
            seeds.setdefault(r['seg'], int(r['run'].split('-')[0]))
    recs = [(g, segs[g], seeds[g]) for g in seeds]
    folds = folds or sorted({prof(key, s) for _, s, _ in recs})
    log, fits = [], {}
    for p in folds:
        runs, tunes = [], {}
        for g, s, seed in recs:
            T, qp = s['temp'], prof(key, s)
            if scen != 'nominal' and qp != p:
                continue
            excl = tuple(sorted({p, qp}))
            base_m, base_tu = orig['models'][T], orig['tune'][T]
            if (T, excl) not in fits:
                fit = [x for _, x, _ in recs if x['temp'] == T and prof(key, x) not in excl]
                if len(fit) < 2:
                    fits[(T, excl)] = None
                    log.append(f'T={T} excl={excl} fit records={len(fit)} -> characterisation model')
                else:
                    m, rmse = identify(fit, base_m.soc_grid, base_m.ocv, base_m.Q)
                    m.fit_rmse = float(rmse); m.sig_edges, m.sig_vals = residual_map(m, fit)
                    fits[(T, excl)] = m
                    log.append(f'T={T} excl={excl} n={len(fit)} R0={m.R0*1e3:.1f} R1={m.R1*1e3:.1f} tau1={m.tau1} '
                               f'R2={m.R2*1e3:.1f} tau2={m.tau2} fit={rmse*1e3:.1f}mV (char model fit {base_m.fit_rmse*1e3:.1f}mV)')
                print(log[-1], flush=True)
            m = fits[(T, excl)]
            if m is None:
                m, tu = base_m, {k: base_tu[k] for k in ('r', 'q_soc')}
            else:
                if (p, T) not in tunes:
                    mt = fits.get((T, (p,)))
                    fit_p = [x for _, x, _ in recs if x['temp'] == T and prof(key, x) != p]
                    tunes[(p, T)] = tune(mt if mt is not None else m, fit_p)[0] if len(fit_p) >= 2 else \
                        {k: base_tu[k] for k in ('r', 'q_soc')}
                    log.append(f'fold={p} T={T} tune r={np.sqrt(tunes[(p, T)]["r"])*1e3:.0f}mV q={tunes[(p, T)]["q_soc"]:g}')
                tu = tunes[(p, T)]
            sim.corrupt = fault
            rs = run_segment_s0(s, m, tu) if key == 'inr' else sim.run_segment(s, m, m.fit_rmse, seed, 20, tu)
            sim.corrupt = SR._nominal
            for r in rs:
                r['model_cell'] = f'fold={p}'; r['seg'] = g
            runs += rs
        sfx = '' if scen == 'nominal' else f'_{scen}'
        pickle.dump(runs, open(f'{ROOT}/results/r4_df_{key}_{p}{sfx}.pkl', 'wb'))
        print(key, 'fold', p, 'records', len(recs), flush=True)
        del runs
    open(f'{ROOT}/results/r4_df_{key}_log' + ('' if scen == 'nominal' else f'_{scen}') + '.txt', 'w').write('\n'.join(log) + '\n')


if __name__ == '__main__':
    main(*sys.argv[1:])
