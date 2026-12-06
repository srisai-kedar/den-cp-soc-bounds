"""Round 4 CONFIRMATORY run generation (pipeline frozen by the round-4 locked plan).

For group g, temperature T, LOPO fold p (every profile of the group is a fold) and drive record q:
  estimator model = identify() (src/ecm.py) on the group's drive records at T whose profile is neither p nor q's
  profile (only p excluded when q's profile is p), with the OCV curve and capacity of T's characterisation test;
  residual map from the fit records. EKF noise (r, q_soc) chosen once per (fold, T) on the records at T excluding
  p (grid and procedure of experiments/r4_st_drivefit.tune). If fewer than 2 fit records remain, the model is
  identified on T's HPPC test instead and tuned on it (experiments/confirm_runs.build); groups without an HPPC test
  (M50LT) then fail loudly.
Runs: sim.run_segment, 20 corrupted replays per record (anchor at full charge + four wake starts), seed
  SEED_BASE[g] + record index; B_MAX = 0.025 * Q_nominal / 1.1 as in every earlier round.
Scenarios: nominal (all records of every fold), drift and off2x (only the test-profile records of each fold;
  fault forms of experiments/stress_runs.py; fitting and tuning stay nominal).
Output: results/r4c_<g>_<fold>[_<scen>].pkl (runs carry model_cell = 'fold=<p>'), results/r4c_<g>_log[_<scen>].txt.
Groups: tg (Turnigy), pana (Panasonic NCR18650B), murata (Murata VTC6) = primary; m50 (LG M50LT) = secondary;
  um (old UM LFP group) = dry run only, to check that the pipeline reproduces experiments/r4_drivefit_all.py.
"""
import sys, os, pickle, itertools, numpy as np
ROOT = os.path.join(os.path.dirname(__file__), '..')
sys.path.insert(0, os.path.join(ROOT, 'src')); sys.path.insert(0, os.path.dirname(__file__))
import sim
import stress_runs as SR
from ecm import identify
from build_models import residual_map
from r4_st_drivefit import tune
import data_fresh as F
import data_confirm as DC

SEED_BASE = {'tg': 13000, 'pana': 14000, 'murata': 15000, 'm50': 16000, 'um': 9000}


def m50_char(T):
    cs = [F.m50_characterisation(c) for c in ['NMC063', 'NMC068', 'NMC069']]
    return dict(grid=cs[0]['grid'], ocv=np.mean([c['ocv'] for c in cs], 0), Q=float(np.mean([c['Q'] for c in cs])))


def group(g):
    """(segments, characterisation(T), Q_nominal, profile-of-record, cell name)"""
    if g == 'tg':
        return F.tg_segments(), F.tg_characterisation, 5.0
    if g in ('pana', 'murata'):
        return F.umf_segments(g), (lambda T: F.umf_characterisation(g, T)), {'pana': 3.4, 'murata': 3.0}[g]
    if g == 'm50':
        return F.m50_segments(), m50_char, 4.93
    if g == 'um':
        return [s for s in pickle.load(open(f'{ROOT}/data/proc/confirm_segments.pkl', 'rb'))['um']], DC.um_characterisation, 2.5
    raise KeyError(g)


def hppc_model(c):
    from confirm_runs import GRID_R, GRID_Q
    m, rmse = identify([c['hppc']], c['grid'], c['ocv'], c['Q'])
    m.fit_rmse = float(rmse); m.sig_edges, m.sig_vals = residual_map(m, [c['hppc']])
    best = None
    for r, q in itertools.product(GRID_R, GRID_Q):
        e = np.concatenate([x['s_hat'] - x['s_true'] for x in sim.run_segment(c['hppc'], m, m.fit_rmse, 77, 4, dict(r=r, q_soc=q))])
        rm = float(np.sqrt(np.mean(e ** 2)))
        if best is None or rm < best[0]:
            best = (rm, r, q)
    return m, dict(r=best[1], q_soc=best[2])


def main(g, scen='nominal'):
    segs, char, qnom = group(g)
    sim.B_MAX = 0.025 * qnom / 1.1
    fault = {'nominal': SR._nominal, 'drift': SR.corrupt_drift, 'off2x': SR.corrupt_off2x}[scen]
    recs = [(f"{s['cell']}|{s['temp']}|{s['profile']}", s, SEED_BASE[g] + i) for i, s in enumerate(segs)]
    folds = sorted({s['profile'] for _, s, _ in recs})
    chars = {T: char(T) for T in sorted({s['temp'] for _, s, _ in recs})}
    log, fits, fallback = [], {}, {}
    for p in folds:
        runs, tunes = [], {}
        for name, s, seed in recs:
            T, qp = s['temp'], s['profile']
            if scen != 'nominal' and qp != p:
                continue
            c = chars[T]
            excl = tuple(sorted({p, qp}))
            if (T, excl) not in fits:
                fit = [x for _, x, _ in recs if x['temp'] == T and x['profile'] not in excl]
                if len(fit) < 2:
                    fits[(T, excl)] = None
                    log.append(f'T={T} excl={excl} fit records={len(fit)} -> HPPC model')
                else:
                    m, rmse = identify(fit, c['grid'], c['ocv'], c['Q'])
                    m.fit_rmse = float(rmse); m.sig_edges, m.sig_vals = residual_map(m, fit)
                    fits[(T, excl)] = m
                    log.append(f'T={T} excl={excl} n={len(fit)} R0={m.R0*1e3:.1f} R1={m.R1*1e3:.1f} tau1={m.tau1} '
                               f'R2={m.R2*1e3:.1f} tau2={m.tau2} fit={rmse*1e3:.1f}mV')
                print(log[-1], flush=True)
            m = fits[(T, excl)]
            if m is None:
                if T not in fallback:
                    fallback[T] = hppc_model(c)
                m, tu = fallback[T]
            else:
                if (p, T) not in tunes:
                    fit_p = [x for _, x, _ in recs if x['temp'] == T and x['profile'] != p]
                    mt = fits.get((T, (p,)))
                    if len(fit_p) >= 2:
                        tunes[(p, T)] = tune(mt if mt is not None else m, fit_p)[0]
                    else:
                        tunes[(p, T)] = (fallback.setdefault(T, hppc_model(c)))[1]
                    log.append(f'fold={p} T={T} tune r={np.sqrt(tunes[(p, T)]["r"])*1e3:.0f}mV q={tunes[(p, T)]["q_soc"]:g}')
                tu = tunes[(p, T)]
            sim.corrupt = fault
            rs = sim.run_segment(s, m, m.fit_rmse, seed, 20, tu)
            sim.corrupt = SR._nominal
            for r in rs:
                r['model_cell'] = f'fold={p}'; r['seg'] = name
            runs += rs
        sfx = '' if scen == 'nominal' else f'_{scen}'
        pickle.dump(runs, open(f'{ROOT}/results/r4c_{g}_{p}{sfx}.pkl', 'wb'))
        print(g, scen, 'fold', p, 'runs', len(runs), flush=True)
        del runs
    open(f'{ROOT}/results/r4c_{g}_log' + ('' if scen == 'nominal' else f'_{scen}') + '.txt', 'w').write('\n'.join(log) + '\n')


if __name__ == '__main__':
    main(*sys.argv[1:])
