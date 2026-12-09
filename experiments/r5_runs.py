"""Round 5 CONFIRMATORY run generation for CALB L148N58A (frozen by ANALYSIS_PLAN.round5.partB.md).

Folds: leave-one-profile-out over the drive cycles present (WLTP, UDDS, US06). For fold p, temperature T and drive
record q of cell c:
  estimator model = identify() (src/ecm.py) on the drive records at T of every OTHER cell whose profile is not p, with
  OCV = mean of those cells' pseudo-OCV curves at T and Q = mean of their C/20 capacities at T (a capacity table from
  sister cells; the reference SOC uses the cell's own capacity). Calibration and test records are treated alike, and
  no model ever sees the record it estimates, its cell, or the held-out profile.
  residual map: from the fit records. EKF noise (r, q_soc): chosen once per (fold, T) with the round-4 procedure
  (experiments/r4_st_drivefit.tune) on the drive records at T whose profile is not p, using the model identified on
  all cells' records at T whose profile is not p.
Runs: run_s0 below = sim.run_segment with the anchor at the record's known start SOC (as confirm2_runs.run_segment_s0,
  but seeded per record): 20 corrupted replays per record (anchor + four wake starts), seed 17000 + record index; B_MAX = 0.025 * 58 / 1.1 A as in every round.
Scenarios: nominal (all records of every fold), drift and off2x (only the test-profile records of each fold; fault
  forms of experiments/stress_runs.py; fitting and tuning stay nominal).
Output: results/r5c_calb_<fold>[_<scen>].pkl, results/r5c_calb_log[_<scen>].txt.
Usage: python experiments/r5_runs.py [nominal|drift|off2x]
"""
import sys, os, pickle, numpy as np
ROOT = os.path.join(os.path.dirname(__file__), '..')
sys.path.insert(0, os.path.join(ROOT, 'src')); sys.path.insert(0, os.path.dirname(__file__))
import sim
import stress_runs as SR
from ecm import identify
from build_models import residual_map
from r4_st_drivefit import tune
import data_r5 as D

SEED_BASE, QNOM = 17000, 58.0


def run_s0(seg, m, seed, n, tu):
    rng = np.random.default_rng(seed); out = []; dt = seg['dt']
    Im, Vm, b, g = sim.corrupt(seg, rng, n)
    s0 = np.full(n, seg['soc'][0])
    soc, P, KH, Ks = sim.ekf_batch(m, Im, Vm, dt, s0, np.full(n, 1e-6), **tu)
    z = sim.envelopes(KH, np.abs(Ks), Im, dt, m.Q, np.zeros(n), m.fit_rmse, sim.sigmap(m, soc))
    out += sim._pack(seg, 0, soc, P, z, Im, Vm, b, g, 'anchor', seed)
    per = max(1, n // len(sim.WAKE_FRACS))
    for j, f in enumerate(sim.WAKE_FRACS):
        i0 = int(f * len(dt))
        Im, Vm, b, g = sim.corrupt(seg, rng, per); Im, Vm = Im[i0:], Vm[i0:]
        s0 = seg['soc'][i0] + rng.uniform(-sim.D0, sim.D0, per)
        soc, P, KH, Ks = sim.ekf_batch(m, Im, Vm, dt[i0:], s0, np.full(per, sim.D0 ** 2 / 3), **tu)
        z = sim.envelopes(KH, np.abs(Ks), Im, dt[i0:], m.Q, np.full(per, sim.D0), m.fit_rmse, sim.sigmap(m, soc))
        out += sim._pack(seg, i0, soc, P, z, Im, Vm, b, g, f'wake{f}', seed * 100 + j)
    return out


def model_on(fit, chars):
    grid = chars[0]['grid']
    m, rmse = identify(fit, grid, np.mean([c['ocv'] for c in chars], 0), float(np.mean([c['Q'] for c in chars])))
    m.fit_rmse = float(rmse); m.sig_edges, m.sig_vals = residual_map(m, fit)
    return m


def main(scen='nominal'):
    segs = D.calb_segments()
    sim.B_MAX = 0.025 * QNOM / 1.1
    fault = {'nominal': SR._nominal, 'drift': SR.corrupt_drift, 'off2x': SR.corrupt_off2x}[scen]
    recs = [(f"{s['cell']}|{s['temp']}|{s['profile']}", s, SEED_BASE + i) for i, s in enumerate(segs)]
    chars = {(s['cell'], s['temp']): D.calb_characterisation(s['cell'][5:], s['temp']) for _, s, _ in recs}
    folds = sorted({s['profile'] for _, s, _ in recs})
    log = [f'records={len(recs)} folds={folds} by T: ' + str({T: sum(s["temp"] == T for _, s, _ in recs) for T in D.CALB_T})]
    print(log[-1], flush=True)
    sfx = '' if scen == 'nominal' else f'_{scen}'
    for p in folds:
        runs, models, tunes = [], {}, {}
        for name, s, seed in recs:
            T, c = s['temp'], s['cell']
            if scen != 'nominal' and s['profile'] != p:
                continue
            if (T, c) not in models:
                fit = [x for _, x, _ in recs if x['temp'] == T and x['profile'] != p and x['cell'] != c]
                cs = sorted({x['cell'] for x in fit})
                m = model_on(fit, [chars[(k, T)] for k in cs])
                models[(T, c)] = m
                log.append(f'fold={p} T={T} cell={c} n={len(fit)} Q={m.Q:.2f} R0={m.R0*1e3:.2f} R1={m.R1*1e3:.2f} '
                           f'tau1={m.tau1} R2={m.R2*1e3:.2f} tau2={m.tau2} fit={m.fit_rmse*1e3:.1f}mV')
                print(log[-1], flush=True)
            if T not in tunes:
                fit_p = [x for _, x, _ in recs if x['temp'] == T and x['profile'] != p]
                mt = model_on(fit_p, [chars[(k, T)] for k in sorted({x['cell'] for x in fit_p})])
                tunes[T] = tune(mt, fit_p)[0]
                log.append(f'fold={p} T={T} tune r={np.sqrt(tunes[T]["r"])*1e3:.1f}mV q={tunes[T]["q_soc"]:g}')
                print(log[-1], flush=True)
            sim.corrupt = fault
            rs = run_s0(s, models[(T, c)], seed, 20, tunes[T])
            sim.corrupt = SR._nominal
            for r in rs:
                r['model_cell'] = f'fold={p}'; r['seg'] = name
            runs += rs
        pickle.dump(runs, open(f'{ROOT}/results/r5c_calb_{p}{sfx}.pkl', 'wb'))
        print('calb', scen, 'fold', p, 'runs', len(runs), flush=True)
        del runs
    open(f'{ROOT}/results/r5c_calb_log{sfx}.txt', 'w').write('\n'.join(log) + '\n')


if __name__ == '__main__':
    main(*sys.argv[1:])
