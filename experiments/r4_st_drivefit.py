"""Round 4 (EXPLORATORY, A5): Stanford runs with the ECM identified on drive data, nested per fold.

For LOPO fold p and record q, the estimator model M(p, q) is identified on the drive profiles excluding p and q
(excluding only p when q = p), so every calibration and test record is out-of-sample for its own model and the
test profile never enters any model of its fold. Same OCV (GITT discharge branch), same capacity, same identify()
grid as the original pipeline. Residual map from the fit profiles. EKF noise (r, q_soc) chosen on the same grid as
the original build(), by anchor-mode SOC RMSE on the fit profiles averaged to 10 s (4 seeds).
Runs: run_segment_s0 (anchor at known start SOC, seed 7777), i.e. identical sensor corruption to the original
runs. Each run carries model_cell = 'fold=<p>'.
"""
import sys, os, pickle, itertools, numpy as np
ROOT = os.path.join(os.path.dirname(__file__), '..')
sys.path.insert(0, os.path.join(ROOT, 'src')); sys.path.insert(0, os.path.dirname(__file__))
import sim
from ecm import identify
from build_models import residual_map
from confirm2_runs import GRID_R, GRID_Q, decimate, run_segment_s0

sim.B_MAX = 0.025 * 49 / 1.1


def tune(m, fit):
    best = None
    dec = [decimate(s, 10) for s in fit]
    for r, q in itertools.product(GRID_R, GRID_Q):
        e = []
        for s in dec:
            Im, Vm, _, _ = sim.corrupt(s, np.random.default_rng(77), 4)
            soc, *_ = sim.ekf_batch(m, Im, Vm, s['dt'], np.full(4, s['soc'][0]), np.full(4, 1e-6), r=r, q_soc=q)
            e.append((soc - s['soc'][:, None]).ravel())
        rm = float(np.sqrt(np.mean(np.concatenate(e) ** 2)))
        if best is None or rm < best[0]:
            best = (rm, r, q)
    return dict(r=best[1], q_soc=best[2]), best[0]


def main():
    segs = pickle.load(open(f'{ROOT}/data/proc/confirm2_segments.pkl', 'rb'))['st']
    base = pickle.load(open(f'{ROOT}/results/confirm2_models_st.pkl', 'rb'))['models'][25]
    profs = [s['profile'] for s in segs]
    cache, runs, log = {}, [], []
    for p in profs:
        for s in segs:
            q = s['profile']
            excl = tuple(sorted({p, q}))
            if excl not in cache:
                fit = [x for x in segs if x['profile'] not in excl]
                m, rmse = identify(fit, base.soc_grid, base.ocv, base.Q)
                m.fit_rmse = float(rmse); m.sig_edges, m.sig_vals = residual_map(m, fit)
                tu, trm = tune(m, fit)
                cache[excl] = (m, tu)
                line = (f'excl={excl} R0={m.R0*1e3:.2f} R1={m.R1*1e3:.2f} tau1={m.tau1} R2={m.R2*1e3:.2f} tau2={m.tau2} '
                        f'fit={rmse*1e3:.1f}mV r={np.sqrt(tu["r"])*1e3:.0f}mV q={tu["q_soc"]:g} tuneRMSE={trm*100:.2f}%')
                print(line, flush=True); log.append(line)
            m, tu = cache[excl]
            rs = run_segment_s0(s, m, tu)
            for r in rs:
                r['model_cell'] = f'fold={p}'; r['seg'] = f"{s['cell']}|{s['temp']}|{s['profile']}"
            runs += rs
            print('fold', p, 'record', q, len(rs), flush=True)
    pickle.dump(runs, open(f'{ROOT}/results/r4_st_drivefit_runs.pkl', 'wb'))
    pickle.dump({k: v for k, v in cache.items()}, open(f'{ROOT}/results/r4_st_drivefit_models.pkl', 'wb'))
    open(f'{ROOT}/results/r4_st_drivefit_log.txt', 'w').write('\n'.join(log) + '\n')


if __name__ == '__main__':
    main()
