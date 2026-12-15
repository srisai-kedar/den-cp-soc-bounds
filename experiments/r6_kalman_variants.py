"""Round 6 (pre-registered, ANALYSIS_PLAN.round6.md): Kalman-filter variants on all eight groups.

Every run reuses the exact corruption seeds, start modes and models of the original runs, so a variant
changes only the filter and/or its noise tuning. Variants:
  ekf_orig  : EKF, original RMSE tuning (reproduction gate: must equal the archived s_hat exactly)
  ekf_nees  : EKF, noise tuned on the original tuning records for consistency (|ln mean NEES| -> min)
  ukf_rmse  : UKF, tuned like the original EKF (min SOC RMSE, original grid)
  ukf_nees  : UKF, consistency tuning (extended grid)
Usage: python experiments/r6_kalman_variants.py <variant> <group>
Output: results/r6_runs_<variant>_<group>.pkl, results/r6_tune_<variant>_<group>.json
"""
import sys, os, json, pickle, itertools, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.join(HERE, '..')
sys.path.insert(0, os.path.join(ROOT, 'src')); sys.path.insert(0, HERE)
os.chdir(ROOT)
import sim, ecm, ukf
from sim import run_segment

GRID_R = [0.02 ** 2, 0.04 ** 2, 0.08 ** 2, 0.16 ** 2, 0.32 ** 2]                     # original
GRID_Q = [1e-9, 1e-8, 3e-8, 1e-7]
EXT_R = [0.01 ** 2, 0.02 ** 2, 0.04 ** 2, 0.08 ** 2, 0.16 ** 2, 0.32 ** 2]           # pre-registered extension
EXT_Q = [1e-9, 1e-8, 1e-7, 1e-6, 1e-5, 1e-4]
VARIANTS = {'ekf_orig': ('ekf', None), 'ekf_nees': ('ekf', 'nees'), 'ukf_rmse': ('ukf', 'rmse'), 'ukf_nees': ('ukf', 'nees')}
FILT = {'ekf': ecm.ekf_batch, 'ukf': ukf.ukf_batch}
FILT_G = {'ekf': None, 'ukf': ukf.ukf_batch}   # grid tuning: per-column (B,) arrays for q_soc and r
QNOM = {'um': 2.5, 'hg2': 3.0, 'a26': 2.5, 'pa': 2.9, 'st': 49, 'inr': 2.0, 's30': 3.0}


def ekf_batch_g(m, I, V, dt, s0, P0, q_soc=1e-9, q_v=1e-7, r=1e-4, return_gain=True):
    """ecm.ekf_batch with per-column q_soc and r ((B,) arrays); otherwise line-for-line identical."""
    N, B = I.shape
    x = np.zeros((B, 3)); x[:, 0] = s0
    P = np.zeros((B, 3, 3)); P[:, 0, 0] = P0; P[:, 1, 1] = P[:, 2, 2] = 1e-4
    Qn = np.zeros((B, 3, 3)); Qn[:, 0, 0] = q_soc; Qn[:, 1, 1] = Qn[:, 2, 2] = q_v
    r = np.broadcast_to(np.asarray(r, float), (B,))
    soc = np.empty((N, B)); Ps = np.empty((N, B)); KH = np.empty((N, B)); Ks = np.empty((N, B))
    dt = np.broadcast_to(np.asarray(dt, float), (N,))
    for k in range(N):
        a1, a2 = np.exp(-dt[k] / m.tau1), np.exp(-dt[k] / m.tau2)
        F = np.diag([1.0, a1, a2])
        x[:, 0] = x[:, 0] + I[k] * dt[k] / (3600 * m.Q)
        x[:, 1] = a1 * x[:, 1] + m.R1 * (1 - a1) * I[k]
        x[:, 2] = a2 * x[:, 2] + m.R2 * (1 - a2) * I[k]
        P = F @ P @ F.T + Qn
        s = np.clip(x[:, 0], 0.0, 1.0)
        H = np.stack([m.docv(s), np.ones(B), np.ones(B)], 1)
        yhat = m.ocv_at(s) + m.R0 * I[k] + x[:, 1] + x[:, 2]
        PHt = np.einsum('bij,bj->bi', P, H)
        S = np.einsum('bi,bi->b', H, PHt) + r
        K = PHt / S[:, None]
        x = x + K * (V[k] - yhat)[:, None]
        P = P - np.einsum('bi,bj->bij', K, PHt)
        x[:, 0] = np.clip(x[:, 0], -0.05, 1.05)
        soc[k] = x[:, 0]; Ps[k] = P[:, 0, 0]; KH[k] = K[:, 0] * H[:, 0]; Ks[k] = K[:, 0]
    return soc, Ps, KH, Ks


def _filter_grid(filt, m, Im, Vm, dt, s0, P0, rq):
    """Run filter `filt` for every (r, q_soc) in rq on the same corrupted batch: columns tiled over the grid.
    Noise parameters enter only through Qn and r, applied per column; columns are independent."""
    N, B = Im.shape; G = len(rq)
    I = np.tile(Im, (1, G)); V = np.tile(Vm, (1, G))
    r = np.repeat([a for a, _ in rq], B); q = np.repeat([b for _, b in rq], B)
    soc, P, _, _ = filt(m, I, V, dt, np.tile(s0, G), np.tile(P0, G), q_soc=q, r=r)
    return soc.reshape(N, G, B), P.reshape(N, G, B)


def tune_on(records, model_of, seed, crit, filt_name):
    """Same records, seeds, 4 runs per record, start modes and scored points as the original tuning
    (sim.run_segment with n_seeds=4), evaluated for the whole grid at once."""
    filt = FILT_G[filt_name] or ekf_batch_g
    rq = list(itertools.product(GRID_R, GRID_Q) if crit == 'rmse' else itertools.product(EXT_R, EXT_Q))
    E, PP = [], []
    for seg in records:
        m = model_of(seg); rng = np.random.default_rng(seed); dt = seg['dt']; n = 4
        Im, Vm, b, g = sim.corrupt(seg, rng, n)
        soc, P = _filter_grid(filt, m, Im, Vm, dt, np.ones(n), np.full(n, 1e-6), rq)
        E.append((soc - seg['soc'][:, None, None])[::sim.SUB]); PP.append(P[::sim.SUB])
        per = max(1, n // len(sim.WAKE_FRACS))
        for f in sim.WAKE_FRACS:
            i0 = int(f * len(dt))
            Im, Vm, b, g = sim.corrupt(seg, rng, per); Im, Vm = Im[i0:], Vm[i0:]
            s0 = seg['soc'][i0] + rng.uniform(-sim.D0, sim.D0, per)
            soc, P = _filter_grid(filt, m, Im, Vm, dt[i0:], s0, np.full(per, sim.D0 ** 2 / 3), rq)
            E.append((soc - seg['soc'][i0:][:, None, None])[::sim.SUB]); PP.append(P[::sim.SUB])
    e2 = np.concatenate([(e ** 2).transpose(1, 0, 2).reshape(len(rq), -1) for e in E], 1)
    nees = np.concatenate([((e ** 2) / np.maximum(p, 1e-12)).transpose(1, 0, 2).reshape(len(rq), -1)
                           for e, p in zip(E, PP)], 1)
    rmse = np.sqrt(e2.mean(1)); mn = nees.mean(1)
    key = [(rmse[i], 0.0) if crit == 'rmse' else (abs(np.log(mn[i])), rmse[i]) for i in range(len(rq))]
    i = min(range(len(rq)), key=lambda j: key[j])                       # first minimum in grid order (as before)
    return dict(r=rq[i][0], q_soc=rq[i][1], tune_nees=float(mn[i]), tune_rmse=float(rmse[i]))


def stored_models(key):
    f = {'um': 'confirm_models_um', 'hg2': 'confirm_models_hg2', 'a26': 'confirm2_models_a26', 'pa': 'confirm2_models_pa',
         'st': 'confirm2_models_st', 'inr': 'confirm3_models_inr', 's30': 'confirm3_models_s30'}[key]
    d = pickle.load(open(f'results/{f}.pkl', 'rb'))
    return d['models'], d['tune']


def char_record(key, T):
    if key in ('um', 'hg2'):
        import data_confirm as D
        return (D.um_characterisation if key == 'um' else D.hg2_characterisation)(T)['hppc']
    if key in ('a26', 'pa', 'st'):
        import data_confirm2 as D
        if key == 'st':
            from confirm2_runs import decimate
            return decimate(D.stanford_characterisation()['hppc'], 10)
        return (D.a26_characterisation if key == 'a26' else D.pana_characterisation)(T)['hppc']
    import data_confirm3 as D
    return (D.inr_characterisation if key == 'inr' else D.s30_characterisation)(T)['hppc']


def main(variant, key):
    filt, crit = VARIANTS[variant]
    sim.ekf_batch = FILT[filt]                       # run_segment and run_segment_s0 both call sim.ekf_batch
    tunes_out, runs = {}, []
    if key == 'a123':
        segs = pickle.load(open('data/proc/calce_segments.pkl', 'rb'))
        M = pickle.load(open('data/proc/calce_models.pkl', 'rb'))
        orig = json.load(open('results/ekf_tuning.json'))
        for A, Bc in [('A123-007', 'A123-008'), ('A123-008', 'A123-007')]:
            if crit is None:
                tu = dict(r=orig[A]['r'], q_soc=orig[A]['q_soc'])
            else:
                rec = [s for s in segs if s['cell'] == A and s['temp'] in (0, 25, 50)]
                tu = tune_on(rec, lambda s, A=A: M[(A, s['temp'])], 7, crit, filt)
            tunes_out[A] = tu
            for i, s in enumerate(x for x in segs if x['cell'] == Bc):
                m = M[(A, s['temp'])]
                rs = run_segment(s, m, m.fit_rmse, 1000 + i, 20, dict(r=tu['r'], q_soc=tu['q_soc']))
                for r in rs: r['model_cell'] = A; r['seg'] = f"{Bc}|{s['temp']}|{s['profile']}"
                runs += rs
    else:
        sim.B_MAX = 0.025 * QNOM[key] / 1.1
        models, otune = stored_models(key)
        tunes = {}
        for T in sorted(models):
            if crit is None:
                tunes[T] = dict(r=otune[T]['r'], q_soc=otune[T]['q_soc'])
            else:
                rec = char_record(key, T)
                tunes[T] = tune_on([rec], lambda s, T=T: models[T], 77, crit, filt)
        tunes_out = {str(T): v for T, v in tunes.items()}
        if key in ('um', 'hg2'):
            segs = pickle.load(open('data/proc/confirm_segments.pkl', 'rb'))[key]
            for i, s in enumerate(segs):
                if key == 'hg2' and s['V'][0] < 4.15: continue
                m, tu = models[s['temp']], tunes[s['temp']]
                rs = run_segment(s, m, m.fit_rmse, 9000 + i, 20, dict(r=tu['r'], q_soc=tu['q_soc']))
                for r in rs: r['model_cell'] = s['cell']; r['seg'] = f"{s['cell']}|{s['temp']}|{s['profile']}"
                runs += rs
        else:
            from confirm2_runs import run_segment_s0
            src = 'confirm2_segments' if key in ('a26', 'pa', 'st') else 'confirm3_segments'
            segs = pickle.load(open(f'data/proc/{src}.pkl', 'rb'))[key]
            if key == 's30': segs = [s for s in segs if s['V'][0] >= 4.15]
            s0_mode = key in ('st', 'inr')
            base = {'a26': 7000, 'pa': 7000, 's30': 11000}.get(key)
            for i, s in enumerate(segs):
                m, tu = models[s['temp']], tunes[s['temp']]
                tu = dict(r=tu['r'], q_soc=tu['q_soc'])
                rs = run_segment_s0(s, m, tu) if s0_mode else run_segment(s, m, m.fit_rmse, base + i, 20, tu)
                for r in rs: r['model_cell'] = s['cell']; r['seg'] = f"{s['cell']}|{s['temp']}|{s['profile']}"
                runs += rs
    pickle.dump(runs, open(f'results/r6_runs_{variant}_{key}.pkl', 'wb'))
    json.dump(tunes_out, open(f'results/r6_tune_{variant}_{key}.json', 'w'), indent=1)
    print(variant, key, 'runs', len(runs), tunes_out, flush=True)


if __name__ == '__main__':
    main(sys.argv[1], sys.argv[2])
