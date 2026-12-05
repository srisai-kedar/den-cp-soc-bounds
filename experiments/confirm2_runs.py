"""v2 confirmatory runs (Amendments 5-7). Builds estimators from characterisation tests only."""
import sys, os, pickle, itertools, numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', 'src'))
import sim
from sim import run_segment
from ecm import identify
from build_models import residual_map
import data_confirm2 as D

GRID_R = [0.02**2, 0.04**2, 0.08**2, 0.16**2, 0.32**2]
GRID_Q = [1e-9, 1e-8, 3e-8, 1e-7]

def decimate(seg, k):
    """k-sample means (used only for the very long Stanford GITT characterisation record)."""
    n = len(seg['t']) // k * k
    f = lambda x: x[:n].reshape(-1, k).mean(1)
    out = dict(seg); out.update(t=f(seg['t']), I=f(seg['I']), V=f(seg['V']), T=f(seg['T']), soc=f(seg['soc']))
    out['dt'] = np.diff(out['t'], prepend=out['t'][0]); out['dt'][0] = np.median(out['dt'][1:])
    return out

def build(c, name):
    hp = c['hppc']
    m, rmse = identify([hp], c['grid'], c['ocv'], c['Q'])
    m.fit_rmse = float(rmse); m.sig_edges, m.sig_vals = residual_map(m, [hp])
    best = None
    for r, q in itertools.product(GRID_R, GRID_Q):
        e = np.concatenate([x['s_hat'] - x['s_true'] for x in run_segment(hp, m, m.fit_rmse, 77, 4, dict(r=r, q_soc=q))])
        rm = float(np.sqrt(np.mean(e ** 2)))
        if best is None or rm < best[0]: best = (rm, r, q)
    print(name, f'Q={m.Q:.3f} R0={m.R0*1e3:.1f} R1={m.R1*1e3:.1f} tau1={m.tau1} fit={rmse*1e3:.1f}mV',
          f'EKF r={np.sqrt(best[1])*1e3:.0f}mV q={best[2]:g} charRMSE={best[0]*100:.2f}%', flush=True)
    return m, dict(r=best[1], q_soc=best[2])

def gen(key, segs, models, tunes, qnom, anchor_from_s0=False):
    sim.B_MAX = 0.025 * qnom / 1.1
    runs = []
    for i, s in enumerate(segs):
        m, tu = models[s['temp']], tunes[s['temp']]
        if anchor_from_s0:
            s = dict(s); s['soc'] = s['soc']           # run_segment anchors at s0=1; shift handled below
        rs = run_segment_s0(s, m, tu) if anchor_from_s0 else run_segment(s, m, m.fit_rmse, 7000 + i, 20, tu)
        for r in rs: r['model_cell'] = s['cell']; r['seg'] = f"{s['cell']}|{s['temp']}|{s['profile']}"
        runs += rs
        print(key, s['temp'], s['profile'], len(rs), flush=True)
    pickle.dump(runs, open(f'results/confirm2_runs_{key}.pkl', 'wb'))

def run_segment_s0(seg, m, tu):
    """Anchor at the known start SOC (Stanford): identical to sim.run_segment except s0 = seg['soc'][0]."""
    rng = np.random.default_rng(7777)
    out = []; dt = seg['dt']; n = 20
    Im, Vm, b, g = sim.corrupt(seg, rng, n)
    s0 = np.full(n, seg['soc'][0])
    soc, P, KH, Ks = sim.ekf_batch(m, Im, Vm, dt, s0, np.full(n, 1e-6), **tu)
    z = sim.envelopes(KH, np.abs(Ks), Im, dt, m.Q, np.zeros(n), m.fit_rmse, sim.sigmap(m, soc))
    out += sim._pack(seg, 0, soc, P, z, Im, Vm, b, g, 'anchor', 7777)
    per = n // len(sim.WAKE_FRACS)
    for j, f in enumerate(sim.WAKE_FRACS):
        i0 = int(f * len(dt))
        Im, Vm, b, g = sim.corrupt(seg, rng, per); Im, Vm = Im[i0:], Vm[i0:]
        s0 = seg['soc'][i0] + rng.uniform(-sim.D0, sim.D0, per)
        soc, P, KH, Ks = sim.ekf_batch(m, Im, Vm, dt[i0:], s0, np.full(per, sim.D0 ** 2 / 3), **tu)
        z = sim.envelopes(KH, np.abs(Ks), Im, dt[i0:], m.Q, np.full(per, sim.D0), m.fit_rmse, sim.sigmap(m, soc))
        out += sim._pack(seg, i0, soc, P, z, Im, Vm, b, g, f'wake{f}', 777700 + j)
    return out

def main(key):
    segs = pickle.load(open('data/proc/confirm2_segments.pkl', 'rb'))
    if key == 'st':
        c = D.stanford_characterisation(); c['hppc'] = decimate(c['hppc'], 10)
        sim.B_MAX = 0.025 * 49 / 1.1
        m, tu = build(c, 'st 25')
        pickle.dump(dict(models={25: m}, tune={25: tu}), open('results/confirm2_models_st.pkl', 'wb'))
        gen('st', segs['st'], {25: m}, {25: tu}, 49, anchor_from_s0=True)
    elif key == 'pa':
        sim.B_MAX = 0.025 * 2.9 / 1.1
        models, tunes = {}, {}
        for T in D.PA_T:
            models[T], tunes[T] = build(D.pana_characterisation(T), f'pa {T}')
        pickle.dump(dict(models=models, tune=tunes), open('results/confirm2_models_pa.pkl', 'wb'))
        gen('pa', segs['pa'], models, tunes, 2.9)
    elif key == 'a26':
        sim.B_MAX = 0.025 * 2.5 / 1.1
        models, tunes = {}, {}
        for T in sorted({s['temp'] for s in segs['a26']}):
            models[T], tunes[T] = build(D.a26_characterisation(T), f'a26 {T}')
        pickle.dump(dict(models=models, tune=tunes), open('results/confirm2_models_a26.pkl', 'wb'))
        gen('a26', segs['a26'], models, tunes, 2.5)

if __name__ == '__main__':
    main(sys.argv[1])
