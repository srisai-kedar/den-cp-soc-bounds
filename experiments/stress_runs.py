"""Fault-form stress test (Amendment 12, exploratory). Test runs are regenerated with a sensor fault whose FORM
differs from the one the envelope and the calibration data assume; the frozen estimator, envelope and methods are
unchanged, and calibration still uses the nominal runs.
  drift : offset ramps linearly over the record from b0 to b1, b0, b1 ~ U(+-B)  (within the datasheet, time-varying)
  off2x : constant offset b ~ U(+-2B)                                      (outside the datasheet; same draws x2)
Same segments, models, tuning and seeds as the nominal runs of each group.
"""
import sys, os, pickle, json, numpy as np
ROOT = os.path.join(os.path.dirname(__file__), '..')
sys.path.insert(0, os.path.join(ROOT, 'src')); sys.path.insert(0, os.path.dirname(__file__))
import sim
from confirm2_runs import run_segment_s0

_nominal = sim.corrupt


def corrupt_drift(seg, rng, B):
    I, V, t = seg['I'], seg['V'], seg['t']
    b0 = rng.uniform(-sim.B_MAX, sim.B_MAX, B); b1 = rng.uniform(-sim.B_MAX, sim.B_MAX, B)
    g = rng.uniform(-sim.G_MAX, sim.G_MAX, B)
    tau = (t - t[0]) / max(t[-1] - t[0], 1e-9)
    Im = (1 + g)[None] * I[:, None] + b0[None] + (b1 - b0)[None] * tau[:, None] + rng.normal(0, sim.SIG_I, (len(I), B))
    Vm = V[:, None] + rng.normal(0, sim.SIG_V, (len(V), B))
    return Im, Vm, b0, g


def corrupt_off2x(seg, rng, B):
    I, V = seg['I'], seg['V']
    b = rng.uniform(-2 * sim.B_MAX, 2 * sim.B_MAX, B)
    g = rng.uniform(-sim.G_MAX, sim.G_MAX, B)
    Im = (1 + g)[None] * I[:, None] + b[None] + rng.normal(0, sim.SIG_I, (len(I), B))
    Vm = V[:, None] + rng.normal(0, sim.SIG_V, (len(V), B))
    return Im, Vm, b, g


def gen(key):
    out = []
    if key == 'a123':
        segs = pickle.load(open(f'{ROOT}/data/proc/calce_segments.pkl', 'rb')); M = pickle.load(open(f'{ROOT}/data/proc/calce_models.pkl', 'rb'))
        tune = json.load(open(f'{ROOT}/results/ekf_tuning.json'))
        sim.B_MAX = 0.025
        for A, B in [('A123-007', 'A123-008'), ('A123-008', 'A123-007')]:
            kw = dict(r=tune[A]['r'], q_soc=tune[A]['q_soc'])
            for i, s in enumerate(x for x in segs if x['cell'] == B):
                m = M[(A, s['temp'])]
                rs = sim.run_segment(s, m, m.fit_rmse, 1000 + i, 20, kw)
                for r in rs: r['model_cell'] = A; r['seg'] = f"{B}|{s['temp']}|{s['profile']}"
                out += rs
        return out
    if key in ('um', 'hg2'):
        segs = pickle.load(open(f'{ROOT}/data/proc/confirm_segments.pkl', 'rb'))[key]
        mt = pickle.load(open(f'{ROOT}/results/confirm_models_{key}.pkl', 'rb')); base, qn = 9000, {'um': 2.5, 'hg2': 3.0}[key]
    elif key in ('inr', 's30'):
        segs = pickle.load(open(f'{ROOT}/data/proc/confirm3_segments.pkl', 'rb'))[key]
        mt = pickle.load(open(f'{ROOT}/results/confirm3_models_{key}.pkl', 'rb')); base, qn = 11000, {'inr': 2.0, 's30': 3.0}[key]
    else:
        segs = pickle.load(open(f'{ROOT}/data/proc/confirm2_segments.pkl', 'rb'))[key]
        mt = pickle.load(open(f'{ROOT}/results/confirm2_models_{key}.pkl', 'rb')); base, qn = 7000, {'a26': 2.5, 'pa': 2.9, 'st': 49}[key]
    sim.B_MAX = 0.025 * qn / 1.1
    if key == 's30': segs = [s for s in segs if s['V'][0] >= 4.15]   # nominal generator enumerated the filtered list
    for i, s in enumerate(segs):
        if key == 'hg2' and s['V'][0] < 4.15: continue                 # hg2 index counts every segment
        m, tu = mt['models'][s['temp']], mt['tune'][s['temp']]
        tu = dict(r=tu['r'], q_soc=tu['q_soc'])
        rs = run_segment_s0(s, m, tu) if key in ('st', 'inr') else sim.run_segment(s, m, m.fit_rmse, base + i, 20, tu)
        for r in rs: r['model_cell'] = s['cell']; r['seg'] = f"{s['cell']}|{s['temp']}|{s['profile']}"
        out += rs
    return out


def main(key, scen):
    sim.corrupt = {'drift': corrupt_drift, 'off2x': corrupt_off2x, 'nominal': _nominal}[scen]
    out = gen(key)
    sim.corrupt = _nominal
    pickle.dump(out, open(f'{ROOT}/results/stress_runs_{scen}_{key}.pkl', 'wb'))
    print(key, scen, len(out), flush=True)


if __name__ == '__main__':
    main(sys.argv[1], sys.argv[2])
