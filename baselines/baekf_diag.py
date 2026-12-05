"""Diagnostic for the bias-augmented EKF (Amendment 12, exploratory).

Question: why is the bias-augmented EKF (BA-EKF) no more accurate than the plain EKF on sloped-OCV cells,
where the offset should be observable?
Test: run both filters on identical sensor corruptions of
  (a) the real measured voltage, and
  (b) a model-consistent voltage, i.e. the identified ECM driven by the true current from the true SOC
      (so the only error source is the injected sensor error; the ECM is exact).
If BA-EKF beats the EKF on (b) but not on (a), the bias state is absorbing ECM voltage error.
Also reports the RMS error of the final offset estimate relative to the RMS true offset.
Anchor mode only (s0 = 1), 8 runs per segment, every segment of the group, seed fixed.
"""
import os, sys, pickle, numpy as np, pandas as pd
sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', 'src'))
sys.path.insert(0, os.path.dirname(__file__))
import sim
from ecm import ekf_batch, _rc_response
from baekf import baekf_batch

GROUPS = {  # key: (segments file, models file, qnom for B_MAX, filter)
    'a123': None, 'um': ('confirm_segments', 'confirm_models_um', 2.5), 'hg2': ('confirm_segments', 'confirm_models_hg2', 3.0),
    'a26': ('confirm2_segments', 'confirm2_models_a26', 2.5), 'pa': ('confirm2_segments', 'confirm2_models_pa', 2.9),
    'inr': ('confirm3_segments', 'confirm3_models_inr', 2.0), 's30': ('confirm3_segments', 'confirm3_models_s30', 3.0)}


def load(key):
    if key == 'a123':
        import json
        segs = [s for s in pickle.load(open('data/proc/calce_segments.pkl', 'rb')) if s['cell'] == 'A123-008']
        M = pickle.load(open('data/proc/calce_models.pkl', 'rb')); tu = json.load(open('results/ekf_tuning.json'))['A123-007']
        sim.B_MAX = 0.025
        return [(s, M[('A123-007', s['temp'])], dict(r=tu['r'], q_soc=tu['q_soc'])) for s in segs]
    sf, mf, qn = GROUPS[key]
    segs = pickle.load(open(f'data/proc/{sf}.pkl', 'rb'))[key]
    if key in ('hg2', 's30'): segs = [s for s in segs if s['V'][0] >= 4.15]
    mt = pickle.load(open(f'results/{mf}.pkl', 'rb'))
    sim.B_MAX = 0.025 * qn / 1.1
    out = []
    for s in segs:
        tu = mt['tune'][s['temp']]
        out.append((s, mt['models'][s['temp']], dict(r=tu['r'], q_soc=tu['q_soc'])))
    return out


def model_voltage(seg, m):
    I, dt = seg['I'], seg['dt']
    return m.ocv_at(np.clip(seg['soc'], 0, 1)) + m.R0 * I + m.R1 * _rc_response(I, dt, m.tau1) + m.R2 * _rc_response(I, dt, m.tau2)


def main(key, n=8):
    rows = []
    for i, (s, m, kw) in enumerate(load(key)):
        for src in ('measured', 'model-consistent'):
            seg = s if src == 'measured' else dict(s, V=model_voltage(s, m))
            rng = np.random.default_rng(4242 + i)
            Im, Vm, b, g = sim.corrupt(seg, rng, n)
            s0 = np.full(n, float(s['soc'][0])); P0 = np.full(n, 1e-6)
            e_ekf = ekf_batch(m, Im, Vm, s['dt'], s0, P0, **kw)[0] - s['soc'][:, None]
            sb, Pb, bh = baekf_batch(m, Im, Vm, s['dt'], s0, P0, return_b=True, **kw)
            e_ba = sb - s['soc'][:, None]
            rows.append(dict(group=key, seg=f"{s['temp']}|{s['profile']}", source=src,
                             rmse_ekf=float(np.sqrt(np.mean(e_ekf ** 2))), rmse_baekf=float(np.sqrt(np.mean(e_ba ** 2))),
                             b_rms=float(np.sqrt(np.mean(b ** 2))), bhat_err_rms=float(np.sqrt(np.mean((bh[-1] - b) ** 2)))))
        print(key, i, rows[-2]['rmse_ekf'], rows[-2]['rmse_baekf'], rows[-1]['rmse_ekf'], rows[-1]['rmse_baekf'], flush=True)
    pd.DataFrame(rows).to_csv(f'results/baekf_diag_{key}.csv', index=False)


if __name__ == '__main__':
    main(sys.argv[1])
