"""Envelope components (Amendment 10 development), paired with the existing runs (identical seeds and draws)."""
import sys, os, pickle, json, numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', 'src'))
sys.path.insert(0, os.path.dirname(__file__))
sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', 'baselines'))
import sim
from envelope_parts import run_segment_parts as run_segment_aekf

def main(key):
    out = []
    if key == 'a123':
        segs = pickle.load(open('data/proc/calce_segments.pkl', 'rb')); M = pickle.load(open('data/proc/calce_models.pkl', 'rb'))
        tune = json.load(open('results/reference_ekf_tuning.json')) if os.path.exists('results/reference_ekf_tuning.json') else json.load(open('results/ekf_tuning.json'))
        sim.B_MAX = 0.025
        for A, B in [('A123-007', 'A123-008'), ('A123-008', 'A123-007')]:
            kw = dict(r=tune[A]['r'], q_soc=tune[A]['q_soc'])
            for i, s in enumerate(x for x in segs if x['cell'] == B):
                rs = run_segment_aekf(s, M[(A, s['temp'])], 1000 + i, 20, kw)
                for r in rs: r['model_cell'] = A
                out += rs
    elif key in ('um', 'hg2'):
        segs = pickle.load(open('data/proc/confirm_segments.pkl', 'rb'))[key]
        mt = pickle.load(open(f'results/confirm_models_{key}.pkl', 'rb'))
        sim.B_MAX = 0.025 * {'um': 2.5, 'hg2': 3.0}[key] / 1.1
        for i, s in enumerate(segs):
            if key == 'hg2' and s['V'][0] < 4.15: continue
            tu = mt['tune'][s['temp']]
            out += run_segment_aekf(s, mt['models'][s['temp']], 9000 + i, 20, dict(r=tu['r'], q_soc=tu['q_soc']))
    elif key in ('inr', 's30'):
        segs = pickle.load(open('data/proc/confirm3_segments.pkl', 'rb'))[key]
        if key == 's30': segs = [s for s in segs if s['V'][0] >= 4.15]
        mt = pickle.load(open(f'results/confirm3_models_{key}.pkl', 'rb'))
        sim.B_MAX = 0.025 * {'inr': 2.0, 's30': 3.0}[key] / 1.1
        for i, s in enumerate(segs):
            tu = mt['tune'][s['temp']]
            if key == 'inr':
                out += run_segment_aekf(s, mt['models'][s['temp']], 7777, 20, tu, anchor_s0=s['soc'][0], anchor_seed=7777)
            else:
                out += run_segment_aekf(s, mt['models'][s['temp']], 11000 + i, 20, tu)
    else:
        segs = pickle.load(open('data/proc/confirm2_segments.pkl', 'rb'))[key]
        mt = pickle.load(open(f'results/confirm2_models_{key}.pkl', 'rb'))
        sim.B_MAX = 0.025 * {'a26': 2.5, 'pa': 2.9, 'st': 49}[key] / 1.1
        for i, s in enumerate(segs):
            tu = mt['tune'][s['temp']]
            if key == 'st':
                out += run_segment_aekf(s, mt['models'][s['temp']], 7777, 20, tu, anchor_s0=s['soc'][0], anchor_seed=7777)
            else:
                out += run_segment_aekf(s, mt['models'][s['temp']], 7000 + i, 20, tu)
    pickle.dump(out, open(f'results/parts_runs_{key}.pkl', 'wb'))
    print(key, len(out), flush=True)

if __name__ == '__main__':
    main(sys.argv[1])
