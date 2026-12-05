"""Tune the bias-augmented EKF exactly as the EKF was tuned (Amendment 12): same characterization records, same
corruption replay (4 runs, same seeds), same grid of measurement noise r and SOC process noise q_soc, selection by
SOC RMSE; the offset random walk q_b is fixed at 1e-10 A^2/step (an INR sweep showed RMSE insensitive to
q_b in 1e-12..1e-8). Output: results/baekf_tuning.pkl {group: {temp: dict(r, q_soc, rmse)}}."""
import os, sys, pickle, itertools, json, numpy as np
ROOT = os.path.join(os.path.dirname(__file__), '..')
sys.path.insert(0, os.path.join(ROOT, 'src')); sys.path.insert(0, os.path.dirname(__file__))
sys.path.insert(0, os.path.join(ROOT, 'experiments'))
import sim
from baekf import run_segment_baekf

GRID_R = [0.02**2, 0.04**2, 0.08**2, 0.16**2, 0.32**2]
GRID_Q = [1e-9, 1e-8, 3e-8, 1e-7]


def best(records, m, seed):
    out = None
    for r, q in itertools.product(GRID_R, GRID_Q):
        e = np.concatenate([x['a_hat'] - x['s_true'] for rec in records for x in run_segment_baekf(rec, m, seed, 4, dict(r=r, q_soc=q))])
        rm = float(np.sqrt(np.mean(e ** 2)))
        if out is None or rm < out['rmse']: out = dict(r=r, q_soc=q, rmse=rm)
    return out


def main(key):
    res = {}
    if key == 'a123':
        segs = pickle.load(open(f'{ROOT}/data/proc/calce_segments.pkl', 'rb')); M = pickle.load(open(f'{ROOT}/data/proc/calce_models.pkl', 'rb'))
        sim.B_MAX = 0.025
        for cell in ['A123-007', 'A123-008']:
            recs = [s for s in segs if s['cell'] == cell and s['temp'] in (0, 25, 50)]
            # the EKF tuning ran each record with its own temperature's model; mirror that by tuning per record set
            out = None
            for r, q in itertools.product(GRID_R, GRID_Q):
                e = np.concatenate([x['a_hat'] - x['s_true'] for s in recs
                                    for x in run_segment_baekf(s, M[(cell, s['temp'])], 7, 4, dict(r=r, q_soc=q))])
                rm = float(np.sqrt(np.mean(e ** 2)))
                if out is None or rm < out['rmse']: out = dict(r=r, q_soc=q, rmse=rm)
            res[cell] = out; print(key, cell, out, flush=True)
    else:
        import data_confirm as D1, data_confirm2 as D2, data_confirm3 as D3
        from confirm2_runs import decimate
        qn = {'um': 2.5, 'hg2': 3.0, 'a26': 2.5, 'pa': 2.9, 'st': 49, 'inr': 2.0, 's30': 3.0}[key]
        sim.B_MAX = 0.025 * qn / 1.1
        mf = {'um': 'confirm_models_um', 'hg2': 'confirm_models_hg2', 'a26': 'confirm2_models_a26', 'pa': 'confirm2_models_pa',
              'st': 'confirm2_models_st', 'inr': 'confirm3_models_inr', 's30': 'confirm3_models_s30'}[key]
        models = pickle.load(open(f'{ROOT}/results/{mf}.pkl', 'rb'))['models']
        char = {'um': D1.um_characterisation, 'hg2': D1.hg2_characterisation, 'a26': D2.a26_characterisation,
                'pa': D2.pana_characterisation, 'inr': D3.inr_characterisation, 's30': D3.s30_characterisation}
        for T, m in sorted(models.items()):
            if key == 'st':
                hp = decimate(D2.stanford_characterisation()['hppc'], 10)
            else:
                hp = char[key](T)['hppc']
            res[T] = best([hp], m, 77); print(key, T, res[T], flush=True)
    pickle.dump(res, open(f'{ROOT}/results/baekf_tuning_{key}.pkl', 'wb'))


if __name__ == '__main__':
    main(sys.argv[1])
