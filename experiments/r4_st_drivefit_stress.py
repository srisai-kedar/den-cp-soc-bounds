"""Round 4 (EXPLORATORY): Stanford stress-test runs (drift, off2x) with the drive-identified fold models cached by
experiments/r4_st_drivefit.py. Only the test-profile record of each fold, model excluding that profile, as there."""
import sys, os, pickle
ROOT = os.path.join(os.path.dirname(__file__), '..')
sys.path.insert(0, os.path.join(ROOT, 'src')); sys.path.insert(0, os.path.dirname(__file__))
import sim
import stress_runs as SR
from confirm2_runs import run_segment_s0


def main(scen):
    sim.B_MAX = 0.025 * 49 / 1.1
    segs = pickle.load(open(f'{ROOT}/data/proc/confirm2_segments.pkl', 'rb'))['st']
    cache = pickle.load(open(f'{ROOT}/results/r4_st_drivefit_models.pkl', 'rb'))
    runs = []
    for s in segs:
        p = s['profile']; m, tu = cache[(p,)]
        sim.corrupt = {'drift': SR.corrupt_drift, 'off2x': SR.corrupt_off2x}[scen]
        rs = run_segment_s0(s, m, tu)
        sim.corrupt = SR._nominal
        for r in rs:
            r['model_cell'] = f'fold={p}'; r['seg'] = f"{s['cell']}|{s['temp']}|{s['profile']}"
        runs += rs
        print('st', scen, p, flush=True)
    pickle.dump(runs, open(f'{ROOT}/results/r4_st_drivefit_runs_{scen}.pkl', 'wb'))


if __name__ == '__main__':
    main(sys.argv[1])
