"""Round 5 dry check before Part B is locked: imports, the CALB loader (structure only) and one pass of the run
function on a ROUND-4 Murata record (not CALB), so that code errors surface before the confirmatory run.
No estimator, envelope or interval is run on CALB data."""
import sys, os, pickle, numpy as np
ROOT = os.path.join(os.path.dirname(__file__), '..')
sys.path[:0] = [os.path.join(ROOT, 'src'), os.path.dirname(__file__), os.path.join(ROOT, 'evaluation')]
import data_r5 as D, r5_runs as R, r5_confirm_eval, r5_confirm_tests   # noqa: imports must work
segs = D.calb_segments()
print('CALB records', len(segs), 'by profile', {p: sum(s['profile'] == p for s in segs) for p in D.CALB_PROFILES},
      'soc0 range', round(min(s['soc'][0] for s in segs), 3), round(max(s['soc'][0] for s in segs), 3),
      'soc end range', round(min(s['soc'][-1] for s in segs), 3), round(max(s['soc'][-1] for s in segs), 3))
import data_fresh as F, sim
from r4_st_drivefit import tune
m_segs = F.umf_segments('murata'); c = F.umf_characterisation('murata', m_segs[0]['temp'])
fit = [s for s in m_segs if s is not m_segs[0]][:2]
m = R.model_on(fit, [c]); tu = tune(m, fit)[0]
sim.B_MAX = 0.025 * 3.0 / 1.1
rs = R.run_s0(m_segs[0], m, 1, 20, tu)
print('dry run on a Murata record: runs', len(rs), 'modes', sorted({r['mode'] if 'mode' in r else '?' for r in rs})[:3],
      'finite', all(np.isfinite(r['s_hat']).all() for r in rs))
