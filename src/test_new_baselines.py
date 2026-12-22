"""Synthetic tests, including one regression test per bug of the withdrawn first version."""
import numpy as np, pandas as pd, new_baselines as B

def mk(nd=200, n=50, sig=.03, seed=0, shift=1.):
    r = np.random.default_rng(seed); s = r.uniform(.2, .8, nd*n)
    return pd.DataFrame(dict(s_true=s, s_hat=s+r.normal(0, sig*shift, nd*n), P=1e-4*r.uniform(.5, 2, nd*n), z=.05,
        seg=np.repeat([f's{i:03d}' for i in range(nd)], n), run_idx=1, mode='anchor'))
ON = dict(aci=B.h_aci, agaci=B.h_agaci, pid=B.h_pid)
cov = lambda t, h: np.mean(np.abs(t.s_hat-t.s_true) <= h)

def test_quantile_ends():
    s = np.arange(1., 11.)
    assert B.q_at(s, 1.) == 0 and B.q_at(s, 1.3) == 0 and B.q_at(s, 0.) == np.inf and B.q_at(s, .5) == 6
def test_no_use_of_current_or_future_truth():
    c, t = mk(seed=1), mk(seed=2); D = B.drives(t); k = 120; t2 = t.copy()
    rows = np.concatenate(D[k:]); t2.iloc[rows, t2.columns.get_loc('s_true')] = 5.
    upto = np.concatenate(D[:k+1])
    for f in ON.values(): assert np.array_equal(f(c, t)[upto], f(c, t2)[upto])
def test_width_constant_within_drive():
    c, t = mk(), mk(seed=3)
    for f in ON.values():
        h = f(c, t); assert all(np.ptp(h[i]) == 0 for i in B.drives(t))
def test_online_recovers_under_shift():
    c, t = mk(), mk(seed=4, shift=2.); assert cov(t, B.h_scp(c, t)) < .65
    last = np.concatenate(B.drives(t)[100:])
    for n, f in ON.items(): assert abs(cov(t.iloc[last], f(c, t)[last]) - .9) < .04, n
def test_no_shift_near_nominal():
    c, t = mk(), mk(seed=5)
    for n, f in {**ON, 'scp': B.h_scp, 'ckf': B.h_ckf}.items(): assert abs(cov(t, f(c, t)) - .9) < .03, n
def test_iekf_differs_from_ckf():
    c, t = mk(), mk(seed=6); assert not np.allclose(B.h_iekf(c, t), B.h_ckf(c, t))
def test_guard_is_max_and_control_matches_width():
    c, t = mk(), mk(seed=7); h = B.h_ckf(c, t); g = B.guard_h(h, c)
    assert np.all(g >= h) and np.allclose(B.guard_h(B.h_scp(c, t), c), B.h_scp(c, t))
    assert abs(B.widen_h(h, g.mean()).mean() - g.mean()) < 1e-9

if __name__ == '__main__':
    for n, f in list(globals().items()):
        if n.startswith('test_'): f(); print('PASS', n)
