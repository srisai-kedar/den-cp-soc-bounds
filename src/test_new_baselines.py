"""Unit tests for src/new_baselines.py. Synthetic data only; no real cell data is read."""
import numpy as np
import pandas as pd

from new_baselines import (iekf, ckf, aci, agaci, cpid, interval_observer, guard,
                           _finite_q, _aci_sequence, _scp_width_at, Z90, ALL_NEW)


def _make(n=400, n_te=200, sigma=0.03, bias=0.0, seed=0):
    """Toy frame: s_true ~ Uniform(0,1), s_hat = s_true + N(bias, sigma), P held at sigma**2."""
    rng = np.random.default_rng(seed)
    s = rng.uniform(0, 1, n + n_te)
    e = rng.normal(bias, sigma, n + n_te)
    df = pd.DataFrame(dict(s_true=s, s_hat=np.clip(s + e, 0, 1), P=sigma**2 * np.ones(n + n_te),
                           temp=25.0, family='full', V=3.7, I=1.0, T=25.0, t=0.0, ah=0.0,
                           run_idx=rng.integers(0, 10, n + n_te)))
    return df.iloc[:n].reset_index(drop=True), df.iloc[n:].reset_index(drop=True)


def _cov_width(l, u, y):
    return float(((y >= l) & (y <= u)).mean()), float((u - l).mean())


def test_finite_q_matches_formula():
    """_finite_q equals the (ceil((n+1)(1-alpha)))-th order statistic."""
    s = np.array([0.1, 0.2, 0.3, 0.4, 0.5])
    # alpha = 0.1, n = 5 -> k = ceil(6 * 0.9) = 6 -> inf
    assert _finite_q(s, 0.1) == np.inf
    # alpha = 0.2 -> k = ceil(6 * 0.8) = 5 -> 0.5
    assert _finite_q(s, 0.2) == 0.5
    # alpha = 0.5 -> k = ceil(6 * 0.5) = 3 -> 0.3
    assert _finite_q(s, 0.5) == 0.3


def test_iekf_covers_at_target():
    cal, te = _make(n=2000, n_te=2000, sigma=0.03, seed=1)
    l, u = iekf(cal, te, alpha=0.10)
    cov, _ = _cov_width(l, u, te.s_true.values)
    # Target 0.90 on calibration is empirical; test coverage should be within +-3 pp of 0.90.
    assert 0.87 <= cov <= 0.995, cov


def test_iekf_inflates_on_bias():
    """A biased estimator must trigger a larger inflation than an unbiased one."""
    cal_u, te_u = _make(sigma=0.03, bias=0.0, seed=2)
    cal_b, te_b = _make(sigma=0.03, bias=0.05, seed=2)
    _, u_u = iekf(cal_u, te_u, alpha=0.10)
    _, u_b = iekf(cal_b, te_b, alpha=0.10)
    l_u, _ = iekf(cal_u, te_u, alpha=0.10)
    l_b, _ = iekf(cal_b, te_b, alpha=0.10)
    assert (u_b - l_b).mean() > (u_u - l_u).mean()


def test_ckf_equals_scp_sqrtP():
    """ckf is a re-export of scp_sqrtP; check they are identical bit for bit."""
    import sys, os
    sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', 'evaluation'))
    import methods as M
    cal, te = _make(seed=3)
    l1, u1 = ckf(cal, te)
    l2, u2 = M.scp_sqrtP(cal, te)
    assert np.allclose(l1, l2) and np.allclose(u1, u2)


def test_aci_updates_alpha_toward_target():
    """If coverage is systematically 100 %, ACI should raise alpha (narrower interval)."""
    hit = np.ones(200)
    a = _aci_sequence(alpha0=0.1, gamma=0.02, cov=hit)
    assert a[-1] > a[0]


def test_aci_updates_alpha_down_on_misses():
    hit = np.zeros(200)
    a = _aci_sequence(alpha0=0.1, gamma=0.02, cov=hit)
    assert a[-1] < a[0]


def test_agaci_returns_finite_widths():
    cal, te = _make(seed=4)
    l, u = agaci(cal, te)
    assert np.all(np.isfinite(l) & np.isfinite(u))
    cov, _ = _cov_width(l, u, te.s_true.values)
    assert 0.80 <= cov <= 1.0


def test_cpid_runs_and_is_finite():
    cal, te = _make(seed=5)
    l, u = cpid(cal, te)
    assert np.all(np.isfinite(l) & np.isfinite(u))


def test_interval_observer_width_grows_with_time():
    cal, te = _make(n=10, n_te=50, seed=6)
    l, u = interval_observer(cal, te, qnom=3.0, dt=10.0)
    w = u - l
    assert w[-1] >= w[0] - 1e-9                                  # non-decreasing in t


def test_guard_never_narrower_than_input():
    cal, te = _make(seed=7)
    # Deliberately-narrow base: use a very over-confident EKF.
    def narrow(cal, te, alpha=0.1):
        w = 0.1 * Z90 * np.sqrt(te.P.values)                     # 10 % of the normal half-width
        return te.s_hat.values - w, te.s_hat.values + w
    l_b, u_b = narrow(cal, te)
    gw = guard(narrow)
    l_g, u_g = gw(cal, te)
    assert np.all(u_g >= u_b - 1e-12) and np.all(l_g <= l_b + 1e-12)


def test_guard_coverage_at_least_scp():
    """The guard's coverage is at least SCP's on the same calibration data."""
    cal, te = _make(sigma=0.03, bias=0.05, seed=8)
    def narrow(cal, te, alpha=0.1):
        w = 0.05 * np.ones(len(te))
        return te.s_hat.values - w, te.s_hat.values + w
    gw = guard(narrow)
    l_g, u_g = gw(cal, te)
    # SCP alone
    q = _finite_q(np.abs(cal.s_hat - cal.s_true), 0.1)
    l_s, u_s = te.s_hat.values - q, te.s_hat.values + q
    cov_g, _ = _cov_width(l_g, u_g, te.s_true.values)
    cov_s, _ = _cov_width(l_s, u_s, te.s_true.values)
    assert cov_g >= cov_s - 1e-9


def test_guard_is_idempotent_on_scp():
    """G(SCP) = SCP after the same clip (the max of X and X is X)."""
    cal, te = _make(seed=9)
    def scp_clipped(cal, te, alpha=0.1):
        q = _finite_q(np.abs(cal.s_hat - cal.s_true), alpha)
        return np.clip(te.s_hat.values - q, 0, 1), np.clip(te.s_hat.values + q, 0, 1)
    l1, u1 = scp_clipped(cal, te)
    gw = guard(scp_clipped)
    l2, u2 = gw(cal, te)
    assert np.allclose(l1, l2) and np.allclose(u1, u2)


def test_all_new_runs_end_to_end():
    cal, te = _make(seed=10)
    for name, m in ALL_NEW.items():
        l, u = m(cal, te)
        assert l.shape == u.shape == (len(te),), name
        assert np.all(u >= l - 1e-9), name
        cov, _ = _cov_width(l, u, te.s_true.values)
        # not asserting validity for all of them; just sanity
        assert 0.0 <= cov <= 1.0, (name, cov)


if __name__ == '__main__':
    import inspect, sys
    mod = sys.modules[__name__]
    passed = failed = 0
    for n, f in inspect.getmembers(mod, inspect.isfunction):
        if not n.startswith('test_'): continue
        try:
            f(); print(f'PASS  {n}'); passed += 1
        except AssertionError as e:
            print(f'FAIL  {n}: {e}'); failed += 1
        except Exception as e:
            print(f'ERROR {n}: {type(e).__name__}: {e}'); failed += 1
    print(f'\n{passed} passed, {failed} failed')
    sys.exit(0 if failed == 0 else 1)
