"""Unit tests for src/sensor_faults.py."""
import numpy as np
from sensor_faults import FAMILIES, make_corruption, all_corruptions


def test_all_families_present():
    assert set(FAMILIES.keys()) == {'hall_tc', 'gain', 'quant', 'rw', 'voffset'}


def test_corruption_preserves_shape():
    n = 1000
    I = np.full(n, 2.0); V = np.full(n, 3.7); T = np.full(n, 25.0)
    t = np.arange(n, dtype=float) * 0.1
    for name, f in all_corruptions().items():
        I2, V2, T2 = f(I, V, T, t, seed=0)
        assert I2.shape == V2.shape == T2.shape == (n,), name


def test_gain_scales_with_current():
    """gain fault: I_err scales linearly with I at zero offset."""
    n = 100
    f = make_corruption(FAMILIES['gain'])
    I1 = np.ones(n); I10 = 10 * np.ones(n)
    err1 = (f(I1, np.ones(n)*3.7, np.ones(n)*25, np.arange(n)*0.1, 0)[0] - I1).mean()
    err10 = (f(I10, np.ones(n)*3.7, np.ones(n)*25, np.arange(n)*0.1, 0)[0] - I10).mean()
    # gain 1.5%; mean I_err should be about 10x larger on 10 A than on 1 A
    assert err10 > 5 * err1, (err1, err10)


def test_hall_tc_temperature_dependence():
    n = 100
    f = make_corruption(FAMILIES['hall_tc'])
    I = np.zeros(n); V = np.full(n, 3.7); t = np.arange(n, dtype=float) * 0.1
    cold = f(I, V, np.full(n, -20.0), t, 0)[0].mean()
    hot = f(I, V, np.full(n, 60.0), t, 0)[0].mean()
    # hot - cold ~ 0.009 A/C * 80 C = 0.72 A
    assert 0.5 < (hot - cold) < 1.0, (hot - cold)


def test_quant_rounds_to_lsb():
    n = 50
    f = make_corruption(FAMILIES['quant'])
    V = np.linspace(3.0, 4.2, n); I = np.zeros(n); T = np.full(n, 25.0); t = np.arange(n) * 0.1
    _, V2, _ = f(I, V, T, t, 0)
    # every output should be a multiple of 0.001 V (plus the input baseline, which is already arbitrary)
    diffs = V2 - V
    assert np.allclose(diffs, np.round(diffs / 0.001) * 0.001), diffs[:5]


def test_rw_increases_with_time():
    """Random walk drift grows in magnitude with time: mean |I_err| over many seeds in a late window
    exceeds that of an early window."""
    f = make_corruption(FAMILIES['rw'])
    n = 10000
    I = np.zeros(n); V = np.full(n, 3.7); T = np.full(n, 25.0)
    t = np.arange(n, dtype=float) * 1.0
    abs_early = []; abs_late = []
    for seed in range(50):
        I2, _, _ = f(I, V, T, t, seed=seed)
        abs_early.append(np.abs(I2[:1000]).mean())
        abs_late.append(np.abs(I2[-1000:]).mean())
    # average absolute drift should grow with time under sqrt(t)-scaled random walk
    assert np.mean(abs_late) > np.mean(abs_early), (np.mean(abs_early), np.mean(abs_late))


def test_voffset_adds_offset():
    f = make_corruption(FAMILIES['voffset'])
    n = 200
    I = np.zeros(n); V = np.full(n, 3.7); T = np.full(n, 25.0); t = np.arange(n) * 0.1
    _, V2, _ = f(I, V, T, t, 0)
    assert abs((V2 - V).mean() - 0.005) < 0.001, (V2 - V).mean()


if __name__ == '__main__':
    import inspect, sys
    passed = failed = 0
    for n, fn in inspect.getmembers(sys.modules[__name__], inspect.isfunction):
        if not n.startswith('test_'): continue
        try: fn(); print(f'PASS  {n}'); passed += 1
        except Exception as e: print(f'FAIL  {n}: {type(e).__name__}: {e}'); failed += 1
    print(f'\n{passed} passed, {failed} failed')
    sys.exit(0 if failed == 0 else 1)
