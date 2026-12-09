"""Round 5 confirmatory dataset loader: CALB L148N58A, 58 Ah prismatic NMC811 (Fasolato et al., Data in Brief 58 (2025)
111301; Mendeley 10.17632/ycx459r5c3.2), "Processed Data" .mat files (struct Data: Times, VoltageV, CurrentA, TempC).
Rules (fixed in ANALYSIS_PLAN.round5.partB.md before any estimator ran on these data):
- 11 cells x 3 ambient temperatures (10, 25, 40 degC) x 3 drive cycles (WLTP, UDDS, US06) = up to 99 records.
- Reference SOC = s0 + (charge since the record's start) / Q, with Q the cell's own C/20 discharge capacity at that
  temperature (true capacity) and s0 the record's start SOC from laboratory coulomb counting since the first full CCCV
  charge of the driving-cycle test (experiments/r5_calb_start_soc.py -> results/r5_calb_start_soc.csv): WLTP starts at
  full charge, UDDS and US06 after a CCCV to a lower voltage (dataset paper). Records whose test session holds no
  full charge before them (s0 = NaN: US06 at 25 degC of cells 59294, 59485, 59690, 59861, 60195, 60644) are excluded.
- Samples are averaged in synchronous 1-s bins (0.1-s raw), as for the M50LT and Turnigy loaders. Cell temperature is
  TempC.
- Structural exclusion as round 4: records whose net discharged charge is below 0.5 Q are excluded.
- Characterisation per cell and temperature: pseudo-OCV = mean of the C/20 CCCV-charge (CC part) and C/20 discharge
  voltage curves, each on its own throughput SOC axis (the M50LT rule); HPPC_C3 record cut at its deepest point.
"""
import glob, os
import numpy as np, pandas as pd, scipy.io as sio
from data_confirm import _seg

RAW = os.path.join(os.path.dirname(__file__), '..', 'data', 'raw', 'calb')
CALB_T = [10, 25, 40]
CALB_PROFILES = ['WLTP', 'UDDS', 'US06']
MIN_DISCHARGE_FRAC = 0.5


def _dir(temp, test):
    ds = [d for d in glob.glob(f'{RAW}/**/Processed Data/Temperature_{temp}C/*', recursive=True)
          if os.path.basename(d).lower() == test.lower()]
    assert len(ds) == 1, (temp, test, ds)
    return ds[0]


def cells(temp):
    return sorted(os.path.basename(f)[:-4] for f in glob.glob(f'{_dir(temp, "DV_UDDS")}/*.mat'))


def _load(f, bin_s=1.0):
    d = sio.loadmat(f, squeeze_me=True, struct_as_record=False)['Data']
    t = np.asarray(d.Times, float); I = np.asarray(d.CurrentA, float); V = np.asarray(d.VoltageV, float)
    T = np.asarray(d.TempC, float)
    o = np.argsort(t, kind='stable'); t, I, V, T = t[o], I[o], V[o], T[o]
    ok = np.isfinite(t) & np.isfinite(I) & np.isfinite(V) & np.isfinite(T)
    t, I, V, T = t[ok], I[ok], V[ok], T[ok]
    b = np.floor((t - t[0]) / bin_s).astype(int)
    _, inv, cnt = np.unique(b, return_inverse=True, return_counts=True)
    f_ = lambda x: np.bincount(inv, x) / cnt
    return f_(t), f_(I), f_(V), f_(T)


def capacity(cell, temp):
    t, I, V, T = _load(f'{_dir(temp, "C20_discharge")}/{cell}.mat')
    return float(-np.sum(I[I < 0] * np.diff(t, prepend=t[0])[I < 0]) / 3600)


def start_soc():
    d = pd.read_csv(os.path.join(os.path.dirname(__file__), '..', 'results', 'r5_calb_start_soc.csv'), dtype={'cell': str})
    return {(r.cell, int(r.T), r.profile): float(r.s0) for r in d.itertuples()}


def calb_segments():
    S0 = start_soc()
    out = []
    for temp in CALB_T:
        for cell in cells(temp):
            Q = capacity(cell, temp)
            for p in CALB_PROFILES:
                f = f'{_dir(temp, "DV_" + p)}/{cell}.mat'
                if not os.path.exists(f):
                    continue
                t, I, V, T = _load(f)
                if -np.sum(I * np.diff(t, prepend=t[0])) / 3600 < MIN_DISCHARGE_FRAC * Q:
                    continue
                s0 = S0.get((cell, temp, p), np.nan)
                if not np.isfinite(s0):          # no full charge earlier in the record's test session: excluded
                    continue
                g = _seg(f'CALB-{cell}', 'NMC', temp, p, t, I, V, T, Qref=Q)
                g['soc'] = g['soc'] - 1.0 + s0
                out.append(g)
    return out


def calb_characterisation(cell, temp):
    grid = np.linspace(0, 1, 201)

    def curve(test, charge):
        t, I, V, T = _load(f'{_dir(temp, test)}/{cell}.mat')
        m = (I > 0.05) if charge else (I < -0.05)
        if charge:                                       # CC part only: before the current starts to taper
            imax = np.median(I[m]); m = m & (I > 0.9 * imax)
        t, I, V = t[m], I[m], V[m]
        q = np.cumsum(np.abs(I) * np.diff(t, prepend=t[0])) / 3600
        s = q / q[-1] if charge else 1 - q / q[-1]
        o = np.argsort(s)
        return np.interp(grid, s[o], V[o]), q[-1]

    vc, _ = curve('C20_charge', True)
    vd, Q = curve('C20_discharge', False)
    t, I, V, T = _load(f'{_dir(temp, "HPPC_C3")}/{cell}.mat')
    q = np.cumsum(I * np.diff(t, prepend=t[0])); k = int(np.argmin(q)) + 1
    hp = _seg(f'CALB-{cell}', 'NMC', temp, 'HPPC', t[:k], I[:k], V[:k], T[:k], Qref=Q)
    return dict(grid=grid, ocv=0.5 * (vc + vd), Q=float(Q), hppc=hp)
