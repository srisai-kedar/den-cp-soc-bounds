"""Dataset loaders producing a common per-segment format.

A *segment* is one full drive-cycle discharge that starts right after a CC-CV
charge (SOC = 1) and ends at the discharge cut-off voltage (SOC = 0).
Reference SOC is the lab coulomb count normalised by the charge actually
delivered in that segment (the standard CALCE / McMaster convention).
Current sign: positive = charge.
"""
import glob, os, re
import numpy as np, pandas as pd

PROC = os.path.join(os.path.dirname(__file__), '..', 'data', 'proc')

PERIOD = {360: 'DST', 600: 'US06', 1372: 'FUDS'}


def _segments_from_steps(d):
    seg = (d.step.diff() != 0).cumsum()
    g = d.groupby(seg).agg(step=('step', 'first'), i0=('t', lambda s: s.index[0]),
                           i1=('t', lambda s: s.index[-1]), t0=('t', 'first'),
                           t1=('t', 'last'), Imin=('I', 'min'), Imean=('I', 'mean'),
                           V1=('V', 'last'))
    g['dur'] = g.t1 - g.t0
    return g.reset_index(drop=True)


def calce_segments(cell, temp_tag):
    """Return list of dict segments for a CALCE A123 drive-cycle file."""
    pat = f'{PROC}/calce_A1-{cell}-DST-US06-FUDS-{temp_tag}-*.parquet'
    files = [f for f in sorted(glob.glob(pat)) if 'newprofile' not in f and '20120809' not in f]
    assert len(files) == 1, (pat, files)
    d = pd.read_parquet(files[0]).reset_index(drop=True)
    g = _segments_from_steps(d)
    out = []
    # A drive segment is a maximal run of step groups with dynamic current (Imin < -1 A)
    # or zero-duration markers, starting after a rest that follows a CV charge.
    dyn = (g.Imin < -0.5) & (g.Imean < 0)
    i = 0
    while i < len(g):
        if dyn[i]:
            j = i
            while j + 1 < len(g) and (dyn[j + 1] or g.dur[j + 1] < 1.0):
                j += 1
            # strip trailing zero-duration markers
            while not dyn[j]:
                j -= 1
            # skip the 15-s pre-conditioning discharge at the start of a file
            if g.t1[j] - g.t0[i] > 1800:
                a, b = g.i0[i], g.i1[j]
                s = d.iloc[int(a):int(b) + 1]
                rep = g.dur[i]
                prof = min(PERIOD, key=lambda p: abs(p - rep))
                out.append(dict(cell=f'A123-{cell}', chem='LFP', temp=_temp(temp_tag),
                                profile=PERIOD[prof], t=s.t.values - s.t.values[0],
                                I=s.I.values, V=s.V.values, T=s['T'].values,
                                Q=None))
            i = j + 1
        else:
            i += 1
    for o in out:
        _finish(o)
    return out


def _temp(tag):
    return -10 if tag == 'N10' else int(tag)


def _finish(o, resample=None):
    """Keep the cycler's synchronised samples (no resampling: current and voltage
    are logged at the same instant). dt is the per-step interval; reference SOC is
    the trapezoidal lab coulomb count normalised by the segment's delivered charge."""
    t, I = o['t'], o['I']
    dt = np.diff(t, prepend=t[0])
    dt[0] = np.median(dt[1:])
    q = np.concatenate([[0], np.cumsum(0.5 * (I[1:] + I[:-1]) * np.diff(t))]) / 3600.0
    Q = -q[-1]
    o.update(Q=Q, soc=1.0 + q / Q, dt=dt)
    return o


def all_calce():
    segs = []
    for cell in ['007', '008']:
        for tag in ['N10', '0', '10', '20', '25', '30', '40', '50']:
            segs += calce_segments(cell, tag)
    return segs


def calce_ocv(cell, temp_tag):
    """Low-current (C/22) OCV: mean of discharge and charge branches vs SOC."""
    tagf = {'N10': '-10', '25': '-25'}.get(temp_tag, temp_tag)
    f = [x for x in glob.glob(f'{PROC}/calce_A1-{cell}-OCV*.parquet')
         if re.search(rf'OCV{re.escape(tagf)}-2012', x)]
    assert len(f) == 1, (cell, temp_tag, f)
    d = pd.read_parquet(f[0]).reset_index(drop=True)
    g = _segments_from_steps(d)
    dis = g[(g.Imean < -0.03) & (g.dur > 3600)].iloc[0]
    chg = g[(g.Imean > 0.03) & (g.Imean < 0.08) & (g.dur > 3600)].iloc[0]
    res = {}
    for name, r in [('dis', dis), ('chg', chg)]:
        s = d.iloc[int(r.i0):int(r.i1) + 1]
        q = np.concatenate([[0], np.cumsum(0.5 * (s.I.values[1:] + s.I.values[:-1]) * np.diff(s.t.values))]) / 3600
        Q = abs(q[-1])
        soc = 1 + q / Q if name == 'dis' else q / Q
        res[name] = (soc, s.V.values, Q)
    grid = np.linspace(0, 1, 201)
    vd = np.interp(grid, res['dis'][0][::-1], res['dis'][1][::-1])
    vc = np.interp(grid, res['chg'][0], res['chg'][1])
    return grid, 0.5 * (vd + vc), vd, vc, res['dis'][2]
