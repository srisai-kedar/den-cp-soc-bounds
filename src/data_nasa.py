"""NASA Randomized Battery Usage loader - STRUCTURE CHECK ONLY.

Reads 28 cells (RW1-RW28) across 7 Randomized Battery Usage datasets. This module exists only
to support the pre-registration structure check (file layout, sampling, durations, voltage and
current ranges, counts of reference charge/discharge pulses that give capacity, counts of
random-walk periods). It does NOT compute SOC, OCV or any estimator input.

Source: NASA PCoE Prognostics Data Repository, Bole, Kulkarni & Daigle 2014.
Chemistry: LCO 18650 cells.

Usage:
  python -m src.data_nasa <IEEE-ISIE-PARIS-folder>   # writes structure report to disk
"""
from __future__ import annotations
import io, os, sys, zipfile, collections, json
import numpy as np, scipy.io as sio

# The 7 Randomized Battery Usage datasets as named by NASA.
ZIP_MAP = {
    1: ('Battery_Uniform_Distribution_Charge_Discharge_DataSet_2Post', ['RW9', 'RW10', 'RW11', 'RW12'], 'room', 'uniform'),
    2: ('Battery_Uniform_Distribution_Discharge_Room_Temp_DataSet_2Post', ['RW3', 'RW4', 'RW5', 'RW6'], 'room', 'uniform_disch'),
    3: ('Battery_Uniform_Distribution_Variable_Charge_Room_Temp_DataSet_2Post', ['RW1', 'RW2', 'RW7', 'RW8'], 'room', 'uniform_var_charge'),
    4: ('RW_Skewed_High_40C_DataSet_2Post', ['RW25', 'RW26', 'RW27', 'RW28'], '40C', 'skewed_high'),
    5: ('RW_Skewed_High_Room_Temp_DataSet_2Post', ['RW17', 'RW18', 'RW19', 'RW20'], 'room', 'skewed_high'),
    6: ('RW_Skewed_Low_40C_DataSet_2Post', ['RW21', 'RW22', 'RW23', 'RW24'], '40C', 'skewed_low'),
    7: ('RW_Skewed_Low_Room_Temp_DataSet_2Post', ['RW13', 'RW14', 'RW15', 'RW16'], 'room', 'skewed_low'),
}


def _zip_path(folder: str, n: int) -> str:
    stem, _cells, _temp, _kind = ZIP_MAP[n]
    for candidate in (f'{folder}/{n}.{stem}.zip',):
        if os.path.exists(candidate):
            return candidate
    raise FileNotFoundError(f'cannot find RW dataset {n} in {folder}')


def load_cell_structure(zippath: str, cell: str) -> dict:
    """Open one .mat and return a structural summary only - no SOC, no OCV."""
    stem = os.path.basename(zippath)[2:-4]            # strip "N." prefix and ".zip"
    inner = f'{stem}/data/Matlab/{cell}.mat'
    with zipfile.ZipFile(zippath) as z:
        with z.open(inner) as f:
            d = sio.loadmat(io.BytesIO(f.read()), struct_as_record=False, squeeze_me=True)
    steps = d['data'].step
    comments = collections.Counter(str(s.comment) for s in steps)
    types = collections.Counter(str(s.type) for s in steps)
    # Per-step aggregates
    n_steps = len(steps)
    durations_s = []
    v_lo, v_hi = np.inf, -np.inf
    i_lo, i_hi = np.inf, -np.inf
    t_lo, t_hi = np.inf, -np.inf
    total_samples = 0
    sample_dts = []
    for s in steps:
        rt = np.asarray(s.relativeTime, dtype=float)
        if rt.size >= 2:
            durations_s.append(float(rt[-1] - rt[0]))
            if rt.size >= 3:
                sample_dts.append(float(np.median(np.diff(rt))))
        v = np.asarray(s.voltage, dtype=float); i = np.asarray(s.current, dtype=float)
        T = np.asarray(s.temperature, dtype=float)
        if v.size:
            v_lo = min(v_lo, float(v.min())); v_hi = max(v_hi, float(v.max()))
            i_lo = min(i_lo, float(i.min())); i_hi = max(i_hi, float(i.max()))
            t_lo = min(t_lo, float(T.min())); t_hi = max(t_hi, float(T.max()))
        total_samples += v.size
    return dict(
        cell=cell,
        n_steps=n_steps,
        n_samples=total_samples,
        total_duration_hr=float(sum(durations_s)) / 3600.0,
        median_sample_dt_s=float(np.median(sample_dts)) if sample_dts else None,
        step_type_counts=dict(types),
        comment_counts={k: v for k, v in comments.most_common(20)},
        voltage_V=(v_lo, v_hi),
        current_A=(i_lo, i_hi),
        temperature_C=(t_lo, t_hi),
        n_reference_charge=sum(v for k, v in comments.items() if 'reference charge' in k.lower()),
        n_reference_discharge=sum(v for k, v in comments.items() if 'reference discharge' in k.lower()),
        n_pulsed_load=sum(v for k, v in comments.items() if 'pulsed load' in k.lower()),
        n_random_walk=sum(v for k, v in comments.items() if 'random walk' in k.lower() or 'rw ' in k.lower()),
    )


def run_structure_check(folder: str, out_path: str = 'results/nasa_structure.json') -> dict:
    """Load and summarise every NASA RW cell; write JSON. No SOC, no OCV."""
    report = {'datasets': {}, 'summary': {}}
    for n, (stem, cells, temp, kind) in ZIP_MAP.items():
        z = _zip_path(folder, n)
        print(f'[{n}] {stem} ({temp}, {kind}): {z}', flush=True)
        ds = {'kind': kind, 'temp': temp, 'cells': {}}
        for cell in cells:
            s = load_cell_structure(z, cell)
            ds['cells'][cell] = s
            print(f'    {cell}: {s["n_steps"]:,} steps, {s["total_duration_hr"]:.1f} hr, '
                  f'V[{s["voltage_V"][0]:.3f},{s["voltage_V"][1]:.3f}], '
                  f'I[{s["current_A"][0]:.2f},{s["current_A"][1]:.2f}]A, '
                  f'ref_disch={s["n_reference_discharge"]}', flush=True)
        report['datasets'][n] = ds
    # Overall summary
    all_cells = []
    for n, ds in report['datasets'].items():
        for cell, s in ds['cells'].items():
            all_cells.append((n, cell, s))
    report['summary'] = dict(
        n_datasets=len(report['datasets']),
        n_cells=len(all_cells),
        total_duration_hr=sum(s['total_duration_hr'] for _, _, s in all_cells),
        total_ref_discharges=sum(s['n_reference_discharge'] for _, _, s in all_cells),
        chemistry='LCO 18650',
        source='NASA PCoE, Bole/Kulkarni/Daigle 2014',
    )
    os.makedirs(os.path.dirname(out_path) or '.', exist_ok=True)
    with open(out_path, 'w') as f:
        json.dump(report, f, indent=2, default=lambda o: list(o) if hasattr(o, '__iter__') else str(o))
    print(f'\nstructure report -> {out_path}')
    print(json.dumps(report['summary'], indent=2))
    return report


if __name__ == '__main__':
    folder = sys.argv[1] if len(sys.argv) > 1 else '/home/user/mnt/IEEE ISIE - PARIS'
    out = sys.argv[2] if len(sys.argv) > 2 else 'results/nasa_structure.json'
    run_structure_check(folder, out)
