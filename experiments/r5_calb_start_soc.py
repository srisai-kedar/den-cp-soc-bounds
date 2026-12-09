"""Round 5, CALB start-SOC reference (structure/protocol step, allowed before Part B: no estimator is run).
The processed DV files start at the drive cycle. Per the dataset paper (Fasolato et al. 2025) the cell is fully charged
(C/4 CCCV to 4.2 V) at the start of the driving-cycle test; before each later cycle a C/4 CCCV sets a lower SOC
(e.g. CV at 4.0 V before UDDS). The start SOC of each DV record is fixed by laboratory coulomb counting from the end of
the most recent full CCCV charge (the last sample with V >= 4.19 V and positive current, i.e. the end of the CV taper):
    s0 = 1 + (integral of I dt from that point to the first sample of the DV record's first step) / Q_cell,
with Q_cell the cell's C/20 discharge capacity at that temperature (data_r5.capacity). The DV record's first step is
the processed file's Step_Index[0]; among the raw occurrences of that step, the one whose first sample matches the
processed file's first current and voltage is used. Charge counting does not cross a restart of the test clock (a new
session); a record without a full charge earlier in its session gets s0 = NaN and is reported, not guessed.
Usage: python experiments/r5_calb_start_soc.py "<path to the CALB Mendeley zip>"
Output: results/r5_calb_start_soc.csv (cell, T, profile, first_step, s0, Ah_since_full, workbooks)."""
import sys, os, re, glob, zipfile, io, numpy as np, pandas as pd, openpyxl, scipy.io as sio
ROOT = os.path.join(os.path.dirname(__file__), '..')
sys.path.insert(0, os.path.join(ROOT, 'src'))
import data_r5 as D


def stream(zf, names):
    """Yield (step, t, I, V) over the cell's driving-cycle workbooks in Wb order (Test Time continues across them)."""
    for n in sorted(names, key=lambda x: int(re.search(r'_Wb_(\d+)\.xlsx', x).group(1))):
        with zf.open(n) as fh:
            wb = openpyxl.load_workbook(io.BytesIO(fh.read()), read_only=True)
            for sn in wb.sheetnames:
                if not sn.startswith('Channel'):
                    continue
                rows = wb[sn].iter_rows(values_only=True); hdr = next(rows)
                it, ist, ii, iv = (hdr.index(k) for k in ('Test Time (s)', 'Step Index', 'Current (A)', 'Voltage (V)'))
                for r in rows:
                    if r[it] is None:
                        continue
                    yield int(r[ist]), float(r[it]), float(r[ii]), float(r[iv])


def main(zpath):
    zf = zipfile.ZipFile(zpath)
    names = [n for n in zf.namelist() if '/Raw Data/' in n and '/Driving_cycles/' in n and n.endswith('.xlsx')]
    names += [n for n in zf.namelist() if '/Raw Data/' in n and 'DrivingCycle' in n and n.endswith('.xlsx') and n not in names]
    out = []
    for T in D.CALB_T:
        for c in D.cells(T):
            mine = [n for n in names if f'/Temperature_{T}C/{c}/' in n]
            procs = {p: sio.loadmat(f'{D._dir(T, "DV_" + p)}/{c}.mat', squeeze_me=True, struct_as_record=False)['Data']
                     for p in D.CALB_PROFILES}
            first = {p: int(np.atleast_1d(d.Step_Index)[0]) for p, d in procs.items()}
            sig = {p: (float(np.atleast_1d(d.CurrentA)[0]), float(np.atleast_1d(d.VoltageV)[0])) for p, d in procs.items()}
            Q = D.capacity(c, T)
            q, prev, pst, have_full, cands = 0.0, None, None, False, {p: [] for p in first}
            for st, t, I, V in stream(zf, mine):
                if prev is not None and t < prev[0]:          # a new test session (time restarts): no charge link
                    have_full, prev = False, None
                if prev is not None:
                    q += 0.5 * (I + prev[1]) * (t - prev[0]) / 3600
                prev = (t, I)
                if V >= 4.19 and I > 0:                       # during the full CCCV charge: reference point moves to its end
                    q, have_full = 0.0, True
                if st != pst:                                 # first sample of a step: candidate start of a DV record
                    for p, s_ in first.items():
                        if st == s_:
                            cands[p].append((q if have_full else np.nan, I, V))
                pst = st
            found = {}
            for p, cs in cands.items():
                if cs:                                        # the occurrence whose first sample matches the processed file
                    j = int(np.argmin([abs(I - sig[p][0]) + 10 * abs(V - sig[p][1]) for _, I, V in cs]))
                    found[p] = cs[j][0]
            for p in D.CALB_PROFILES:
                out.append(dict(cell=c, T=T, profile=p, first_step=first[p], Ah_since_full=found.get(p, np.nan),
                                s0=1 + found[p] / Q if p in found else np.nan, Q=Q, workbooks=len(mine)))
            print(out[-3:], flush=True)
    pd.DataFrame(out).to_csv(f'{ROOT}/results/r5_calb_start_soc.csv', index=False)


if __name__ == '__main__':
    main(sys.argv[1])
