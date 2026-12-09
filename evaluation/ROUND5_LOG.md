# Round 5 log (development; nothing here is confirmatory)

## Entry 1 — step 1, candidate redesigns on the eight existing groups (2026-12-08T21:28:15+05:30)
Script: evaluation/r5_redesign_dev.py (same LOPO folds and summarize() as stress_eval.py; nominal, drift, off2x).
Outputs: results/r5_dev[_drift|_off2x]_<group>.csv and *_seg_<group>.csv. The eight groups have all been used before
(rounds 1-3), so every number below is in-sample development evidence, and five candidates were tried, so the best
one's advantage is expected to shrink on new data.

Nominal, pooled over 195 test records (sign-flip on per-record mean interval score):
- Throughput conditioning (Group-SCP keys x median split of Ah throughput since the run's start, SOC3xThr2):
  7.4 % lower interval score than Group-SCP, p < 1e-4, lower on 86 % of records and positive on all 8 groups
  (1.2-31.2 %); drift 7.2 %, 2x offset 6.2 %, both p < 1e-4. Valid on 5 groups (Group-SCP 4). Versus DEN-CP v2:
  2.1 %, p = 0.50 (tie). Its guarded version ties DEN-CP-G (0.0 %, p = 0.99, both valid on 7) but has a lower
  worst-group floor (Stanford 35.5 vs 61.6 %; 2x offset 35.7 vs 71.8 %).
- Envelope bins (z as a ranking): Z3 1.5 % (p = 0.49), SOC3xZ2 6.1 % (p < 1e-4) but valid on only 3 groups.
- Conformal selection between the Group-SCP and DEN-CP scores (Sel): 5.6 % (p < 1e-4), valid on 5; guarded Sel-G
  ties DEN-CP-G (-0.3 %).
- Capacity-aware envelope: not tested; needs the filter pipeline rerun with an online capacity estimate.
- For reference on the same 195 records: DEN-CP v2 vs Group-SCP 5.4 % (p = 0.016); DEN-CP-G vs SCP 22.8 %
  (p = 1e-4) but lower on only 28 % of records (gain concentrated in a few records).

Power (bootstrap of the 195 per-record log ratios, sign-flip at 0.05): throughput conditioning vs Group-SCP has
power 0.99 with 40 new records at the development effect, 0.51 at half the effect, 0.89 with 100 records at half.

Decision for the next step: carry forward throughput conditioning (SOC3xThr2) as the single primary candidate, with
Group-SCP as the decisive control; freeze it before any untouched data is loaded; register on OSF; aim for >= 100
untouched test records.

## Entry 2 — step 1b, the same candidates on the four round-4 groups (2026-12-08T23:17:37+05:30)
Script: evaluation/r5_dev_on_r4.py (candidates() of r5_redesign_dev.py unchanged; round-4 LOPO folds and runs, nominal).
Outputs: results/r5_r4_<g>.csv, results/r5_r4_seg_<g>.csv, per-fold parts results/r5_r4_part_<g>_<fold>.pkl.
The round-4 groups were seen in round 4 but none of these candidates had been evaluated on them, and the entry-1 choice
was made before this run. Their ECMs are identified on drive data (round 4), unlike the eight earlier groups.
Per-record relative interval-score gain vs Group-SCP, pooled over 142 records (sign-flip, 100 000 draws):
- Throughput conditioning (entry 1's choice): 2.0 % (p = 0.003, lower on 75 %), per group tg 0.1, pana 1.9,
  murata -2.1, m50 5.9 %; on the three round-4 primary groups -0.6 % (p = 0.53). The entry-1 gain did not carry over.
- DEN-CP v2: -2.8 % (p = 0.35); tg -6.8, pana 12.8, murata 18.0, m50 10.9 %.
- Selection between the Group-SCP and DEN-CP scores (Sel): 6.6 % (p < 1e-4, lower on 67 %); tg 1.0, pana 11.4,
  murata 16.2, m50 10.6 %. On the eight earlier groups: a123 10.5, um 17.9, hg2 1.6, a26 -2.9, st 0.1, pa 3.8,
  inr 21.7, s30 6.0 % (pooled 5.6 %). Positive on 11 of 12 groups.
- Guarded: Sel-G vs DEN-CP-G 3.7 % (p = 2e-4); valid on tg, pana, murata, m50 (DEN-CP-G also all four).
Decision (replaces entry 1's): the round-5 primary candidate is Sel, the envelope used only where a held-out half of the
calibration data shows it narrows the interval, with Group-SCP as the decisive control and Sel-G as the guarded variant.
Throughput conditioning is dropped. Sel is frozen as implemented in r5_redesign_dev.candidates.

## Entry 3 — CALB data received; structure-only check (2026-12-09T13:57:45+05:30)
Downloaded after Part A was committed (53f124d) and registered on OSF (5ad4h, 2026-12-08 18:27 UTC). Mendeley archive
(6.96 GB, 466 files); only "Processed Data" extracted to data/raw/calb (264 .mat files, 482 MB): 11 cells (59294, 59485,
59627, 59690, 59861, 60031, 60129, 60195, 60403, 60644, 60710) x 3 temperatures (10, 25, 40 degC) x 8 tests (C20 charge,
C20 discharge, DV_UDDS, DV_US06, DV_WLTP, EIS, HPPC_1C, HPPC_C3) -> 99 drive records. Each file holds a struct Data with
Times, VoltageV, CurrentA, TempC (Temp_Amb, Step_Index in most). Structure statistics read on four files only (cell 59294
at 25 degC: C20 discharge 53.3 Ah to 2.5 V, sampled every 60 s, cell 60129 every 1 s; UDDS record 8.0 h at 0.1 s,
-59 to +36 A, 31.8 Ah net discharge, 3 steps; HPPC_C3 12.5 h). Voltage window 2.5-4.2 V (NMC-type). No estimator,
envelope or interval method has been run on any CALB record.

## Deviation 1 — confirmatory family reduced to CALB (2026-12-09T19:09:31+05:30)
The Turku (FairData, 5.4 GB) and aged A123 (Recherche Data Gouv) downloads could not be completed by the authors. The
confirmatory family is therefore CALB alone (up to 99 drive records, 11 cells, 3 temperatures). Consequences, fixed
before any estimator is run on CALB: H1's dataset condition becomes 1 of 1; H2 and H3 are tested on CALB's test records;
the capacity-mismatch secondary analysis (aged A123) is not done. The reduction is due to data access only, not to
any result. If either dataset becomes available later, it is analysed as a separate, labelled replication.
Pipeline files written for Part B (not yet run on data beyond the structure check): src/data_r5.py,
experiments/r5_structure_check.py, experiments/r5_runs.py, evaluation/r5_confirm_eval.py, evaluation/r5_confirm_tests.py.

## Deviation 2 — CALB data placement (2026-12-09T19:34:00+05:30; before any estimator ran on CALB)
The CALB archive unpacks to data/raw/calb/A Dataset for Large Prismatic Lithium-Ion Battery Cells (CALB L148N58A)
Comprehensive Characterization and Real-World Driving Cycles/CALB L148N58A testing campaign/Processed Data/, whose file
paths (about 311 characters) exceed the Windows 260-character limit on the run machine (LongPathsEnabled = 0);
src/data_r5.py therefore found no folders and experiments/r5_structure_check.py stopped with AssertionError
(10, 'DV_UDDS', []). Fix: Processed Data was copied up to data/raw/calb/Processed Data/ (data only; data/ is
git-ignored). All 264 copied files have SHA-256 identical to the originals (combined a90ded5d8c27ed51..., from
`find . -type f | LC_ALL=C sort | xargs -d '\n' sha256sum --text | sha256sum` inside each Processed Data folder).
No code changed. The structure check then ran: 99 of 99 records present and kept.

## Entry 4 — CALB start-SOC table and exclusions (2026-12-10T00:52:53+05:30)
The structure check showed that UDDS and US06 do not start at full charge (first voltages about 4.0 and 3.8 V; one raw
workbook confirms a CCCV to 4.0 V before UDDS). A first start-SOC script (results/r5_calb_start_soc_v1_bad.csv) put the
reference point too early in the CV taper (WLTP s0 = 1.004-1.010) and matched US06 at 25 degC to the wrong session for six
cells (s0 = -2.9); it was corrected (end of taper; match by first current/voltage; no counting across a session restart)
and rerun: WLTP 1.000, UDDS 0.822-0.842, US06 0.644-0.667, and six records without a full charge in their session
(US06, 25 degC, cells 59294, 59485, 59690, 59861, 60195, 60644) excluded -> 93 records. Part B written.
