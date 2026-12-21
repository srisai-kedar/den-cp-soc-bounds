# Master-plan log (deviations and amendments)

## 2026-12-20 - plan filed

Master plan drafted and hashed. Development runs on the eight original groups done before
filing (results in `results/p2_summary_all.csv`, `results/p2_stress_<group>.csv`). B* chosen
from these results by the rule in MASTER_PLAN.md section 5: B* = AgACI, P = G(AgACI).

## 2026-12-20 - Phase 2 extension on laptop (addendum 1)

- Murata: all three scenarios, full LOPO folds (5 profiles) in one pass.
- Panasonic: all three scenarios, per profile (DST, FUDS, UDDS, US06, WLTS), merged.
- Turnigy HWFET: only nominal fold completed within the laptop shell's 180 s timeout.
- M50LT and CALB: not run on laptop VM because single-profile pickles are 300-770 MB;
  deferred to Claude Code running natively on Windows.

## 2026-12-20 - fix to new_baselines._scp_width_at (addendum 2)

Vectorised _scp_width_at (scalar loop -> NumPy indexing) accidentally changed behaviour at
k = 0 (empty-conformal case). Original scalar code returned s[k - 1] = s[-1] (max); the
vectorised version was clipping k - 1 to 0 (min). Both edges are defensible; the original
was used by earlier results, so the vectorised version was corrected to match. Re-run of
HG2 bit-for-bit reproduces every method's cov, worst, width and Winkler.

## 2026-12-21 - Phase 2 completed on all 13 groups (addendum 3)

Claude Code on the Windows run machine completed `evaluation/p2_r4r5.py` on m50 (29 min, exit 0),
calb (25 min, exit 0) and tg (21 min, exit 0). All outputs written to
`results/p2_stress_<group>.csv`. The full-pool summary is in `results/p2_summary_all_v3.csv`.

Validity across 13 groups x 3 scenarios (39 cells):
- G(AgACI): 39/39 valid; mean Winkler 48.3 (lowest among valid-on-all)
- AgACI: 39/39 valid; mean Winkler 49.4
- G(IntObs), IntObs: 36/39 valid; mean Winkler 93+ (too wide)
- G(ACI): 33/39; DEN-CP-G: 28/39 (narrow but fails on hard groups st/pana/calb)
- SCP, EKF, iEKF, cKF alone: <= 8/39

Paired sign-flip across 39 cells, worst-subgroup lift of G(B) vs B:
- iEKF, cKF: +17.4 pp mean, min +4.6 pp, 100 % > 0, p < 1e-4
- ACI: +15.8 pp, min +7.4, p < 1e-4
- AgACI: +4.1 pp, min +0.3, p < 1e-4
- CPID: +1.8 pp, min +0.3, p < 1e-4
- IntObs: +0.07 pp, min 0.0, p = 0.03

B* = AgACI, P = G(AgACI) confirmed under the pre-written rule on all 39 cells.

## 2026-12-21 - NASA Randomized Battery Usage structure check (addendum 4)

Seven Randomized Battery Usage datasets downloaded by the user (not opened or unzipped until
`src/data_nasa.py` ran). Structure-only check (file layout, step types, voltage / current /
temperature ranges, step counts) by `src/data_nasa.py`; output in
`results/nasa_structure.json`. No estimator, SOC, OCV or interval method computed.

- 7 datasets x 4 cells = 28 cells (RW1 to RW28), LCO 18650.
- Total duration across all cells: ~94,264 hours.
- 1,943 reference discharge cycles (= 1,943 capacity ground-truth points).
- Voltage range 2.96 - 4.38 V; current range -2.2 to +5.1 A.
- Temperature settings: room temperature (datasets 1, 2, 3, 5, 7) and ~40 degC (4, 6).
- Distribution shapes: uniform (1, 2, 3), skewed-high (4, 5), skewed-low (6, 7);
  3 of 7 datasets with uniform reference-charge; 3 skewed; 1 variable-charge.
  
This is a much larger and more cell-diverse confirmation set than Round 4 (3 groups, 82
records) or Round 5 (11 CALB cells). Per-cell inference under H1 will have good power even
at the pre-registered Clopper-Pearson intervals.

## What still needs to happen before confirmation runs

1. The plan is lodged on OSF (OSF draft text in `evaluation/MASTER_PLAN.osf.md`), the licence
   and subject PATCHed, the user clicks Register.
2. Confirmation runs under the registered plan start after OSF approval.
