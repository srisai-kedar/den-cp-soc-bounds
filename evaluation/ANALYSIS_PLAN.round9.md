# Analysis plan, Round 9: does the paper's recommendation hold under sensor faults and on untouched cells?

Status: written and frozen BEFORE any Round 9 result was computed. Nothing in this plan has been run.

Context: Round 7 (OSF fyrmc) led the paper to recommend a guarded CQR of 0.5-2 KB of tree parameters over
DEN-CP-G. That recommendation rests on nominal runs of eight previously analysed groups. Round 9 tests it
(A) under the two fault forms of Table III and (B) on CALB L148N58A, 93 drive records on which no CQR-type method
has been run (Round 5 evaluated only envelope-based and split-conformal methods there).

## Part A: fault scenarios on the eight groups (evaluation/r9_eval.py)
- Protocol exactly as Table III (stress_eval.py, r5_cqr_controls.py): calibrate on nominal even runs, test on the
  held-out profile's odd runs of the nominal, drifting-offset and 2x-offset replays; nominal LOPO folds.
- Methods: CQR-G-0.5KB and CQR-G-2KB (Round 7 configurations, r7_eval.cqr_budget, unchanged), full CQR-G and
  DEN-CP-G (must reproduce Table III).
- Endpoints: validity count per scenario; per scenario the lowest worst-group coverage; pooled per-segment
  interval score vs DEN-CP-G under drift and 2x offset (stats.compare, sign-flip 1e5 draws seed 0), Holm-adjusted
  over the four comparisons.

## Part B: CALB (evaluation/r9_calb.py; run on the authors' machine, scikit-learn 1.9.1 enforced)
- Folds exactly as Round 5 (r5_confirm_eval.folds): held-out profile p in {UDDS, US06, WLTP}; calibration = other
  profiles' nominal even runs of fold p; test = profile p odd runs, nominal / drift / 2x offset. Validity bar and
  summarize() as everywhere else.
- Methods: CQR-G-0.5KB, CQR-G-2KB, full CQR-G, DEN-CP-G, SCP.
- Primary endpoint: whether CQR-G-2KB meets the validity bar on CALB nominal. Secondary: CQR-G-0.5KB; the
  drift and 2x scenarios; per-record interval score vs DEN-CP-G (sign-flip, 1e5 draws, seed 0; descriptive).

## Wording rules fixed in advance
A. Let k_d, k_2 be the valid-group counts of CQR-G-2KB under drift and 2x offset (DEN-CP-G: 7 and 6 in Table III).
- If k_d >= 7 and k_2 >= 6: the paper adds "The 2 KB guarded CQR also held under faults (valid on k_d groups with
  a drifting offset and k_2 at twice the datasheet offset)" and keeps the recommendation unchanged.
- Otherwise: the paper reports k_d and k_2 and changes the recommendation to "guarded CQR within the sensor
  specification; DEN-CP-G where offsets beyond the datasheet are possible or the trees do not fit".
- The same counts for CQR-G-0.5KB are reported; if they are lower than for 2 KB, the recommendation names 2 KB.
B. If CQR-G-2KB is valid on CALB nominal: "On CALB, 93 records not used before for any learned bound, the 2 KB
  guarded CQR was valid (<cov> %, worst group <w> %); DEN-CP-G was not (worst group 68 %)", using the measured
  numbers. If not valid: "On CALB the 2 KB guarded CQR was not valid either (<cov> / <w>)", and the Discussion
  adds that the recommendation must be validated on the target cell. DEN-CP-G's CALB numbers are reported
  either way. If the CALB DEN-CP-G numbers differ from Round 5's (90.4 / 68.1), the run is stopped and reported.

## Files frozen with this plan (SHA-256 in ANALYSIS_PLAN.round9.sha256)
evaluation/r9_eval.py, evaluation/r9_calb.py, this plan, and the unchanged files they import
(evaluation/r7_eval.py, r5_cqr_controls.py, methods.py, evaluate.py, evaluate_sa.py, stress_eval.py,
exploratory_guard.py, stats.py).
