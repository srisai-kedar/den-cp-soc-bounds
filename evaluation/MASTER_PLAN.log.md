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

## 2026-12-22 - plan withdrawn (addendum 5)

Every result for ACI, AgACI, CPID, iEKF, cKF and IntObs in addenda 1-4, the choice B* = AgACI, and the "guard lift"
tests are withdrawn. OSF draft 6b28bf9fc2b21065fea87034 was not registered. No method was run on NASA data; only the
structure check was. Faults in the first src/new_baselines.py (commits 6868ab8, 1d71e34):

1. Quantile index. At alpha >= 1 the scalar code returned the LARGEST calibration residual instead of zero width.
   Addendum 2 wrongly called this defensible and restored it after a vectorised version exposed it. With the index
   corrected, the same intervals cover 8-32 % on the four groups checked (hg2, a26, st, s30), not 85-99 %.
2. Truth leakage. ACI, AgACI and CPID were updated every sample with the true SOC; CPID used the current sample.
3. Not the named algorithms. The updates were open loop, and AgACI's weights were identical for every learning rate.
4. iEKF and cKF were the same method, counted twice.
5. IntObs used a clock that never reset between drives and one capacity for all cells.
6. The guard is a union, so its coverage gain is guaranteed by arithmetic. Testing it for > 0 was meaningless.
7. The unit test for addendum 2 did not cover the changed case. The tests passed throughout.
8. p3_confirm.py contained no estimator: it used true SOC plus 3 % random noise. It was never run on NASA data.
9. "Datasheet" values in src/sensor_faults.py were not checked against the datasheets, the fault families were never
   run, and the quantisation fault rounds the error rather than the reading. Not usable as is.
10. Panasonic was summarised by averaging per-profile summaries, not by pooling its points.

Replacement: src/new_baselines.py v2 (feedback only after a drive ends), evaluation/p2_v2.py, p2_v2_report.py.
Eight groups, 195 segments, three scenarios. The five round-4/5 groups are not rerun yet. DEN-CP-G reproduces its
earlier numbers. The equal-width control W(B) scales B uniformly to the mean width of G(B) on the test data.
Outcome: guarding never beat equal-width widening significantly on interval score (nominal, by segment or by group);
for DEN-CP v2 it was 8.6 % worse (segment level, Holm p = 0.03), though valid in 20 rather than 17 of 24 cases.
p2_eval.py, p2_stress.py and p2_r4r5.py depend on the withdrawn module and no longer run.

## 2026-12-22 - all 13 groups rerun with corrected code (addendum 6)

p2_v2.py now also reads compact copies of the round-4/5 runs. SCP and DEN-CP-G reproduce the registered round-4/5 values on
all five groups. 430 segments, 39 group x scenario cases. Valid cases: DEN-CP-G 31, PID 23, AgACI 21, ACI 20, SCP 8. Mean
nominal interval score: DEN-CP-G 26.0, PID 21.2, AgACI 23.2, ACI 23.6, SCP 30.3. PID vs DEN-CP-G: 14.8 % lower by segment
(p < 1e-4) but better on only 8 of 13 groups (group-level p = 0.06). Guard vs equal-width widening: better by segment only
for the plain EKF and cKF bands (Holm p = 0.0001 and 0.016), never at group level (all Holm p > 0.15). The guard is therefore
not supported as the headline of a new paper.

## 2026-12-22 - further faults in the withdrawn p3_confirm.py (addendum 7)

Found by reading the old script and by checks that scored no NASA cell. They add to addendum 5, item 8. The script was
never committed and never run on NASA data; the file now only exits with a withdrawal message.

1. Step labels. The loader kept steps whose comment starts with "random walk" or "rw ". The NASA comments read
   "discharge (random walk)", "charge (random walk)" and "rest (random walk)", so it matched 0 of 1,117,894 steps and
   would have skipped every cell.
2. Current sign. The capacity code assumed that discharge current is negative and gave NaN on a synthetic discharge with
   positive current. The current ranges suggest that discharge is positive in the NASA files; this is not yet verified.
3. SOC start. Every segment started at 100 % SOC, although random-walk steps start where the previous step ended. The reset
   at reference charges that the script described was not implemented.
4. H1. The worst-subgroup coverage was computed but left out of the pass decision, so the >= 80 % condition was not applied.
5. Capacity. One median capacity was used for the whole life of a cell, so ageing was ignored.
6. Silent skips. Skipped cells and failed methods were only printed, so an incomplete run could still give a verdict.
7. Temperature. RW2, RW3 and RW18 contain readings near -4,100 C, and the script had no rule for them.

Any future NASA runner needs a real estimator, a fix for each point above, and tests that exercise the loader itself.
