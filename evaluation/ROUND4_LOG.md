# Round 4 log (exploratory)

Everything in this file is EXPLORATORY. All eight groups were already used in rounds 1–3, so nothing here
can confirm a claim. A confirmatory test needs a locked plan, filed externally before it runs, and fresh datasets.
`ANALYSIS_PLAN.md` and the locked plans are not modified by round 4.

## Phase 1: envelope diagnostic (2026-12-06)

Script: `evaluation/round4_diag_envelope.py` (outputs `results/r4_diag_signal.csv`, `r4_diag_units.csv`,
`r4_diag_structure.csv`). Same LOPO folds and Mondrian keys (T band x start x SOC3) as DEN-CP v2.

**D1/D2 (signal).** Within each calibration cell, the envelope z ranks |error| (mean Spearman rho 0.26–0.69 on
seven groups) and does so better than elapsed time, charge throughput or EKF sqrt(P) on those seven groups. The
q90 of |error| in the top z tercile is about 1.7–2.6x that in the bottom tercile. So z is not just a clock.
Exception: Stanford, where z carries no signal (rho -0.03) while charge throughput (0.79), elapsed time (0.67)
and the open-loop envelope z_open (0.72) do. Stanford also has the largest error (mean |error| 16% SOC).

**D3 (what each scale buys, Winkler vs Group-SCP).** v2 as published: +11.8 (a123), -21.7 (a26), +13.5 (hg2),
+25.0 (inr), +3.4 (pa), +6.9 (s30), -4.3 (st), +17.6 (um) percent. Mean over groups +6.5%, segment-pooled +5.5%.
The round-2 pooled null (0%, p=0.93) covered a26, st and pa only, where v2 loses on two of three, and the
segment-pooled estimator is dominated by the groups with the widest intervals (st, pa). This does not change the
pre-registered result. Time, throughput and sqrt(P) as scales lose on average (-0.6 to -12.7%). On a26, v2 also
drops coverage (84.2% vs 88.5%), which points to a calibration-to-test shift in the z-error relation.

**D4 (error structure).** 41–73% of error variance is a run-level offset (slow bias), not fast noise.

**Reading.** The envelope has real information, but the fixed proportional score |e|/(0.005 + z) converts it
into width gains only on some groups and hurts where the z-error relation shifts (a26) or where z misses the
dominant error source (st). Candidate fixes for Phase 2: let the calibration data choose how strongly to use z
(scale (z + c)^gamma with gamma in [0, 1] chosen on an inner calibration split, gamma = 0 being Group-SCP);
combine closed-loop and open-loop envelopes for model-mismatch cases; adaptive conformal correction for shift.

Note: the Phase 1 script used raw profile names for the INR folds (DST_50, DST_80, ...), while the paper groups
INR folds by base profile (DST, FUDS, US06, BJDST). Phase 2 uses the paper's folds (`evaluate_sa.lopo`).

## Phase 2a: adaptive envelope and per-drive adaptive correction (2026-12-06)

Script: `evaluation/round4_p2_adaptive.py`, report `evaluation/round4_p2_report.py` (`results/r4_p2_*.csv`,
`results/r4_p2_report.txt`). Scenarios nominal / drift / off2x as in the fault-form stress test. Sanity check:
the reference rows reproduce the paper (nominal validity SCP 2, Group-SCP 4, v2 5, guard 7; v2 on INR at 2x
offset 67.9%).

[Superseded, see the correction below.] First-run validity counts (nominal / drift / off2x): SCP 2/2/1,
Group-SCP 4/4/1, v2 5/5/2, guard 7/7/6, AdaZ 4/4/1, ACI-run(Group-SCP) 5/5/4, ACI-run(AdaZ) 5/5/2.

Mean Winkler gain over groups vs Group-SCP, nominal (groups worse by more than 5%): v2 +6.3% (1), guard -5.4% (4),
AdaZ +5.7% (1), ACI-run(Group-SCP) +11.8% (0), ACI-run(AdaZ) +17.6% (1). At 2x offset: +6.1, +3.5, +3.8, +13.1, +17.0.

- E1 AdaZ fixes A123 26650 (picks z_open; -21.7% -> +10.3%) but fails on Stanford (inner selection picks
  z_open^0.25; -33.4%, coverage 80.1%). Validity does not improve.
- E3 per-drive ACI on Group-SCP is the only variant better than Group-SCP on every group, and raises validity
  at 2x offset from 1 to 4 groups. It uses one extra piece of information the other methods do not: the miss
  rate of each finished drive (true SOC known afterwards). A comparison must state this.
- Stanford fails the worst-group bar for every method except the guard (62% worst group); Group-SCP's worst
  group there is 9%. The Stanford problem is model mismatch (A5), not interval construction.

### Correction (2026-12-06)

Bug: the per-drive ACI keyed drives by (segment, run_idx), which merged each anchor run with the wake run of
the same index into one "drive". Fixed to (segment, start type, run_idx); both scripts re-run on all eight
groups. Rows not using ACI are unchanged. Corrected ACI rows:
ACI-run(Group-SCP) validity 4/5/2 (was 5/5/4), mean Winkler gain vs Group-SCP +15.0% nominal, +15.3% at 2x,
no group worse by more than 5%. ACI-run(AdaZ) 5/5/1 (was 5/5/2), +19.4% / +18.2%, Stanford -14.4%.
The earlier claim that ACI raises validity at 2x offset from 1 to 4 groups is withdrawn (corrected: 1 to 2).

## Phase 2b: guarded and per-subgroup per-drive ACI (2026-12-06)

Script: `evaluation/round4_p2b_guarded_aci.py`, report `evaluation/round4_p2b_report.py`
(`results/r4_p2b_*.csv`, `results/r4_p2b_report.txt`).

Validity (nominal / drift / off2x): guard 7/7/6; ACIsub(Group-SCP) 6/6/3; ACIsub(AdaZ) 5/5/2;
G-ACI-run(Group-SCP), G-ACI-run(AdaZ), G-ACIsub(Group-SCP), G-ACIsub(AdaZ) all 7/7/6.

Mean Winkler gain vs the guard DEN-CP-G (groups worse by more than 5%), nominal / off2x:
G-ACI-run(Group-SCP) +5.7% (1) / +3.5% (1); G-ACI-run(AdaZ) +6.2% (1) / +4.7% (1, Stanford -21.7%);
ACIsub(Group-SCP) +16.6% (0) / +9.8% (1); ACI-run(Group-SCP) +19.0% (0) / +10.7% (1).

- Guarding the per-drive ACI keeps the guard's validity (7/7/6) and is about 4-6% narrower on average.
- ACIsub(Group-SCP) passes 6 of 8 nominal (fails A123 26650 and Stanford), is never worse than Group-SCP by
  more than 5% and is 16.6% narrower than the guard, but holds only 3 groups at 2x offset.
- Adding the adaptive envelope on top of ACI gains about 4-5% more on seven groups and loses about 15-20% on
  Stanford. The envelope's contribution stays secondary to the per-drive correction.

## A5: Stanford model mismatch (2026-12-06)

The Stanford EKF diverges upward during discharge (end of drive: true 3% / estimate 77% on profile 3; 7% / 97%
on profile 7). The 2-RC model identified on the GITT test predicts a voltage 40-275 mV below the measured drive
voltage (rms 44-247 mV on the seven records), mostly through the slow branch (R2 = 16 mOhm, tau2 = 2400 s).
Re-identifying R0, R1, R2, tau1, tau2 on the other drive profiles (same OCV, leave-one-profile-out) gives
5-24 mV rms on the held-out profile; R2 falls to about 1.4 mOhm. The same leave-one-profile-out refit on the
other groups: median rms UM 6 -> 6, HG2 52 -> 45, A123 26650 57 -> 56, Panasonic 81 -> 57, INR 55 -> 32,
30T 73 -> 53 mV, so the other groups' remaining mismatch is mostly not in the resistances.
Implication: the Stanford results in all rounds reflect a badly identified model; fixing it needs per-fold
model identification and regenerated runs.

## A5 fix: Stanford with drive-identified models (2026-12-06)

Scripts: `experiments/r4_st_drivefit.py` (runs, about 10 min; writes `results/r4_st_drivefit_runs.pkl`, not
committed, and `results/r4_st_drivefit_log.txt`), `evaluation/r4_st_eval.py` (`results/r4_st_eval*.csv`,
`results/r4_st_estimator.csv`, `results/r4_st_eval_report.txt`). Nominal scenario only.

Nested per-fold identification: in LOPO fold p, the model for record q is fitted on the drive profiles excluding
p and q (only p when q = p), so the test profile never enters a model of its fold and calibration records are as
out-of-sample as test records. Same OCV, capacity, identify() grid and EKF noise grid as the original build;
noise chosen on 10 s-averaged fit profiles. Same sensor-corruption seeds as the original runs.

Model: R2 1.2-1.8 mOhm (was 16.0), fit 8.8-12.0 mV, in-sample EKF RMSE 1.5-1.9% (original model on its own
characterisation test: 31.8%).
Estimator RMSE on test runs, drive-fit vs original (SOC %): 2.9 vs 19.3, 7.1 vs 6.5, 3.4 vs 42.9, 1.8 vs 7.4,
2.0 vs 6.5, 2.9 vs 22.5, 7.7 vs 45.9 (profiles 1-7). Profile 2 is slightly worse (max |error| 27% vs 14%).

Stanford intervals with drive-fit models: valid for SCP, Group-SCP, v2, guard, ACI-run(Group-SCP),
ACIsub(Group-SCP) and all guarded ACI variants; not valid for AdaZ and the AdaZ-based unguarded ACI (coverage
86.2-87.7%) or the EKF (67.3%). Mean width falls from 46-83% SOC to 12.6-24.8%.
Winkler gain on Stanford vs the guard: ACI-run(Group-SCP) +22.7%, ACIsub(Group-SCP) +22.7%,
G-ACI-run(Group-SCP) +21.2%, G-ACIsub(Group-SCP) +21.8%, v2 -2.8%.

Nominal validity over the eight groups with Stanford replaced by the drive-fit runs (other groups unchanged):
SCP 3, Group-SCP 5, v2 6, guard 8, AdaZ 4, ACI-run(Group-SCP) 5, ACIsub(Group-SCP) 7, every guarded ACI 8.
Caveat: mixed pipelines (only Stanford re-identified); the other groups' models still come from
characterisation tests.

## A5 for all groups: drive-identified models (2026-12-06)

Scripts: `experiments/r4_drivefit_all.py` (per-fold runs `results/r4_df_<key>_<fold>.pkl`, not committed;
logs `results/r4_df_<key>_log.txt`), `evaluation/r4_df_eval.py`, `evaluation/r4_df_report.py`
(`results/r4_df_eval*.csv`, `results/r4_df_estimator_*.csv`, `results/r4_df_report.txt`). Nominal scenario only.

Groups re-identified: UM, HG2, Panasonic, INR, 30T (and Stanford, above). Model for record q in fold p: fitted
on the same-temperature drive records whose profile is neither p nor q's; fallback to the characterisation model
if fewer than 2 fit records remain (logged). EKF noise chosen once per (fold, temperature) on records excluding p
only: the noise grid choice sees calibration records but never test records. A123 unchanged (already identified
on the other cell's drive data); A123 26650 unchanged (1-3 records per temperature, nothing left to fit).

Estimator RMSE on test runs, original -> drive-fit (SOC %): HG2 4.09 -> 2.97, INR 4.52 -> 3.07, Panasonic
11.96 -> 6.16, 30T 7.93 -> 2.42, Stanford 21.57 -> 3.98, UM 3.27 -> 3.17.

Validity over 8 groups, original -> drive-fit: SCP 2 -> 3, Group-SCP 4 -> 4, v2 5 -> 6, guard 7 -> 7 (now fails
HG2, worst group 74%), AdaZ 4 -> 4, ACI-run(Group-SCP) 4 -> 4, ACIsub(Group-SCP) 6 -> 4,
G-ACI-run(Group-SCP) 7 -> 8 (the only method valid on all eight), G-ACI-run(AdaZ) 7 -> 7, G-ACIsub 7 -> 7.

Winkler gain, drive-fit pipeline, mean over groups (groups worse by more than 5%):
vs Group-SCP: v2 -0.5% (3), AdaZ +10.6% (0), ACI-run(Group-SCP) +14.9% (0), ACI-run(AdaZ) +20.3% (0),
G-ACI-run(Group-SCP) +6.4% (1), G-ACI-run(AdaZ) +8.7% (0).
vs the guard: G-ACI-run(Group-SCP) +11.8% (0), G-ACI-run(AdaZ) +13.9% (0), ACI-run(AdaZ) +25.0% (0).

Reading. With better models the adaptive envelope (AdaZ) helps on every group (no loss above 5%, +10.6% mean),
where with the characterisation models it lost 33% on Stanford: the envelope's value depends on model quality,
consistent with the A5 hypothesis. Fixed-form v2 still loses on three groups. Many variants have now been tried
on the same eight groups; any choice among them must be confirmed on fresh data.

## Stress test on the drive-identified pipeline (2026-12-06)

Scripts: `experiments/r4_drivefit_all.py <key> drift|off2x` (now takes a scenario: only the test-profile records
of each fold are regenerated with the fault; model fitting and EKF tuning stay nominal),
`experiments/r4_st_drivefit_stress.py`, `evaluation/r4_df_stress_eval.py`, `evaluation/r4_dfs_report.py`
(`results/r4_dfs_eval*.csv`, `results/r4_dfs_report.txt`). Calibration on nominal drive-fit runs, test on faulted
runs of the held-out profile. A123 and A123 26650 use their original runs and stress runs, as in the nominal table.

Validity (nominal / drift / off2x): SCP 3/5/2, Group-SCP 4/6/0, v2 6/6/1, guard 7/7/5, AdaZ 4/6/1,
ACI-run(Group-SCP) 4/6/2, ACI-run(AdaZ) 4/6/1, G-ACI-run(Group-SCP) 8/7/5, G-ACI-run(AdaZ) 7/7/6,
G-ACIsub(Group-SCP) 7/7/3, G-ACIsub(AdaZ) 7/7/5.

Winkler gain vs the guard, mean over groups (groups worse by more than 5%), drift / off2x:
G-ACI-run(Group-SCP) +12.0% (0) / +4.6% (0); G-ACI-run(AdaZ) +14.3% (0) / +7.8% (0);
ACI-run(AdaZ) +26.8% (0) / +13.3% (0).

Reading. The two leading candidates are G-ACI-run(AdaZ) (7/7/6; +13.9 / +14.3 / +7.8% vs the guard, no group
worse) and G-ACI-run(Group-SCP) (8/7/5; +11.8 / +12.0 / +4.6%). At 2x offset Stanford and UM remain hard for
every method (best worst-group 84% and 86%, both from the guard family).

## Phase 3: fresh-data search (2026-12-06)

Used so far (never eligible for confirmation): CALCE A123 LFP, UM (University of Malaya) LFP 18650 1100 mAh,
LG HG2, A123 26650 m1b (de Souza), Panasonic 18650PF, CALCE INR 18650-20R, Samsung 30T, Stanford 49 Ah LFP.

Candidates (none of their drive-cycle data has been loaded or analysed in this project):
1. Turnigy Graphene 5000 mAh (Kollmeyer, McMaster; Mendeley 10.17632/4fx8cjprxm.1, CC BY 4.0): six temperatures,
   HPPC, C/20, capacity tests, UDDS/HWFET/LA92/US06 + eight mixed cycles; same format as HG2/30T.
2. UM Panasonic NCR18650B and Murata VTC6 (same Mendeley record as the UM LFP cell, 10.17632/29kw38kzwj.1):
   in the download already on disk but never loaded; same protocol as UM LFP.
3. LG INR21700 M50LT (Yao and Kowal, TU Berlin DepositOnce, CC BY 4.0, 1.02 GB): three cells, twelve drive cycles,
   five temperatures, reference SOC by coulomb counting; characterisation content to be checked in its Readme.
4. CALB L148N58A 58 Ah prismatic NMC (Fasolato et al., Mendeley 10.17632/ycx459r5c3.2): eleven cells, WLTP/UDDS/US06,
   10/25/40 degC, HPPC, EIS.
No fresh LFP drive-cycle dataset with characterisation tests was found. Rule from here: fresh data may be
downloaded and converted, but no estimator or interval method is run on it until the Phase 4 plan is filed.

### Phase 3 data check (2026-12-06; file structure and characterisation tests only, no drive data analysed)

- Turnigy Graphene 5 Ah: unzipped (.mat only) to data/raw/turnigy. Drive cycles at 40, 25, 10, 0, -10 degC
  (UDDS, HWFET, LA92, US06, Mixed1-8; Mixed2 missing at 0 degC); -20 degC has characterisation only. HPPC, C/20,
  Cap_1C at every temperature; 25 degC has two HPPC and two UDDS files (duplicate rule to be fixed in the plan).
- Panasonic NCR18650B (NCA) and Murata VTC6 (NMC), UM download: drive-cycle workbooks with an HPPC sheet at
  25, 45, 5 and -5 degC (Murata 25 degC: DST, FUDS, UDDS, HPPC only). Same format as the UM LFP cell.
- LG M50LT (TU Berlin): 3 cells x 4 cycles each at 5, 15, 25, 35, 45 degC, every cycle from 100% after a 2 h rest
  to 2.5 V. The only characterisation test is a 1C charge/discharge capacity test at 25 degC: no OCV or HPPC test.
- CALB not downloaded (about 7 GB).

## Phase 4, step 1: fresh-data loaders (2026-12-06; structure only, no estimator or interval method run)

Loader: `src/data_fresh.py` (rules copied from the HG2 and UM loaders). Structure report: `results/r4_fresh_structure.txt`
(durations, start voltages, capacities, peak currents, OCV ranges only).
Structural rules fixed from this check, before any estimator run on fresh data:
- Turnigy: duplicated drive file -> the one with the largest discharged charge (25 degC UDDS: the first file
  stopped at 3.72 of 4.71 Ah); records discharging < 50% of Q excluded (25 degC Mixed2, -10 degC Mixed5).
  57 records at 40, 25, 10, 0, -10 degC.
- Panasonic: UDDS / WLTS / US06 labelled by peak current (3.00 / 2.95 / 3.89 A in every consistent workbook);
  relabels the rotated -5 degC sheets. 20 records at 45, 25, 5, -5 degC.
- Murata: -5 degC only (the other workbooks are unsplit cycler exports, the 45 degC one a pulse test). 5 records.
- LG M50LT (secondary): 60 records (12 cycles x 5 temperatures, three cells), 1 s bin means of the 10 Hz files;
  pseudo-OCV = mean of the 1C CC-charge and 1C discharge curves of each cell's 25 degC capacity test.
Primary fresh data: 82 records (Turnigy 57, Panasonic 20, Murata 5).

## Phase 4, step 2: confirmatory pipeline and plan (2026-12-06)

Scripts: `experiments/r4_confirm_runs.py`, `evaluation/r4_confirm_eval.py`, `evaluation/r4_confirm_tests.py`,
`evaluation/r4_confirm_pooled.py`. Plan: `evaluation/ANALYSIS_PLAN.round4.md`, hashes of every frozen file:
`evaluation/ANALYSIS_PLAN.round4.sha256`.
Dry run on the old UM group only: the run generator reproduces `experiments/r4_drivefit_all.py` bit for bit (all 3,000
runs identical in s_hat and z); the evaluation reproduces the exploratory UM row of G-ACI-run(AdaZ) (coverage 96.6%,
worst subgroup 91.7%); the test script runs end to end (`results/r4c_tests_dryrun.json`; old data, no meaning).
Dry-run outputs: `results/r4c_eval_um.csv`, `results/r4c_units_um.csv`, `results/r4c_um_log*.txt`.
Nothing has been run on the fresh drive data.

## Phase 4, step 3: plan filed on OSF (2026-12-06, about 23:39 IST)

OSF registration https://osf.io/h6238 (Open-Ended Registration, CC-BY 4.0), submitted 2026-12-06 and pending the
admin approval step at the time of writing. The registration's summary contains `evaluation/ANALYSIS_PLAN.round4.md`
verbatim and the 22 hashes of `evaluation/ANALYSIS_PLAN.round4.sha256`; its description cites commit
eea3ad194fce3f9b2d776f72c61506d251d906f8. Foreknowledge level declared: "Authors' limited observation of the data
could not influence their analysis decisions" (structure check only, see Phase 4 step 1).
Nothing had been run on the fresh drive data when the registration was submitted.

### Phase 5 deviation 1 (2026-12-07, before any result)

The first confirmatory run (pana, nominal) stopped with FileNotFoundError: src/data_fresh.py reads the Panasonic and
Murata workbooks from data/raw/umfresh/, where they had been placed in the analyst's workspace for the structure check,
but on the run machine they existed only under data/raw/um/Battery Test Data/. Fix: the two folders were copied into
data/raw/umfresh/ (data only; data/ is git-ignored). The 8 copied workbooks have the same SHA-256 as the files used
for the structure check. No code changed; the 22 locked hashes still verify. No run had produced output.

### Phase 5 deviation 2 (2026-12-07; check (a) completed before any evaluation, check (b) before the murata evaluation)

Doubled run chain. The run chain started at 11:16 kept running after the analyst's session ended, but the tooling
reported it as stopped, and a second chain was started that waited for the pana nominal process to exit. From 12:00
both chains ran murata nominal at the same time, and from 12:08 both ran tg nominal, writing the same output files
(the second tg process ended at about 13:24, exit 127, when that chain was torn down). Two further chains started at
13:25 were killed before they launched any run. The original chain then completed every pana, murata and tg run
(nominal, drift, off2x) on its own. Checks: (a) integrity of all 66 pana/murata/tg pickle files: run counts as expected
(nominal folds pana 800, murata 200, tg 2280; drift and off2x as in the run logs), every (seg, run) key unique, every
s_hat and z array finite; (b) determinism: murata nominal was rerun alone (19:04-19:11) and reproduced all five fold
pickles and results/r4c_murata_log.txt with identical SHA-256. tg nominal was not rerun (about 4 h); it is covered by
check (a).

m50 data placement. src/data_fresh.py reads data/raw/m50lt/2_preprocessed/ and data/raw/m50lt/0_raw/, but on the
run machine both folders existed only one level down, under data/raw/m50lt/Lithium-Ion Battery Drive Cycle Dataset/.
The loader's glob matched nothing, so m50 nominal and m50 drift exited 0 with zero folds and empty outputs, and m50
off2x was never started. Fix: the two folders were copied up into data/raw/m50lt/ (data only; data/ is git-ignored).
The 63 copied files give the same combined hash as the files used for the structure check
(447fe331f601da7a..., from `find 2_preprocessed 0_raw -type f | LC_ALL=C sort | xargs -d '\n' sha256sum --text |
sha256sum`; under Git Bash on Windows the default binary-mode line format gives a different outer hash for the same
files). m50 nominal, drift and off2x are being rerun one after another (started 19:04); their outcome will be added as
a dated note under this entry. No code changed; the 22 locked hashes verified at the time of writing.

Addendum (2026-12-08): m50 nominal, drift and off2x completed with exit 0 and the expected fold counts (12 folds
each; 2400 runs per fold for nominal, 200 for drift and off2x); the 22 locked hashes verified after the run.
The first m50 drift run (started 2026-12-07 23:00) stopped when the run machine went to sleep at 00:14 on 2026-12-08
(exit 4, 10 of 12 folds, no traceback; its log is kept as results/r4c_run_m50_drift_interrupted.log). m50 drift was
then rerun in full (11:51-13:05) and m50 off2x run (13:05-14:18), with no code change. All 36 m50 pickle files pass
check (a). Adding m50 changes none of the pre-registered results: m50 enters only the secondary set (plan section 5),
and the primary block of results/r4c_tests.json is identical before and after the m50 evaluation (H1 passed: 3/3
groups valid, pooled coverage 95.73 %, worst subgroup 91.06 %; H2 not passed: p = 0.05449, n = 82, mean relative
gain 0.0368).
