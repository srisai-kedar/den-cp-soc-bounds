# Pre-registered analysis plan (written 2026-12-05 before any interval method was scored)

## Data and folds
- Characterisation cell A provides OCV (discharge branch), ECM, capacity table Q(T), EKF tuning.
- Target cell B (the other A123 cell) provides calibration and test data.
- Fold = (A->B direction) x (calibration profile p in {DST, US06, FUDS}) -> 6 folds.
  Calibration runs: cell B, profile p, sensor seeds 0-9 (per mode). Test runs: cell B, the two
  other profiles, seeds 10-19. Results are pooled over folds.
- Unit of statistical inference: test segment within fold (cell x temperature x profile x fold),
  i.e. scores are averaged over runs and time inside a segment before any test.

## Target
Two-sided 90 % intervals (alpha = 0.10) for SOC; scored every ~10 s.

## Methods (fixed list)
- EKF-3s: s_hat +- 1.645 sqrt(P) (Gaussian 90 %)
- SCP: split conformal, score |e|
- SCP-sqrtP: normalised conformal, score |e| / sqrt(P)
- Mondrian-SOC: split conformal per estimated-SOC bin (0-.1,.1-.3,.3-.7,.7-.9,.9-1)
- CQR: conformalised quantile regression (gradient boosting; features s_hat, sqrt(P), V, I, T,
  time since start, |Ah| since start, wake flag); trained on calibration seeds 0-4,
  conformalised on seeds 5-9
- DE-GRU (+CP): deep-ensemble GRU estimator trained on cell A, raw and conformalised
- PROPOSED (DEN-CP): score |e| / (c0 + z), c0 = 0.005, Mondrian by temperature band
  (<=0 C, 10-30 C, >=40 C)

## Endpoints
- Primary: mean Winkler interval score (alpha = 0.10), PROPOSED vs each baseline;
  paired per inference unit; two-sided sign-flip randomisation test (100 000 draws);
  Holm correction over the family {all baselines}.
- Co-primary validity: marginal coverage and worst-group coverage over the groups
  true-SOC region (5 bins), temperature band (3), start mode (anchor/wake).
- Secondary: mean width; coverage in the plateau region (true SOC 0.3-0.7);
  stranded SOC and violation rate of a one-sided 95 % lower bound used as the cut-off rule
  (stop when lower bound <= 5 % SOC; violation if true SOC < 5 % at stop), anchor-mode runs.
- Ablations (descriptive, no hypothesis tests): z without gain contraction, z without the
  model-error term, no temperature Mondrian, sensor spec x0.5 / x2, c0 in {0, 0.0025, 0.01},
  CQR with z added as a feature.
- Contrast experiment: identical pipeline on LG HG2 (NMC, sloped OCV); prediction: smaller gain.

## Amendment 1 (2026-12-05T11:24:04+05:30, before any interval method was scored)
Seeds 0-9 / 10-19 would put all early wake starts (f = 0.2, 0.35) in calibration and all late
starts in test, because wake runs are indexed by start fraction. Changed to: within each
(segment, mode), runs with even index -> calibration, odd index -> test. CQR uses calibration
runs with index % 4 == 0 for training and % 4 == 2 for conformalisation.

## Amendment 2 (2026-12-05T11:26:00+05:30, after first scoring of the A123 folds)
The A123 cross-cell folds have now been inspected and are reclassified as DEVELOPMENT data:
method refinements (Mondrian keys, envelope terms) are chosen on them. CONFIRMATORY data,
not yet loaded by any scoring code: (i) the UM LiFePO4 1100 mAh cell (Mendeley 29kw38kzwj),
(ii) LG HG2 NMC (Mendeley b5mj79w5w9) for the chemistry contrast. The final method is frozen
(code hash recorded below) before either confirmatory set is scored. The paper reports
development and confirmatory results separately.

## Amendment 3 (2026-12-05T11:32:21+05:30, after the pre-registered cut-off endpoint was computed)
The pre-registered pointwise one-sided bounds all exceed the 5 % violation target when used as
a stopping rule (first-passage selection). Added, and labelled post hoc in the paper:
run-level conformal stopping. For a scale w_k (method-specific: 1, sqrt(P), c0+z), each
calibration run gets lambda* = min_{k <= k*} (s_hat_k - S_MIN)/w_k, k* = last sample with
s_true >= S_MIN. lambda_hat = conformal (1-alpha) quantile of lambda* over calibration runs.
Rule: stop at first k with s_hat_k - lambda_hat w_k <= S_MIN. Guarantee: P(violation) <= alpha
for an exchangeable new run. Endpoints: violation rate and stranded SOC; alpha = 0.05 and 0.10.

## Amendment 4 — METHOD FROZEN (2026-12-05T11:40:47+05:30), before any confirmatory scoring
Frozen DEN-CP: score |e|/(c0+z), c0 = 0.005; z = closed-loop drift envelope with SOC-dependent
model-error map from characterisation residuals; Mondrian key = temperature band x start type.
Code hashes:
9be3026951d21168f56e4c4ca06c724eca5c81a26f92bc023602b179df55dacf  src/sim.py
437e3b020f5fd4e0664a9ddeea43c9529adbf521f5224638870897024265b68d  src/ecm.py
98b06570170c3ff7fb8388f7c507fdb307b44c44f473d774bc5e4aa48acdb4ca  evaluation/methods.py

Confirmatory protocol (fixed now):
- Estimator per (cell, temperature) from characterisation tests only: OCV (UM: 1-h rest points of
  HPPC; HG2: C/20 discharge), ECM + model-error map from the HPPC test, Q_hat from the capacity test
  (UM: HPPC delivered charge; HG2: 1C capacity test). EKF (r, q) tuned on the HPPC run only, same grid.
- Sensor spec scaled with nominal capacity (B_MAX = 0.025 A x Q_nom/1.1 Ah); all other constants unchanged.
- UM-LFP folds: calibration profile p in {DST, FUDS, UDDS, WLTS, US06} (even runs), test = other four
  profiles (odd runs); 5 folds. HG2 folds: calibration p in {UDDS, HWFET, LA92, US06}, test = all other
  profiles incl. Mixed1-8; 4 folds. HG2 segments must start full (V0 >= 4.15 V).
- Learned baselines (CQR, DE-GRU) train on calibration runs with index %4 == 0, conformalise on %4 == 2.
- Same endpoints and tests as above. Cut-off reserve S_MIN: UM 0.05; HG2 0.10 (HG2 drive files stop at ~5 % SOC).
- Prediction for HG2 (sloped OCV): smaller DEN-CP advantage than on LFP.

## Data-cleaning note (2026-12-05T12:15:26+05:30)
HG2 10 degC LA92 raw file holds 2 non-finite samples; the loader now drops non-finite rows for all
HG2 files. HG2 runs regenerated with identical seeds. UM results unaffected.

## Amendment 5 — v2 PRE-REGISTRATION (2026-12-05T15:13:33+05:30), before any v2 confirmatory data is loaded
Development data for v2: A123 (2 cells), UM LFP, LG HG2 (all previously scored; now development only).
Candidates screened (fixed list, no others): V2a DEN x Mondrian(T,start,SOC5), V2b DEN x Mondrian(T,start,SOC3),
V2c DEN x Mondrian(SOC5). Selection rule: best unit-level Winkler across the 3 development sets with worst-group
coverage >= 80 % on at least 2 of 3. V2a and V2b tie on Winkler (A123 15.4/15.4, HG2 13.0/12.9, UM 8.3/8.7);
V2b selected for higher HG2 worst-group coverage (66.3 vs 55.0) and fewer bins.

FROZEN v2 ("DEN-CP"): score |e|/(c0+z), c0 = 0.005, z as in Amendment 4; Mondrian key = temperature band
(<=0, 10-30, >=40 C) x start type (anchor/wake) x estimated-SOC region (<0.3, 0.3-0.9, >=0.9); a cell with < 50
calibration points falls back to the (temperature band x start type) key. Code: evaluation/methods.py::v2_den(soc_bins=SOC3).
Hashes:
9be3026951d21168f56e4c4ca06c724eca5c81a26f92bc023602b179df55dacf  src/sim.py
437e3b020f5fd4e0664a9ddeea43c9529adbf521f5224638870897024265b68d  src/ecm.py
2d10c00793a1d72b899f4afb5bbdb632a308b47895dec079f0fa6e53d58dcd47  evaluation/methods.py

CONFIRMATORY DATA (never loaded by any code before this amendment):
 (1) A123 26650 m1b LFP, Univ. Colorado (Mendeley p8kf893yv3); (2) 49 Ah LFP pouch, Stanford (Mendeley 68rs3d99zc);
 (3) Panasonic 18650PF NCA, Kollmeyer (Mendeley wykht8y7tg).
Protocol: estimator per (cell, temperature) from characterisation tests only (OCV test, pulse/HPPC/GITT test for ECM
and model-error map, capacity test), EKF tuned on the characterisation run with the same grid; sensor spec scaled
with nominal capacity. Calibration: leave-one-profile-out over the drive-cycle files (calibrate on all other
profiles, even runs; test the held-out profile, odd runs). If a dataset has fewer than 3 drive files, files are
split into contiguous halves by time and the folds are formed over halves (declared per dataset before scoring).
Methods: DEN-CP v2, DEN-CP v1, SCP, Mondrian-SOC, SCP x Mondrian(T,start,SOC3), EKF +-1.645 sqrt(P), CQR.
DE-GRU is dropped (dominated by >= 50 % Winkler on every development set; training cost).
Endpoints (alpha = 0.10):
 Co-primary 1 (validity): marginal coverage >= 88 % and worst-group coverage >= 80 % (groups: true-SOC region,
   temperature band, start type).
 Co-primary 2 (efficiency): unit-level Winkler score of DEN-CP v2 vs each baseline; two-sided sign-flip test,
   Holm over baselines, per dataset and pooled over the 3 datasets (unit = test segment).
 Efficiency claims are made only against baselines that also meet co-primary 1; comparisons with methods that
 fail it are reported but described as such.
Whatever the outcome, no method change after confirmatory scoring.

## Amendment 6 — declared data choices for v2 confirmatory sets (2026-12-05T15:38:15+05:30), before any scoring
Recorded from format inspection only (no estimator run, no interval scored):
- Stanford 49 Ah LFP: 7 real-driving files at 25 C starting at the provided soc_start (0.5-0.985); reference SOC =
  soc_start + coulomb count / Q_ref, Q_ref = C/12 discharge capacity (50.0 Ah). Start modes: anchor = exact soc_start
  (z0 = 0); wake = stored SOC +-5 % at fractions 0.2/0.35/0.5/0.65 (as for all cells). Characterisation: OCV from
  GITT C/6 discharge rest ends (>= 20 min); ECM, model-error map and EKF tuning on the GITT C/6 discharge record
  resampled to 10-s means (the record is 226 h long). Data resampled to 1-s means (raw 10 Hz).
- Panasonic 18650PF NCA: 45 drive files (9 profiles x 5 temperatures). The Kollmeyer protocol charges fully before
  every drive file; low first voltages at <= 0 C are the first loaded sample, so no start-voltage filter is applied.
  OCV from the 25 C C/20 discharge at all temperatures; Q_hat = 25 C C/20 capacity (2.995 Ah) at all temperatures;
  ECM + model-error map from each temperature's 5-pulse HPPC file (SOC = 1 + q/Q_c20; the cold files cover only the
  top 9-45 % of SOC, so uncovered map bins take the overall fit RMSE).
- LOPO folds: Stanford over its 7 profiles; Panasonic over its 9 profiles (all temperatures pooled per profile).
- A123 26650 LFP: loader to be declared in Amendment 7 after format inspection, before scoring.
- Fix (2026-12-05T15:51:39+05:30): Stanford OCV used PCHIP extrapolation beyond the last GITT rest point (98.1 % SOC), giving -6.3 V
  at SOC = 1 and a diverging EKF on the characterisation record (found on characterisation data only). OCV is now
  edge-held outside the measured range. No drive-file result had been inspected.
- Fix (2026-12-05T15:58:08+05:30): Panasonic HPPC SOC. The pulse file omits the 10 % step discharges (logged in a separate file at
  < 1 sample per 5 min). Each pulse block (logging gap > 60 s) now gets its start SOC from its first relaxed voltage
  through the inverse 25 C C/20 OCV, then coulomb counting within the block. Characterisation data only; no drive
  result inspected.

## Amendment 7 — A123 26650 declared choices (2026-12-05T16:11:32+05:30), before any scoring
Plett ESC protocol data. Per temperature, the first DYN file (sorted name) is the characterisation record (ECM,
model-error map, EKF tuning; SOC = 1 - net Ah / (script1 + script2 net Ah)); OCV = discharge branch of the OCV
test script1 at that temperature; Q_hat = that file's total capacity. TEST files (8): DYN_10/15/20_N15 (-15 C),
DYN_15_N05 (-5 C), DYN_50_P25 and A003_DYN_25_P25 (second cell) at 25 C, UDDS_P25, UDDS_P35 (UDDS reference SOC
normalised by the characterisation capacity at that temperature; UDDS does not reach cut-off). Temperatures with a
single DYN file contribute characterisation only. LOPO folds over the 8 test files. Raw current sign flipped
(Plett: + = discharge).
- A123 26650 sign conventions (format check): DYN and OCV-script files and the UDDS files use opposite current
  signs; each is converted to + = charge, verified against the files' own disAh/chgAh counters.

## Confirmatory outcome for v2 (2026-12-05T16:25:48+05:30) — recorded as observed, no method change follows
Co-primary 1 (validity: cov >= 88 %, worst-group >= 80 %): DEN-CP v2 FAILED on A123 26650 (80.5 / 53.9) and on
Stanford 49 Ah (87.2 / 40.2); PASSED on Panasonic NCA (89.2 / 82.7). On Stanford no method passed.
Co-primary 2 (efficiency): Panasonic: v2 better than SCP (-17 %, Holm p = 0.030), Mondrian-SOC (-22 %, 0.031),
v1 (-6 %, < 0.001); tie with SCP x Mondrian(T,start,SOC3) (+3 %, 0.21). A123 26650: v2 worse than SCP (+43 %,
0.048). Pooled over the three sets: v2 vs SCP -15 % (Holm p = 0.097, n.s.).
Conclusion: the pre-registered v2 claim is NOT confirmed on the LFP cells.

## Amendment 8 — added baseline (2026-12-05T17:46:25+05:30), after all confirmatory scoring; reported as a late addition
Sage-Husa adaptive EKF (AEKF), interval = AEKF SOC estimate +- 1.645 sqrt(P_soc). Added in response to the internal
review ("only a plain EKF was compared"). Fixed before running: forgetting factor b = 0.98; adaptive measurement noise
R_k = (1-d_k) R_{k-1} + d_k (nu_k^2 - H P^- H^T) clipped to >= 1e-6 V^2; adaptive SOC process noise
Q_k = (1-d_k) Q_{k-1} + d_k K_soc^2 nu_k^2 clipped to [1e-12, 1e-4]; d_k = (1-b)/(1-b^(k+1)); initial R, Q = the tuned
EKF values. Same corrupted measurements (identical RNG replay), same test runs (odd index) and metrics as Table I.
No change to any frozen method.

## Amendment 8 — GUARDED v2 PRE-REGISTRATION (2026-12-05T17:48:08+05:30); new datasets not yet downloaded or loaded
Method under test ("DEN-CP-G"): half-width = max(DEN-CP v2 half-width, pooled SCP half-width), both calibrated on the
same calibration set; interval clipped to [0, 1]. Code: evaluation/exploratory_guard.py::guard (unchanged since
results/exploratory_guard_*.csv were produced). No parameter is changed.
Confirmatory data (never loaded by any code before this amendment):
 (1) CALCE INR 18650-20R (NMC), DST/FUDS/US06/BJDST at 0/25/45 C, starts at 80 % and 50 % SOC;
 (2) Samsung INR21700 30T (NMC), Kollmeyer, Mendeley 9xyvy2njj3.
No fresh public LFP drive dataset remains; the claim is limited to these two cells.
Protocol: identical to Amendment 5 (characterisation-only estimators, EKF tuning grid, sensor spec scaled with
capacity, 20 anchor + 20 wake runs, leave-one-profile-out folds). Dataset-specific format choices are declared in a
further amendment after format inspection and before any estimator run.
Endpoints (alpha = 0.10), per dataset and pooled over both:
 Co-primary 1 (validity): marginal coverage >= 88 % and worst-group coverage >= 80 % (true-SOC region, temperature
   band, start type).
 Co-primary 2 (efficiency): segment-level Winkler score of DEN-CP-G vs SCP (primary comparator); two-sided sign-flip
   test; Holm over the comparator family {SCP, Mondrian-SOC, SCP x Mondrian(T,start,SOC3), DEN-CP v2, EKF,
   Sage-Husa AEKF, CQR}.
 Claim is CONFIRMED only if DEN-CP-G passes co-primary 1 on both datasets and beats SCP in the pooled test at
 Holm-adjusted p < 0.05. Otherwise it is reported as not confirmed. No method change after scoring.
Baseline addition (declared now, after the v2 confirmatory test): Sage-Husa adaptive EKF (+-1.645 sqrt(P)), run on
all cells with the same sensor corruptions; labelled in the paper as a late-added baseline.
fe4d6bb43543cb64353bd0ba7cde920ee9566c12087b851ae50ef14f5d3ea418  evaluation/exploratory_guard.py
2d10c00793a1d72b899f4afb5bbdb632a308b47895dec079f0fa6e53d58dcd47  evaluation/methods.py
9be3026951d21168f56e4c4ca06c724eca5c81a26f92bc023602b179df55dacf  src/sim.py
437e3b020f5fd4e0664a9ddeea43c9529adbf521f5224638870897024265b68d  src/ecm.py

## Amendment 9 — declared choices for the guarded-method confirmatory data (2026-12-05T17:58:08+05:30), before any estimator run
CALCE INR 18650-20R: drive cell SP2, 24 records (4 profiles x {80, 50 % start} x {0, 25, 45 C}); drive = protocol step 7
onward to cut-off; reference SOC = 1 - Ah since the start of the 1-A pre-discharge (step 5, after the full charge) /
Ah from there to cut-off; anchor runs start at the recorded start SOC (0.50-0.81). Characterisation: SP1 low-current
OCV (discharge branch) and Q_hat (its discharged Ah) at the same temperature; SP3 incremental-current OCV test (1-A
pulses, 2-h rests) for ECM, model-error map and EKF tuning. LOPO folds over the 4 profiles (both start levels of the
held-out profile are tested). Sensor spec scaled to 2.0 Ah.
Samsung 30T: HG2 rules (1C-capacity Q, C/20 OCV, HPPC cut at deepest discharge, files must start >= 4.15 V, which
excludes Mixed4 at all six temperatures and Mixed8 at -20/-10/0/10 C: 62 records). LOPO over the 4 standard profiles
(UDDS, HWFET, LA92, US06), Mixed files always in calibration... (as for HG2, the held-out fold tests only its own
profile; Mixed records are calibration-only). Sensor spec scaled to 3.0 Ah.
- Clarification of the Samsung fold sentence above (typo, no change of meaning): folds hold out one of UDDS, HWFET,
  LA92, US06 in turn (odd runs tested); calibration = all other records incl. the Mixed ones (even runs).

## Confirmatory outcome for DEN-CP-G (2026-12-05T18:14:50+05:30) — recorded as observed, no method change follows
Co-primary 1 (validity): PASSED on both sets (INR 95.3 % / worst 88.4 %; Samsung 30T 97.6 % / 94.5 %).
Co-primary 2 (efficiency, primary comparator SCP, pooled over 48 segments): mean interval score 21.8 % lower than SCP,
Holm-adjusted p = 0.104 (unadjusted 0.052); median segment gain 0 %, better in 29 % of segments.
Conclusion per the pre-registered rule: the guarded claim is NOT confirmed (validity yes, efficiency gain not
significant; the guard is conservative, 95-98 % coverage).
Secondary observations (comparators, not hypotheses): DEN-CP v2 passed validity on both NMC sets (88.0/81.3;
93.9/90.7) with interval scores 11.6 and 21.0 vs SCP 18.3 and 36.8; SCP failed worst-group validity on INR (75.7);
CQR was valid on INR (best score, 5.8) and invalid on Samsung (68.0 %); EKF (14-28 %) and Sage-Husa AEKF (3-15 %)
covered far below nominal.

## Amendment 10 — spec-adaptive envelope, DEVELOPMENT ONLY (2026-12-05T18:37:10+05:30); not taken to a confirmatory test
Idea: per-cell capacity tolerance eps_cell = max(3 %, |Q_table/Q_SOH - 1| + 2 %), Q_SOH = true capacity x (1 + U(+-2 %)),
in z = z_B + (G + eps_cell) z_I + z_m (exact decomposition of the frozen z; reconstruction error 8e-16).
Candidates fixed in advance: SA-v2 (v2 groups), SA-v1 (v1 groups). Development on all eight previously scored groups.
Result: SA-v2 valid on 5/8 groups (same as v2), invalid on A123 26650 (81.5 %, worst 52.6 %): on the A003 record the
widened tolerance raised the median envelope only from 0.020 to 0.034 because the filter's voltage corrections, which
contract z, pull toward a wrong SOC (model mismatch of a different, likely aged cell), so coverage stayed 30 %.
Pooled efficiency vs SCP: SA-v2 -34.4 % (v2 -28.4 %). Decision: the idea does not fix the failure it targets; no
confirmatory test is run and CALB data are not used. The submitted paper is draft v2.

## Amendment 11 — reporting fixes after an external review of draft v2 (2026-12-05T20:41:13+05:30); no method change
Late-added baseline: bias-augmented EKF (offset state, prior variance B_MAX^2/3, q_b = 1e-10 A^2/step), same seeds and
corruptions, scored on the test runs of all eight groups: coverage 4.8-80.7 %, worst group 0-38 %.
Sensitivity (descriptive): DEN-CP v2 with the envelope spec x0.5 / x2 (stored z_half / z_double) on all eight groups:
coverage change <= 0.9 points, interval-score change <= 1.2 points; valid on 5 / 4 groups (x1: 5).
Spearman rho(z, |e|) added for INR (0.71; sqrt(P) 0.71) and Samsung 30T (0.83; 0.36).
Uniform validity bar (cov >= 88 %, worst >= 80 %) applied to every method and round in the manuscript.

## Amendment 12 — second external review of draft v3 (2026-12-05T22:29:25+05:30); no change to any frozen method
All analyses below are exploratory or descriptive and are labelled so in the manuscript.
1. Bias-augmented EKF. Diagnostic (baselines/baekf_diag.py, anchor runs, EKF noise settings): on ECM-consistent voltage
   the bias state lowers SOC RMSE vs the EKF on 6/7 groups; on measured voltage it raises it on 5/7 (offset state absorbs
   ECM voltage error). INR sweep (baselines/baekf_sweep.py, selected on test records): q_b 1e-12..1e-6 hardly matters;
   r = 64 r_EKF gives RMSE 2.61 % vs EKF 2.99 %, coverage 75 %. The baseline is therefore re-tuned like the EKF
   (baselines/tune_baekf.py: same characterization records, seeds, r and q_soc grid, q_b = 1e-10) and re-run on all
   groups (BAEKF_TUNED=1 baselines/baekf_runs.py -> results/baekft_*). Table I now reports this version: coverage 5.6-80.3 %.
2. LG HG2 Kalman rows of Table I re-scored on the 24 LOPO records used by every other HG2 row (they had used all 60;
   evaluation/kalman_hg2_lopo.py).
3. Envelope isolation (evaluation/envelope_isolation.py): v2 vs SCP with the same groups, all eight groups, segment
   level, Holm over the eight; v1 vs SCP with v1 groups (exploratory); v2 on INR/30T against the v2 baselines
   (secondary: v2 was a pre-specified comparator in Amendment 8, its tests were not pre-registered).
4. Fault-form stress test (experiments/stress_runs.py, evaluation/stress_eval.py): calibration on nominal runs,
   test runs re-generated with (a) a linearly drifting offset within +-B, (b) a constant offset within +-2B; same seeds
   (verified: nominal mode reproduces the stored runs exactly; off2x offsets are exactly 2x the nominal draws).
   CQR omitted for compute. Validity counts (nominal / drift / 2x): v2 5/5/2, guard 7/7/6, same-group SCP 4/4/1, SCP 2/2/1.
5. Reporting: CQR split described correctly (half of the calibration runs to train, half to conformalize; the v3 text
   was wrong); admissibility of every efficiency comparison marked in Table II; conclusion (iv) and abstract rewritten.

## Amendment 13 — CQR data split, clarified (2026-12-06T10:20:44+05:30); no re-run, no method or result change
evaluation/methods.py:cqr (frozen hash 2d10c007...) has always trained its quantile models on calibration runs with
run_idx % 4 == 0 and conformalized on calibration runs with run_idx % 4 == 2. Calibration runs are the even run_idx, so
CQR uses ALL calibration runs, split half/half; odd runs are test runs for every method. Drafts v1-v3 described this as
"one quarter / one quarter, half unused", which was a description error only. All CQR numbers in every draft were
produced by this code and are unchanged. Corrected in draft v4 (Section III-D).

## Amendment 14 — LG HG2 Kalman-bound rows of Table I, rescored (2026-12-06T10:20:44+05:30); records Amendment 12 item 2 separately
Before: EKF, Sage-Husa AEKF and bias-augmented EKF on HG2 were scored on all 60 HG2 test records (calibration-free),
while every conformal HG2 row used the 24 records of the LOPO profiles. After (draft v4 onward): all HG2 rows use the
same 24 records (evaluation/kalman_hg2_lopo.py -> results/kalman_hg2_lopo.csv). Coverage before -> after: EKF
38.5 -> 35.8 %, AEKF 10.3 -> 7.7 %; bias-augmented EKF reported only in its re-tuned form (41.2 %). No range quoted in
the text changes. The EKF value 35.8 % is reproduced independently by evaluation/stress_eval.py (nominal scenario).

## Amendment 15 — reporting changes for draft v5 (2026-12-06T10:20:44+05:30); no analysis change
1. Abstract, contributions, conclusion: v2 vs SCP with the same groups was worse on TWO groups (A123 26650 -21.7 %,
   Holm p = 0.077; Stanford -4.3 %, p = 0.97), neither significant; v4 said "one" in three places (text error).
2. Abstract adds: in the pre-registered v2 round the pooled gain over identically grouped SCP was 0 % (p = 0.93).
3. Fault-form stress results summarized in a table (evaluation/stress_table.py -> paper/table_stress.tex).
Numbering note: two consecutive entries above are both headed "Amendment 8" (added baseline; guarded-v2
pre-registration). They are referred to as 8a and 8b; the original headings are left unedited (append-only rule).

## Amendment 16 — Samsung 30T Kalman rows rescored; draft v6 framing (2026-12-06T10:58:43+05:30); no method change
1. Same issue as Amendment 14, found on 30T: the Sage-Husa AEKF and bias-augmented EKF rows had been scored on all 62
   30T test records, while every other 30T row uses the 24 records of the LOPO test profiles (UDDS, HWFET, LA92, US06;
   the other 38 records only enter calibration). Rescored on the 24 (evaluation/kalman_hg2_lopo.py now covers hg2 and
   s30). Coverage: AEKF 15.1 -> 15.1 %, bias-augmented EKF 27.9 -> 25.7 %; EKF on the 24 records reproduces Table I
   (28.4 %). No range quoted in the text changes.
2. Draft v6 is framed as a benchmark: the abstract and contributions report that DEN-CP's and the guard's
   pre-registered efficiency claims were not confirmed (pooled v2 vs SCP 15 %, Holm p = 0.097; vs SCP with the same
   groups 0 %, p = 0.93; guard vs SCP 22 %, p = 0.10). "269 measured drive records" is restated as 269 public records,
   each replayed 40 times with simulated faults, the record being the unit of inference.
3. A table defines all method labels; "SCP, DEN-CP groups" is displayed as "Group-SCP" (internal names unchanged).

## Amendment 17 — draft v7/v8: review items 13-14 and a post-hoc guarded-CQR control (2026-12-08T12:45:14+05:30); EXPLORATORY, no confirmatory result changes
1. Table III gains the mean width and mean interval score under the 2x offset (evaluation/stress_table.py, from
   results/stress_all.csv). Fig. 1(b) is redrawn with DEN-CP v2 and DEN-CP-G in the LOPO fold a123|A123-007|lopo=FUDS
   (record A123-008|25|FUDS, fourth anchor run) instead of v1; the caption gives each bound's coverage on that run.
2. Post-hoc control requested by an external review: guarded CQR (CQR-G = union of the CQR and global-SCP intervals),
   Group-CQR (CQR conformalized per DEN-CP v2 group, same fallback) and Group-CQR-G, run on all eight groups under the
   stress protocol (nominal / drift / 2x) by evaluation/r5_cqr_controls.py -> results/r5_cqr_<group>.csv,
   results/r5_cqr_seg_<group>.csv, results/r5_cqr_all.csv. It was defined and run after every confirmatory test and is
   reported as exploratory. Harness check: all 96 overlapping rows (SCP, Group-SCP, v2, guard x 8 groups x 3 scenarios)
   reproduce results/stress_all.csv exactly, and the CQR row reproduces Table II (Stanford 68.7 / 39.8 / 9.7 / 37.1).
3. Result, reported whatever its direction: CQR-G valid on 6/8 groups (CQR 1, DEN-CP-G 7; misses HG2 worst 78 % and
   Stanford), per-segment interval score 18 % lower than DEN-CP-G (195 segments, sign-flip p < 1e-4, lower on 83 %),
   16 % lower than Group-SCP (Holm p = 0.006). Under 2x offset: valid 5 vs 6, worst-group floor 58 vs 72 %.
   Group-CQR adds nothing over CQR. CQR size: 2 x 300 boosted trees, 36,600 nodes (fitted on a123, pa, inr folds).
4. Text cut for space (values unchanged, still in Tables II/IV): v2 vs SCP/Mondrian/Group-SCP on INR/30T sentence,
   v1 vs Mondrian sentence, the A123 width remark, the v1 ablation sentence, the x86 timing sentence.
   evaluation/check_v4_numbers.py now checks the moved values in the table rows and every new number.

## Amendment 18 — draft v9: wording and scope corrections from an external review (2026-12-08T21:16:38+05:30); no analysis change
1. "Pre-registered" replaced by "locked analysis plan" throughout the paper, including the title ("A Locked-Plan
   Cross-Cell Study"): the rounds-1-3 plans were not deposited with a registry (README, Amendment 15).
2. Cost wording: CQR-G's cost is stated as memory (2 x 300 trees, 36,600 stored nodes; about 7,000 comparisons per
   sample at mean depth 11.3-11.9, measured on the a123, pa and inr folds), not as 36,600 node evaluations, which was
   wrong. DEN-CP-G's figure is 428 bytes / 72 instructions compiled; its cycle count stays a static estimate.
3. Scope: the cut-off violation range (8-55 %) is stated as A123-only, with DEN-CP v1 worse than SCP there; "derive
   rules" -> "give recommendations"; "we trace its failure to" A003 -> "coincides with" (no counterfactual run);
   Fig. 1(b) captioned as an illustrative, selected run; Proposition 1 relabelled Remark 1 (heuristic envelope); a
   segment defined once as one test record (cell, temperature, profile).
4. Abstract cut to 248 words; Kalman coverage stated as 2.9-80.5 % with one decimal everywhere.

## Amendment 19 — draft v10: two post-hoc robustness checks (2026-12-09T11:22:53+05:30); EXPLORATORY, no confirmatory result changes
1. Nominal level: evaluation/r5_alpha_sensitivity.py reruns SCP, Group-SCP, DEN-CP v2, DEN-CP-G and the EKF band at
   alpha = 0.05 and 0.20 on the eight groups (same folds), with the validity bar shifted with the level (coverage >=
   100(1-alpha) - 2, worst subgroup >= 100(1-alpha) - 10). DEN-CP-G was valid on 7 of 8 groups at both levels (as at
   0.10); no other method on more than 5; the EKF on none. Outputs results/r5_alpha_<group>.csv.
2. Clustering: evaluation/r5_cluster_boot.py resamples datasets and then segments for the pooled v2-vs-SCP gain of
   Table IV (15.4 %): 95 % interval -40.7 to 27.2 % (segment-only bootstrap 3.6 to 24.1 %). Stated in the limitations.
Both were added after every confirmatory test and are labelled post hoc in the paper.

## Amendment 20 — draft v11: references and wording (2026-12-09T11:47:20+05:30); no analysis change
1. Reference added: Soon and Soon, J. Power Sources 666 (2026) 239123, conformalized quantile regression for SOC.
   The introduction's claim that SOC intervals had not met conformal prediction is narrowed accordingly: what has not,
   to our knowledge, been done is a cross-cell, cross-chemistry, cross-temperature test. Pre-2015 references were kept
   where they are the original source of a method used (EKF for BMS, conformal prediction, Mondrian validity, interval
   score, permutation p-values, Holm) or describe a dataset used (CALCE A123).
2. Wording: rhetorical questions and compressed phrases rewritten as plain statements; one sentence on the Stanford EKF
   moved into the Stanford clause; Fig. 4 width 0.80 -> 0.74 column. No number changed; check_v4_numbers.py ALL OK.

## Amendment 21 — draft v12: changes from a second external review (2026-12-10T12:11:20+05:30); EXPLORATORY additions, no confirmatory change
1. Post hoc: the envelope used directly as a deterministic bound (s_hat +- z, no calibration; evaluation/r5_envbound.py
   -> results/r5_envbound.csv) covered 7.0-89.5 % and met the validity bar on no group. Added as a Table I row and one
   sentence, citing interval estimation for Li-ion ECMs (Locatelli et al., IFAC ADCHEM 2021).
2. Post hoc: validity counts under a stricter worst-group bar (>= 85 %): DEN-CP-G 5, CQR-G 4, DEN-CP v2 3, Group-SCP 2,
   every other method 0 (from results/r5_cqr_all.csv and results/paper_table_all.csv).
3. Wording: the guard's marginal coverage is stated to hold by construction (worst-group and stress results are the
   informative tests); Remark 1 has no proof environment; method count 13 (Table I); below-bar cells underlined instead
   of italic in Tables II and IV; self-attested timing stated in the abstract; three sentences shortened; Fig. 1 width
   0.72 column. check_v4_numbers.py: ALL OK.

## Amendment 22 (2026-12-13, post hoc, after all confirmatory tests; reviewer-requested)
- Fair-Kalman control: evaluation/r5_fair_kalman.py scores SCP-sqrtP (split conformal on |e|/sqrt(P)) on all eight
  groups with the Table II folds; its EKF and SCP rows reproduce Table II exactly. SCP-sqrtP valid on 1/8 (30T);
  interval score above SCP on the other seven. Per group EKF SOC RMSE 3.3-11.4 % (Stanford 25.2 %), mean SOC NEES
  36-8 500. Output: results/r5_fairk_all.csv, results/r5_fairk_<g>.csv, results/r5_fairk_seg_<g>.csv. Exploratory.
- UM capacity: the dataset's own 0.5/1/1.5C capacity sheets run 1C at 2.49-2.50 A and log 2.49-2.50 Ah; the
  "1100 mAh" folder label is inconsistent with the data, not a unit error in our loader.
- Text: new title, abstract led by the benchmark findings, Zhang et al. (Processes 14(21):3557, 2026) cited,
  "no study has tested" claim removed, Sec. V(i) narrowed to RMSE-tuned filters, envelope not recommended for
  efficiency, width-in-context sentence, segment counts defined (147 / 195), Stanford raw p (0.33), 2x guard-vs-SCP
  stated with Table III numbers, CQR-G 85-bar count shows 84.9 on CALCE A123. No confirmatory result changed.

## Amendment 23 (2026-12-13, presentation only; no number changed)
- Table II: shorter group headers and fixed inter-group gaps so Wid./W.S. cannot be read against the next group.
- Table I: guards written as interval unions (v2 U SCP, CQR U SCP), matching the code.
- Table IV: pooled rows marked when the baseline fails the bar on every pooled cell; segment-mean note restored.
- Remark 1 states that the clamp in c_k is inactive under its assumption 0 <= KH <= 1.
- Footprint: 428 bytes is on top of the shared EKF; the guard adds one float and one comparison.
- Reproducibility: EKF tuning grid (R s.d. 20-320 mV, SOC process variance 1e-9..1e-7) and CQR hyperparameters
  (2x300 trees, 31 leaves, lr 0.05; conformal step on half the calibration runs) stated.
- Fixed a stray "\n" token at the end of the abstract introduced in the v13 edit.

## Amendment 24 (2026-12-15): Round 6 plan frozen
- evaluation/ANALYSIS_PLAN.round6.md (NEES-tuned EKF, UKF-RMSE, UKF-NEES, cross-fitted CQR on the eight groups)
  frozen with SHA-256 hashes in evaluation/ANALYSIS_PLAN.round6.sha256 before any Round 6 variant was run.
- Executed before freezing: reproduction gate (original EKF regenerated through the Round 6 code: max |d s_hat| =
  max |d P| = 0 on all eight groups, run ids identical); tuning-path check (the batched grid tuning with the RMSE criterion
  reproduces the archived (r, q_soc) on all 30 tuning units of the eight groups); UKF unit test (equals EKF to 2e-15 for linear OCV).

## Amendment 25 (2026-12-16): Round 6 results (registered as OSF uq4pt before any variant was run)
- Hashes of all 13 frozen files verified before the runs. Run order: EKF-NEES, UKF-RMSE, UKF-NEES on all eight
  groups (2026-12-15), cross-fitted CQR (a123 on 2026-12-15; the other seven groups were interrupted by a session
  pause and re-run unchanged on 2026-12-16 with one thread per process; outputs are deterministic).
- K1: covariance bound valid on INR only for EKF-NEES (97.3 / 94) and UKF-NEES (94.5 / 80); UKF-RMSE valid on none
  (4.1-82.1 %). EKF-NEES elsewhere 26.6-83.0 %, SOC RMSE 6.2-32.0 % (original 3.3-25.2 %). q_soc reached the top
  of the registered grid (1e-4) in 22/30 EKF-NEES and 14/30 UKF-NEES tuning units; reported in the paper.
- K2: SCP-sqrtP on EKF-NEES and on UKF-NEES valid on two groups each (descriptive, not in the paper).
- C1: CQR-CF valid on 1 group, CQR-CF-G on 6 (as CQR / CQR-G). CQR, CQR-G and DEN-CP-G recomputed by r6_eval.py
  reproduce round-5 values exactly.
- C2: r6_eval.py `tests` reports mean per-segment relative gains (results/r6_tests.json). The paper's existing
  statistic is the difference of segment means over the baseline mean (stats.compare, used for every percentage
  in the paper); for comparability the paper uses it (results/r6_tests_paperdef.json). Sign-flip p-values are on
  the same per-segment differences in both. CQR-CF vs CQR 1.4 % (p = 0.21); CQR-CF-G vs CQR-G -0.2 % (p = 0.62);
  CQR-CF-G vs DEN-CP-G 18 % (p < 0.001); CQR-G vs DEN-CP-G reproduces 18 %.
- Wording rules applied (Sec. 6 of the plan): "RMSE-tuned" kept in (i), consistency-tuned EKF and UKF reported as
  valid on one of eight groups (INR); CQR-CF-G not sharper than CQR-G, so CQR-G stays the guarded-CQR comparison.
- Presentation: shared author/affiliation block; AI disclosure names sections and figure code.

## Amendment 26 (2026-12-16): Round 7 plan frozen
- evaluation/ANALYSIS_PLAN.round7.md (memory-budgeted guarded CQR at 0.5/2/8/32 KB; width-matched SCP) frozen with
  SHA-256 hashes in evaluation/ANALYSIS_PLAN.round7.sha256 before any Round 7 result was computed.

## Amendment 27 (2026-12-16): Round 7 results (registered as OSF fyrmc before any result was computed)
- Hashes of the 8 frozen files verified before the run. All budget models within budget (480 / 1936 / 8096 /
  32 752 bytes on every fold).
- Q1: CQR-G-b vs DEN-CP-G pooled interval score (stats.compare, Holm over 4): 0.5 KB 13.7 %, 2 KB 15.6 %, 8 KB
  18.2 %, 32 KB 18.7 % lower, all Holm p < 0.001. Valid groups: CQR-G-0.5KB 6, 2KB 7, 8KB 6, 32KB 6 (DEN-CP-G 7);
  unguarded CQR-b 3 / 2 / 1 / 1. S = {0.5, 2, 8 KB}, smallest 0.5 KB: wording rule "S non-empty" applied; the
  Discussion now recommends guarded CQR from 0.5 KB and DEN-CP-G only where that does not fit.
- Q2: SCP-W valid on 3 groups against 7 (mean test width 26.1 vs 28.9 % SOC; matching was on calibration widths);
  DEN-CP-G 21.2 % lower interval score (p < 0.001): wording rule "not width alone" applied.
- Related update: the narrowest-valid-width sentence now covers all reported methods (5.3-30.2 % on six groups);
  on Stanford the only valid bound is the round-6 descriptive SCP-sqrtP on UKF-NEES (84 % SOC wide).
- Space: Table III/IV fonts and Table IV caption tightened; two limitation items already stated elsewhere removed.

## Amendment 28 (2026-12-16, written BEFORE the step below was run): Round 8 development step
- Idea: use the drift envelope z as an extra input of the memory-budgeted guarded CQR (features of CQR plus z;
  methods.cqr_z existed since round 1 but was never evaluated in any reported analysis).
- Development data: the eight groups (already analysed), Round 7 folds, budgets 0.5 and 2 KB, same fixed
  configurations as Round 7. Exploratory, for design only.
- Kill rule fixed now: continue to a registered confirmatory test only if, at 2 KB, CQR-z-G has a pooled
  interval score at least 5 % lower than CQR-G-2KB (stats.compare rel >= 0.05) AND is valid on >= 7 groups.
  Otherwise stop; the result is reported as an exploratory negative and the paper is not changed.
- Confirmatory data if continued: CALB L148N58A (93 records, Round 5 runs), on which no CQR-type method has been run.
- Amendment 28 result (exploratory, 2026-12-16): at 2 KB, CQR-z-G vs CQR-G-2KB rel = 1.2 % (p = 0.14, lower on 45 %
  of 195 segments), valid on 6 groups (CQR-G-2KB 7). At 0.5 KB rel = -0.1 % (p = 0.93). Kill rule NOT met: stopped,
  no confirmatory test, paper unchanged. Files: evaluation/r8_dev.py, results/r8dev_*.csv.

## Amendment 29 (2026-12-17): Round 9 plan frozen
- evaluation/ANALYSIS_PLAN.round9.md (Part A: memory-budgeted guarded CQR under the Table III faults on the eight
  groups; Part B: the same bounds on CALB, not used before for any CQR-type method) frozen with SHA-256 hashes in
  evaluation/ANALYSIS_PLAN.round9.sha256 before any Round 9 result was computed.

## Amendment 30 (2026-12-22, unregistered, post hoc; before submission)

Two checks were added to the paper (Section IV-E), both run after all confirmatory tests and labelled unregistered there.
Code: src/new_baselines.py, evaluation/p2_v2.py. Eight groups, 195 segments, nominal; numbers guarded by check_v4_numbers.py.
(a) Equal-width control: DEN-CP v2 half-widths scaled by one constant per fold so that their mean equals DEN-CP-G's mean
test half-width. 8.0 % lower interval score than DEN-CP-G (sign-flip p = 0.003), valid on 6 groups against 7. This
qualifies the round-7 width-matched SCP result. (b) Online baselines updated once per finished drive (ACI, aggregated ACI,
PI control): valid on 4, 5 and 5 groups; 12.6, 12.1 and 14.3 % lower interval score than DEN-CP-G (p < 0.01).
p-values are not adjusted for the several comparisons that were run. Four sentences were cut to stay at six pages and the
bibliography was put in citation order. An earlier faulty version of these baselines was never used in this paper.
