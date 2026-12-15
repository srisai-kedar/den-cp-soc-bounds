# Analysis plan, Round 6: consistency-tuned and unscented Kalman baselines, cross-fitted CQR

Status: written and frozen BEFORE any Round 6 variant was run. Only two things were executed before
freezing: (1) the reproduction gate below (the original, already-reported EKF), and (2) a unit test showing the
UKF equals the EKF to machine precision when OCV(s) is linear. No variant filter, no NEES tuning and no
cross-fitted CQR has been run on any record.

Context: all eight groups of the ISIE paper have been analysed before (Tables II-IV), so this round is a
**pre-specified evaluation of additional baselines on previously analysed data**, not a test on untouched data.
Registration fixes the definitions, grids, criteria, endpoints and the wording the paper will use for each outcome,
so that the result cannot be shaped after it is seen. It answers two reviewer objections: (a) the Kalman
covariance baseline was tuned for RMSE, not for consistency, and no UKF was tested; (b) CQR's conformal step used
only half of the calibration runs.

## 1. Data, runs and protocol (unchanged)
- Groups: a123, um, hg2, a26, st, pa, inr, s30 (Table II). Records, models, sensor corruption, seeds, start modes,
  scoring grid (every 10th sample) and the nominal leave-one-profile-out folds (calibration: other profiles,
  even run_idx; test: held-out profile, odd run_idx) are exactly those of the archived runs.
- Validity bar (unchanged): marginal coverage >= 88.0 (rounded to 0.1) and worst-group coverage >= 80
  (`stress_eval.summarize`). Interval (Winkler) score as in the paper, alpha = 0.1.

## 2. Reproduction gate (must pass before anything else is reported)
`experiments/r6_kalman_variants.py ekf_orig <g>` regenerates every original run through the Round 6 code path.
For every group the regenerated s_hat and P must equal the archived runs exactly (max abs difference 0). If any
group fails, Round 6 stops and the failure is reported.

## 3. Kalman variants (experiments/r6_kalman_variants.py, src/ukf.py)
Same ECM, models, corruption, seeds, initialisation (P0) and SOC clipping as the original EKF.
- **EKF-NEES**: EKF whose (r, q_soc) is chosen on the original tuning records (characterisation record per
  temperature; for CALCE A123, the model cell's own drive records at 0/25/50 C), with the original tuning seeds
  and 4 runs per record, by minimising |ln(mean NEES)|, NEES = e^2/P over the scored points of those runs
  (tie-break: lower SOC RMSE). Extended grid, fixed now: measurement-noise s.d. r^0.5 in {10, 20, 40, 80, 160,
  320} mV; q_soc in {1e-9, 1e-8, 1e-7, 1e-6, 1e-5, 1e-4}.
- **UKF-RMSE**: scaled unscented transform (alpha = 1, beta = 2, kappa = 0) for the nonlinear measurement
  y = OCV(s) + R0 i + v1 + v2 (the state transition is linear, so prediction is the exact KF prediction). Tuned
  exactly like the original EKF: original grid (r^0.5 in {20, 40, 80, 160, 320} mV, q_soc in {1e-9, 1e-8, 3e-8,
  1e-7}), minimum SOC RMSE on the tuning records.
- **UKF-NEES**: UKF with the EKF-NEES criterion and extended grid.
Tuning implementation: for each tuning record, the corrupted runs are generated exactly as in the original tuning (same seed, 4 anchor runs and one wake run per start fraction) and every grid point is filtered on them in one batch (columns independent). Before freezing, this path with the original EKF and RMSE criterion reproduced the archived (r, q_soc) for all 30 tuning units of the eight groups.
Evaluated per group (Table II folds): covariance bound s_hat +/- 1.645 sqrt(P); SCP-sqrtP (split conformal on
|e|/sqrt(P)); SOC RMSE and mean NEES on the test points.

## 4. Cross-fitted CQR (evaluation/r6_eval.py, part C)
- **CQR-CF**: two quantile-GBM pairs with the paper's hyperparameters (2 x 300 trees, 31 leaves, learning rate
  0.05, seed 0), one trained on calibration runs with run_idx % 4 == 0 and one on run_idx % 4 == 2. Each model
  computes CQR conformity scores on the other half; the scores of both halves are pooled (so every calibration
  run contributes a score), q is their finite-sample (1 - alpha) quantile, and the test interval uses the mean of
  the two models' predicted quantiles +/- q. (Cross-conformal: coverage is guaranteed only approximately.)
- **CQR-CF-G**: union of CQR-CF with the global SCP interval (as CQR-G).
- Reported with CQR, CQR-G and DEN-CP-G recomputed on the same folds (CQR and CQR-G must reproduce Table II).

## 5. Endpoints and tests (all exploratory, descriptive; no confirmatory claim of superiority)
- K1: number of groups on which each Kalman variant's covariance bound meets the validity bar; coverage range;
  worst-group range; SOC RMSE; mean NEES.
- K2: same for SCP-sqrtP on each variant.
- C1: validity count and mean interval score of CQR-CF and CQR-CF-G per group.
- C2: per-segment interval score, two-sided sign-flip test (1e5 draws, seed 2027) over all 195 test segments:
  CQR-CF-G vs DEN-CP-G, CQR-CF vs CQR, CQR-CF-G vs CQR-G. Reported unadjusted, labelled exploratory.

## 6. Wording rules fixed in advance
- If no Kalman variant's covariance bound meets the bar on any group: recommendation (i) becomes "Do not size
  SOC reserves from a Kalman covariance: RMSE- and consistency-tuned EKFs and a UKF all failed the bar on every
  group". The "RMSE-tuned" qualifier and "we did not test consistency-tuned filters" are removed.
- If a variant meets the bar on k >= 1 groups: report k and the groups, keep "RMSE-tuned" in (i), and add "a
  consistency-tuned <filter> met the bar on k of eight groups (<groups>)".
- Whatever C1/C2 show is reported in Section IV-E and Table II/III as measured. If CQR-CF-G is sharper than
  CQR-G, the paper uses CQR-CF-G as the guarded-CQR comparison and says so; DEN-CP-G conclusions are restated
  against it without softening.
- Nothing in Rounds 1-5 is re-analysed or re-worded beyond what these rules require.

## 7. Files frozen with this plan (SHA-256 in ANALYSIS_PLAN.round6.sha256)
src/ukf.py, experiments/r6_kalman_variants.py, evaluation/r6_eval.py, and this plan, plus the unchanged files
they import (src/sim.py, src/ecm.py, evaluation/methods.py, evaluation/evaluate.py, evaluation/evaluate_sa.py,
evaluation/stress_eval.py, evaluation/exploratory_guard.py, evaluation/stats.py, experiments/confirm2_runs.py).
