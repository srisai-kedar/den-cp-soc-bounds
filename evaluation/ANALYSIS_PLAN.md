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
