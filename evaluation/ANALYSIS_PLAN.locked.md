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
