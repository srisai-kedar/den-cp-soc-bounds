# Analysis plan, Round 7: guarded CQR under an MCU memory budget, and a width-matched split-conformal control

Status: written and frozen BEFORE any Round 7 result was computed. Executed before freezing: (1) a check that the
original CQR builds all 2 x 300 trees (early stopping, on by default, never triggered on 11 INR/Stanford folds;
18 300 nodes per model, so the paper's 36 600 nodes is correct); (2) a structural check on one UM fold that each
budget model fits its byte budget (480 / 1936 / 8096 / 32 752 bytes) and that the width-matched control computes.
Neither printed coverage, width on test data or interval scores.

Context: previously analysed data (the eight groups of Tables II-IV), so this is a pre-specified evaluation, not a
test on untouched data. Registration fixes configurations, endpoints and the paper's wording for every outcome.
It addresses the two remaining reviewer objections: (a) guarded CQR is 18 % sharper than DEN-CP-G but needs a
600-tree ensemble that a BMS microcontroller may not hold; (b) the guard's reliability may come only from width.

## 1. Data, folds, bar (unchanged)
Eight groups, archived runs, nominal leave-one-profile-out folds, test = held-out profile odd runs; validity bar:
coverage >= 88.0 and worst group >= 80 (stress_eval.summarize); interval score with alpha = 0.1.

## 2. Q1: memory-budgeted guarded CQR (evaluation/r7_eval.py)
- Storage model (fixed): 8 bytes per split node (feature u8, pad u8, right-child u16, float32 threshold), 4 bytes
  per leaf (float32). Only tree parameters are counted (no traversal code), which favours CQR. By this model the
  full CQR (2 x 300 trees, 31 leaves) needs about 218 KB; DEN-CP-G's routine is 428 bytes including code.
- Budget configurations (fixed, no tuning): 0.5 KB: 4 leaves, 6 trees per quantile, lr 0.5; 2 KB: 8 leaves, 11
  trees, lr 0.5; 8 KB: 8 leaves, 46 trees, lr 15/46; 32 KB: 16 leaves, 89 trees, lr 15/89. lr = min(0.5, 15 /
  trees), keeping the full model's total shrinkage (300 x 0.05). Early stopping off; seed 0; same features,
  train/conformal split (run_idx % 4 == 0 / == 2) and conformal step as CQR. The actual bytes of every fitted
  model are recorded (results/r7_bytes_<g>.csv) and must not exceed the budget.
- CQR-G-b: union with the global SCP interval, as CQR-G.
- Endpoints: validity count of CQR-b and CQR-G-b per budget; pooled per-segment interval score of CQR-G-b vs
  DEN-CP-G (stats.compare: difference of segment means over the baseline mean; two-sided sign-flip, 1e5 draws,
  seed 0, the paper's test), Holm-adjusted over the four budgets; 195 segments.

## 3. Q2: width-matched split conformal (SCP-W)
Per fold, w = mean width of DEN-CP-G's intervals on the calibration points; SCP-W = s_hat +/- w/2, clipped to
[0, 1]. Endpoints: validity count and per-group worst-group coverage of SCP-W vs DEN-CP-G; mean test widths of
both; pooled interval score DEN-CP-G vs SCP-W (stats.compare, sign-flip, unadjusted).

## 4. Wording rules fixed in advance
Q1. Let S = budgets of at most 8 KB at which CQR-G-b has a lower pooled interval score than DEN-CP-G with Holm
p < 0.05.
- S empty: Sec. IV-E adds "Within an 8 KB tree budget, guarded CQR was not significantly sharper than DEN-CP-G
  (428 bytes)", with the per-budget numbers; Discussion recommends DEN-CP-G for microcontroller BMSs and CQR-G
  where flash allows its full ensemble (about 220 KB).
- S non-empty: Sec. IV-E adds "Guarded CQR was already sharper than DEN-CP-G with <smallest budget in S> of tree
  parameters", and the Discussion recommends CQR-G at that size, DEN-CP-G only where it does not fit.
- In both cases, per-budget validity counts are reported; if CQR-G-b is valid on fewer groups than DEN-CP-G, the
  paper says so.
Q2.
- SCP-W valid on fewer groups than DEN-CP-G: "Widened to the guard's mean width, split conformal was valid on <k>
  groups against seven: the guard's reliability is not width alone."
- Otherwise: "Widened to the guard's mean width, split conformal was valid on <k> groups: the guard's reliability
  comes from its width." The "partly by construction" wording in Sec. V(iii) is then strengthened accordingly.
Nothing in Rounds 1-6 is re-analysed or re-worded beyond what these rules require.

## 5. Files frozen with this plan (SHA-256 in ANALYSIS_PLAN.round7.sha256)
evaluation/r7_eval.py and this plan, plus the unchanged files they import (evaluation/methods.py, evaluate.py,
evaluate_sa.py, stress_eval.py, exploratory_guard.py, stats.py).
