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

Validity counts (nominal / drift / off2x): SCP 2/2/1, Group-SCP 4/4/1, v2 5/5/2, guard 7/7/6, AdaZ 4/4/1,
ACI-run(Group-SCP) 5/5/4, ACI-run(AdaZ) 5/5/2.

Mean Winkler gain over groups vs Group-SCP, nominal (groups worse by more than 5%): v2 +6.3% (1), guard -5.4% (4),
AdaZ +5.7% (1), ACI-run(Group-SCP) +11.8% (0), ACI-run(AdaZ) +17.6% (1). At 2x offset: +6.1, +3.5, +3.8, +13.1, +17.0.

- E1 AdaZ fixes A123 26650 (picks z_open; -21.7% -> +10.3%) but fails on Stanford (inner selection picks
  z_open^0.25; -33.4%, coverage 80.1%). Validity does not improve.
- E3 per-drive ACI on Group-SCP is the only variant better than Group-SCP on every group, and raises validity
  at 2x offset from 1 to 4 groups. It uses one extra piece of information the other methods do not: the miss
  rate of each finished drive (true SOC known afterwards). A comparison must state this.
- Stanford fails the worst-group bar for every method except the guard (62% worst group); Group-SCP's worst
  group there is 9%. The Stanford problem is model mismatch (A5), not interval construction.
