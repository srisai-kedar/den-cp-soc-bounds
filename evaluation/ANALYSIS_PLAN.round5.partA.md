# Round 5 confirmatory analysis plan, Part A: method, hypotheses and tests
# (committed before any round-5 dataset is downloaded; Part B adds the data pipeline after a structure-only check)

Project: DEN-CP, uncertainty bounds for battery state-of-charge (SOC) estimation. Repository srisai-kedar/den-cp-soc-bounds,
branch `round4`. Development history: `evaluation/ROUND4_LOG.md`, `evaluation/ROUND5_LOG.md` (entries 1-2).

## 1. What is being confirmed and why
Rounds 1-3 found that DEN-CP's physics envelope added no efficiency over split conformal with the same groups
(Group-SCP; pooled 0 %, p = 0.93). Development work on twelve groups that have all been seen before (ROUND5_LOG entries
1-2) found one design in which the envelope helped on 11 of 12: per operating group, use the envelope-normalized score
only where a held-out half of the calibration data shows it gives a narrower interval, otherwise the plain absolute
error (method `Sel`). Pooled per-record gain over Group-SCP: 5.6 % on the eight earlier groups, 6.6 % on the four
round-4 groups (both p < 1e-4). Five designs were tried on the same data, so the gain may shrink on new data. Round 5
tests it once on cells never used in the project.

## 2. Methods (frozen code: `evaluation/r5_redesign_dev.py`, function `candidates`, unchanged)
- P = `Sel`. Groups as DEN-CP v2: temperature band (<= 0, 1-39, >= 40 degC) x start type (anchor, wake) x estimated-SOC
  region (< 30, 30-90, > 90 %). Calibration runs with run_idx % 4 == 0 select, per group, between the score |e| and
  |e| / (0.005 + z) the one with the smaller mean half-width; runs with run_idx % 4 == 2 calibrate the chosen score
  (split-conformal quantile, alpha = 0.1). Groups with fewer than 50 selection or calibration points use |e| on the
  coarser key (temperature band x start type), as in v2.
- PG = `Sel-G`: union of the P interval and the global split-conformal interval (all calibration runs).
- Comparators: Group-SCP (`SCP, DEN-CP groups`), SCP, DEN-CP v2, DEN-CP-G, EKF +-1.645 sqrt(P).
- Estimator, envelope, drive-data ECM identification, EKF tuning, sensor-fault injection (offset U(+-B),
  B = 0.025 A x Q_nom / 1.1 Ah; gain U(+-1 %); noise 5 mA / 2 mV), 20 replays per record, calibration on even and test
  on odd run indices: as in the round-4 locked plan, sections 3 (`ANALYSIS_PLAN.round4.md`).

## 3. Data (to be downloaded only after this file is committed)
- Turku randomized-cycle dataset (Heydarzadeh et al., Data in Brief 2025, doi 10.1016/j.dib.2025.111531; FairData
  10.23729/b07462e8-9e31-428c-bdd5-deb1890c608b): LFP JGPFR26650 (2 cells), NMC INR21700-40T (2), NCA ICR18650-26J (4).
- CALB L148N58A prismatic 58 Ah (Fasolato et al., Data in Brief 2025; Mendeley 10.17632/ycx459r5c3.2): 11 cells,
  WLTP / UDDS / US06 at 10, 25, 40 degC.
- Aged A123 18650 LFP 1.1 Ah (Wheeler et al., Sci. Data 2025; Recherche Data Gouv 10.57745/OLBXKT): test case 7
  (WLTP to 2.5 V, full depth); other cases only if they contain full-depth drive discharges.
Unit of inference: one drive record (one discharge of one cell under one profile at one temperature). A dataset enters
the confirmatory family only with >= 15 test records; smaller ones are reported descriptively. Target: >= 100 confirmatory
test records in total (power 0.89 at half the development effect, ROUND5_LOG entry 1 method).
Which discharges count as records (e.g. which randomized cycles of the Turku cells), the folds (leave-one-profile-out
where profiles exist, otherwise leave-one-cell-out) and the characterisation used per cell are fixed in Part B from a
structure-only check (durations, capacities, file layout); no estimator or interval is run before Part B is committed.

## 4. Hypotheses (fixed sequence, one-sided, alpha = 0.05; each tested only if the previous passed)
Pooled over the confirmatory datasets; d_r = (W_B - W_X) / W_B per test record, W = mean Winkler score (alpha = 0.1)
over the record's test points; sign-flip test of mean(d_r) > 0, 100 000 draws, seed 2027.
- H1 (validity): PG meets the validity bar (coverage >= 88.0 % after rounding to 0.1, worst subgroup >= 80 % over
  temperature band, SOC band, start type; `stress_eval.summarize`) pooled AND on at least two thirds of the confirmatory
  datasets (rounded down). Pass/fail.
- H2 (the envelope adds over grouping): X = P, B = Group-SCP.
- H3 (the guarded method improves on DEN-CP-G): X = PG, B = DEN-CP-G.
Interpretation fixed in advance: H1 fails -> not confirmed. H1 passes, H2 fails -> valid, but the envelope's
contribution is not confirmed. H1-H2 pass -> the physics envelope, used selectively, adds efficiency over grouping.
H1-H3 pass -> additionally the guarded method is sharper than DEN-CP-G. Every outcome is reported.

## 5. Secondary (reported, no confirmatory claim)
Per-dataset validity and gains for all methods; P and PG vs SCP and DEN-CP v2; drift and 2x-offset stress scenarios
(round-4 definitions); a capacity-mismatch scenario on the aged A123 cells (ECM and Q from the cell's first
characterisation instead of the latest one); the selection choices per group; EKF RMSE; hierarchical bootstrap
(dataset -> record) 95 % intervals for the H2 and H3 gains.

## 6. Deviations
As in round 4: any deviation is logged as a dated entry in `evaluation/ROUND5_LOG.md` before affected numbers are
looked at; this file is not edited after commit. Part B is a separate file and is hashed with the code before the run.
