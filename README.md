# DEN-CP: Can BMS state-of-charge uncertainty bounds be trusted?

Code, analysis plans and results for the IEEE ISIE 2027 (Paris) submission
*"Can BMS State-of-Charge Uncertainty Bounds Be Trusted? A Pre-Registered Cross-Cell Study."*

DEN-CP (drift-envelope-normalized conformal prediction) builds 90 % SOC intervals around an EKF estimate. It divides
the conformal score by a closed-loop drift envelope propagated through the filter's own gain. The study compares it
with Kalman covariance bounds (plain, adaptive and bias-augmented EKF), split conformal prediction (SCP), Mondrian
variants, conformalized quantile regression (CQR) and a deep ensemble, on 269 public drive records from 10 cells, each replayed
40 times with simulated datasheet-level current-sensor faults (the record is the unit of inference).

## Main findings (paper, Tables I-IV)
The paper is a benchmark: DEN-CP's and the guarded variant's pre-registered efficiency claims were not confirmed
(pooled gain over SCP 15 %, p = 0.097; over Group-SCP 0 %, p = 0.93; guard over SCP 22 %, p = 0.10).
- Kalman covariance bounds under-cover on every group (3-80 % coverage against a nominal 90 %).
- No method met the validity bar (coverage >= 88 % and worst-group coverage >= 80 %) on all eight cell groups.
  Groups passing it: guarded DEN-CP-G 7, DEN-CP v2 5, Group-SCP (SCP with DEN-CP's groups) 4, SCP 2, Mondrian-SOC 2, CQR 1, Kalman 0.
- Against Group-SCP, the envelope lowered the interval score on 6 groups (significant on 2), raised it
  on 2 (neither significant), and its pooled gain in the pre-registered v2 round was 0 % (p = 0.93).
- With the current offset at twice the datasheet bound, v2 lost up to 20.1 coverage points (SCP 9.5); the guard stayed
  valid on 6 groups.
- The guarded variant was valid on both of its confirmatory cells but not significantly sharper than SCP (not confirmed).

## The three confirmatory rounds
Every round followed the same rule: method code frozen and hashed, plan written, then the new data loaded and scored once.
Outcomes are recorded as observed, including failures.

| Round | Method under test | Plan (locked copy, SHA-256) | Unseen data | Pre-registered outcome |
|---|---|---|---|---|
| 1 | DEN-CP v1 | `evaluation/ANALYSIS_PLAN.locked.md`, `e4398048...99e9`; frozen at Amendment 4 | UM LFP 18650, LG HG2 NMC | Interval score 19 % and 18 % lower than SCP (Holm p < 0.001, 0.020); worst-group coverage 76 % and 70 %, so an efficiency result without validity |
| 2 | DEN-CP v2 (+ SOC-region groups) | `evaluation/ANALYSIS_PLAN.v2.locked.md`, `327fc2e0...c152`; Amendments 5-7 | A123 26650 LFP, Stanford 49 Ah LFP, Panasonic 18650PF NCA | Valid only on Panasonic; invalid on A123 26650 (cell A003 24 % below the capacity table) and Stanford (7 segments, all methods invalid) |
| 3 | DEN-CP-G (guard) | `evaluation/ANALYSIS_PLAN.guard.locked.md`, `3457fc36...c9d5b`; Amendments 8b-9 | Samsung INR18650-20R, Samsung INR21700 30T | Valid on both (95.3 %, 97.6 %); gain over SCP 21.8 %, Holm p = 0.10: not confirmed |

Development data: CALCE A123 APR18650 LFP (cells A1-007 / A1-008).

### Status of the pre-registration (read this)
The plans were **not** deposited with an external registry before the analyses. Their timing rests on the timestamps
written into `evaluation/ANALYSIS_PLAN.md`. The git history does not independently prove it: each locked plan was
first committed together with its round's outcome (round 1: `5df2a8a`, round 2: `e0cd4a4`, round 3: `6e90e06`),
because the repository was created after round 1. The paper therefore calls the pre-registration self-attested.
The archived release (DOI below) fixes the plans, code and results as submitted. It does not prove when the plans were written.

Archive: [10.5281/zenodo.24889564](https://doi.org/10.5281/zenodo.24889564) (release `v1.0.1-isie2027`, commit `be755dc`, 2026-12-06).

v1.0.4-isie2027 is the submitted version; v1.0.2/v1.0.3 are superseded.

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24889564.svg)](https://doi.org/10.5281/zenodo.24889564)

### Amendment log (`evaluation/ANALYSIS_PLAN.md`, append-only)
| No. | Content |
|---|---|
| 1-3 | Development-stage choices, each dated relative to scoring |
| 4 | v1 frozen before any confirmatory scoring |
| 5-7 | v2 pre-registration and declared data choices for round 2 |
| 8a | Sage-Husa AEKF added after all confirmatory scoring (late baseline) |
| 8b-9 | Guarded-variant pre-registration and data choices for round 3 |
| 10 | Spec-adaptive envelope: development only, failed, not taken further |
| 11 | Reporting fixes after the first external review (bias-augmented EKF baseline, spec sensitivity, uniform validity bar) |
| 12 | Second review: bias-augmented EKF diagnostic and re-tuning, envelope isolation tests, fault-form stress test |
| 13 | CQR split clarified (always half/half of the calibration runs; text error only) |
| 14 | HG2 Kalman rows rescored on the same 24 records as all other HG2 rows |
| 15 | Draft v5 reporting changes; note on the duplicated "Amendment 8" heading |
| 16 | Samsung 30T Kalman rows rescored on the 24 test records; draft v6 benchmark framing; Group-SCP label |

Frozen files and their SHA-256: `evaluation/methods.py` `2d10c007...dcd47`, `src/sim.py` `9be30269...dacf`,
`src/ecm.py` `437e3b02...b68d`, `evaluation/exploratory_guard.py` `fe4d6bb4...a418`.

## Layout
| Folder | Content |
|---|---|
| `src/` | data loaders (CALCE, UM, LG HG2, A123 26650, Stanford, Panasonic, Samsung INR/30T), 2-RC ECM, batched EKF, sensor-fault simulator, drift envelope |
| `baselines/` | deep ensemble, Sage-Husa AEKF, bias-augmented EKF (runs, tuning, diagnostic, sweep) |
| `experiments/` | EKF tuning, run generation for every round, cut-off experiments, fault-form stress runs |
| `ablations/` | component ablations on the development folds |
| `evaluation/` | interval methods, folds, metrics, sign-flip tests with Holm, tables, mechanism and isolation analyses, number checks, MCU cost (`mcu/`), plans |
| `figures/` | `make_figs.py`, 300-dpi PNG and vector PDF |
| `paper/` | manuscript source, tables and figures |
| `results/` | CSV results (large `.pkl`/`.parquet` run files are not committed) |

## Reproduce
Raw data are not redistributed (CALCE terms; the Mendeley sets are CC BY 4.0). Download them and place the archives under
`data/raw/`. Then, in order:
```
# development (CALCE A123)
python src/convert_raw.py data/raw data/proc && python src/build_models.py
python experiments/tune_ekf.py && python experiments/generate_runs.py
python evaluation/evaluate.py main && sh ablations/run_ablations.sh
# round 1 (UM, HG2)
python experiments/confirm_runs.py && python evaluation/evaluate_confirm.py um && python evaluation/evaluate_confirm.py hg2
# round 2 (A123 26650, Stanford, Panasonic) and v2 LOPO on the development groups
python experiments/confirm2_runs.py <a26|st|pa> && python evaluation/evaluate_confirm2.py <a26|st|pa>
python evaluation/evaluate_v2.py <a123|um|hg2> lopo
# round 3 (INR, 30T)
python experiments/confirm3_runs.py <inr|s30> && python evaluation/evaluate_confirm3.py
# late baselines and exploratory analyses
python baselines/aekf_runs.py <key> && KF=aekf python evaluation/score_aekf.py
python baselines/tune_baekf.py <key> && BAEKF_TUNED=1 python baselines/baekf_runs.py <key> && KF=baekft python evaluation/score_aekf.py
python evaluation/spec_sensitivity.py && python evaluation/envelope_isolation.py && python evaluation/kalman_hg2_lopo.py   # HG2 and 30T Kalman rows on the LOPO test records
python experiments/stress_runs.py <key> <drift|off2x> && python evaluation/stress_eval.py <key> && python evaluation/stress_table.py
# paper tables, figures and the number check
python evaluation/paper_table_all.py && python figures/make_figs.py && python evaluation/check_v4_numbers.py
```
`<key>` is one of `a123 um hg2 a26 st pa inr s30`. Windows: use `.venv\Scripts\python`.
