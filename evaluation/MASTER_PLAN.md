> **WITHDRAWN 2026-12-22, never registered.** The results this plan rests on came from faulty code. See MASTER_PLAN.log.md, addendum 5. Do not register or run it.

# Master analysis plan: guarded conformal SOC bounds

Project: DEN-CP (den-cp-soc-bounds), branch `master-plan`. Earlier rounds locked in
`evaluation/ANALYSIS_PLAN*.locked.md`, `evaluation/ANALYSIS_PLAN.round{4,5,6,7,9}.md`.
Previous ISIE submission archived at doi:10.5281/zenodo.25317386.

This plan is for the journal rebuild. Round 9 folds into Phase 2 of this plan, superseding
its stand-alone registration. The plan is pre-registered on OSF before the confirmation data
(section 6) is loaded for any purpose other than the structure check in section 4.

## 1. Claim to be tested

Taking the union of any conformal SOC bound with the global split-conformal interval
("guarding") keeps the bound valid under cell, temperature, sensor-fault and age shift,
at a width cost that is measured, not assumed. The guard is tested on several base methods,
not on one favoured method.

## 2. Development evidence (already seen; no new claim)

Exploratory and confirmatory results from rounds 1-9 are catalogued in
`evaluation/ROUND4_LOG.md`, `evaluation/ROUND5_LOG.md` and the earlier log files.
Phase 1-2 of this plan has already been executed on the eight original groups (results
in `results/p2_summary_all.csv` and `results/p2_stress_<group>.csv`): the guard lift
in worst-subgroup coverage is positive on every one of 24 group x scenario cells for
five of six base methods tested, with sign-flip p < 1e-4 (table in section 5 below).
The results for Turnigy, Panasonic, Murata, M50LT and CALB (round-4/5 data) will
complete the development picture before freezing.

## 3. Methods

Estimators: EKF and UKF with the round-4 drive-data ECM fit (nested leave-profile-out),
NEES-tuned noise.

Base interval methods B tested:
- SCP, Group-SCP, Mondrian-SOC, DEN-CP v2 (SOC3) (existing).
- iEKF: covariance-inflated EKF, inflation factor from calibration (`src/new_baselines.iekf`).
- cKF: conformalised Kalman filter (SCP on |e|/sqrt(P); `src/new_baselines.ckf`).
- ACI, AgACI, CPID: adaptive conformal, aggregated-rate ACI, conformal PID
  (`src/new_baselines.aci,agaci,cpid`).
- IntObs: 1-RC monotone interval observer with datasheet-bounded sensor errors
  (`src/new_baselines.interval_observer`).

Guard: G(B) = B union [s_hat +- q_SCP], q_SCP the global split-conformal quantile of the
same calibration set (`src/new_baselines.guard`). Idempotent on SCP: G(SCP) = SCP.

## 4. Shifts tested

Development:
- Temperature: all temperatures jointly, under LOPO folds (existing).
- Sensor faults, three scenarios per group: nominal, drift (time-varying offset within the
  datasheet), off2x (constant offset up to 2 x datasheet). Already run on the eight
  original groups; to be repeated on Turnigy/Panasonic/Murata/M50LT/CALB.
- Five independent sensor-fault families (section `src/sensor_faults.py`) drawn from public
  datasheets of parts common in production BMS designs: Hall-sensor offset + temperature
  drift (Allegro ACS758), shunt + amp gain error (INA226), ADC quantisation (12-bit front
  end), offset random walk, voltage-tap offset (LTC6811). The interval methods are never
  told the true fault bounds.
- Cell shift: leave-one-cell-out where the group has >= 3 cells (CALB 11, M50LT 3,
  confirmation data). Calibration pooled over the other cells.
- Chemistry shift: leave-one-chemistry-out (LFP / NMC / NCA / LCO) with calibration
  pooled over the others.

Confirmation (new data; see section 6).

## 5. Metrics, validity and the pre-chosen B*

Per unit (record or cell): coverage, worst-subgroup coverage, mean width, Winkler score
(alpha = 0.1). Validity bar (unchanged): coverage >= 88.0 % and worst-subgroup >= 80 %.
Over-coverage reported: > 97 % flagged as "conservative".
Statistics at cell level: one-sided sign-flip, 100 000 draws, Holm correction within family.
Clopper-Pearson 95 % intervals for per-cell coverage.

B* selection rule (frozen now from development results on the eight original groups):
B* = the base method with the lowest pooled test-record mean Winkler among those whose
guarded version G(B) is valid on every one of the 24 group x scenario cells.

Applied to the development run:
- G(B) valid on 24/24: G(ACI), G(AgACI).
- Pooled mean Winkler: AgACI 60.2, ACI 64.5.
- B* = AgACI. The proposed method P = G(AgACI).

Secondary recommendation reported alongside P: DEN-CP-G, valid on 20/24 cells, mean
Winkler 34.3 (43 % lower than P) and mean width 28.9 vs 58.6 %. The paper reports
both P (the registered pick) and DEN-CP-G, and lets the reader pick between validity
on more groups and sharper intervals.

Paired sign-flip test of worst-subgroup lift on 8 groups x 3 scenarios (development):

| Base B | mean lift (pp) | min lift (pp) | frac > 0 | p |
|---|---:|---:|---:|---:|
| iEKF | +11.81 | +4.63 | 1.00 | < 1e-4 |
| cKF | +11.81 | +4.63 | 1.00 | < 1e-4 |
| ACI | +14.88 | +7.38 | 1.00 | < 1e-4 |
| AgACI | +3.06 | +0.34 | 1.00 | < 1e-4 |
| CPID | +1.42 | +0.34 | 1.00 | < 1e-4 |
| IntObs | +0.11 | 0.00 | 0.25 | 0.031 |

## 6. Confirmatory test (frozen before the confirmation data is analysed)

Data: NASA Randomized Battery Usage (Bole, Kulkarni, Daigle, 2014), 28 LCO 18650 cells,
random-walk discharges from 4.2 V at room temperature and about 40 degC, reference and
pulsed-load cycles for capacity and OCV. New chemistry (LCO) and real aging. Downloaded
once by the user, structure-checked (file layout, sampling, durations, start voltages,
capacities) as in round 4; no estimator or interval method until this plan is registered.

Primary unit: cell. Primary method: P = G(AgACI) as fixed in section 5.

Hypotheses, fixed sequence, one-sided, alpha = 0.05:
- H1 (validity). P meets the validity bar on the pooled confirmation test points AND
  per-cell coverage >= 85 % on >= 80 % of cells.
- H2 (the guard works). d_c = worst-subgroup coverage of G(B) minus that of B per cell,
  averaged over the six base methods B of section 3 that the paper's main table uses
  (SCP, iEKF, cKF, ACI, AgACI, CPID, DEN-CP v2; IntObs excluded because its guard rarely
  differs from it). Sign-flip test of mean d_c > 0 over cells.
- H3 (cost). Width ratio of P to SCP per cell; the 95 % confidence interval of the mean
  ratio is reported and the claim "P is at most twice SCP's width" passes if its upper
  limit <= 2.0. (Upper limit fixed from the development pooled ratio 58.6 / 41.1 = 1.43,
  with a 40 % headroom.)

Every outcome is reported.

## 7. Order of work

0. This plan (committed, hashed, registered).
1. Phase 1 (done): new baselines and guard wrapper, 13 unit tests passing.
2. Phase 2 (done on eight original groups; to be rerun on Turnigy/Panasonic/Murata/M50LT/CALB
   via Claude Code on the Windows run machine): all methods on nominal, drift, off2x
   scenarios, LOPO folds, outputs `results/p2_stress_<group>.csv`.
3. Phase 2 (continued): sensor-fault families (`src/sensor_faults.py`) added to the run
   generator; leave-one-cell-out splits for CALB and M50LT.
4. Confirmation data structure check (user downloads; Claude runs the loader on the Windows
   machine).
5. Confirmation runs (only after the plan is registered); H1-H3; report every outcome.
6. Journal rewrite.

## 8. Frozen files (SHA-256 in `evaluation/MASTER_PLAN.sha256`)

- `src/new_baselines.py`
- `src/test_new_baselines.py`
- `src/sensor_faults.py`
- `src/test_sensor_faults.py`
- `evaluation/p2_eval.py`
- `evaluation/p2_stress.py`
- `evaluation/MASTER_PLAN.md`

Deviations: any deviation from this plan (a crash, a data problem found while running, a
necessary code fix) is recorded as a dated amendment in `evaluation/MASTER_PLAN.log.md`
before the affected numbers are looked at.
