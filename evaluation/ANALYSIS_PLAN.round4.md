# Round 4 confirmatory analysis plan (to be locked and filed before any estimator runs on the fresh data)

Project: DEN-CP, uncertainty bounds for battery state-of-charge estimation. Repository: srisai-kedar/den-cp-soc-bounds,
branch `round4`. Earlier rounds: locked plans `evaluation/ANALYSIS_PLAN*.locked.md`; ISIE 2027 submission archived at
doi:10.5281/zenodo.24889564. Exploratory round-4 work: `evaluation/ROUND4_LOG.md`.

Status at the time of writing: the fresh datasets below have been downloaded, unzipped and loaded for a structure check
only (durations, start voltages, capacities, peak currents, OCV ranges; `results/r4_fresh_structure.txt`). No estimator,
envelope or interval method has been run on any fresh drive record. The confirmatory pipeline has been dry-run on an
old group (UM LFP), where it reproduces the exploratory runs bit for bit.

## 1. Background and what is being confirmed

Rounds 1 to 3 (eight public groups) found the EKF-based bounds invalid, the guarded DEN-CP valid on 7 of 8 groups, and
no confirmed efficiency gain from the physics envelope (pooled gain 0%, p = 0.93). Exploratory round 4 on the same eight
groups found that (a) the envelope's failure was largely a model problem: identifying the ECM resistances on drive data
(nested leave-profile-out) cut the estimator error on six groups; (b) letting calibration data choose how strongly to
use the envelope (AdaZ) and correcting the miscoverage level once per drive (ACI-run) gave narrower valid bounds; and
(c) the guarded combination G-ACI-run(AdaZ) was valid on 7 of 8 groups (6 of 8 at twice the datasheet sensor offset)
and 13.9% narrower than the guard, with no group worse by more than 5%. Because all of this was found on data already
seen, it is confirmed here on data never used in the project.

## 2. Data

Primary (82 drive records):
- Turnigy Graphene 5 Ah (Kollmeyer, McMaster; Mendeley 10.17632/4fx8cjprxm.1): 40, 25, 10, 0, -10 degC; UDDS, HWFET,
  LA92, US06, Mixed1-8. 57 records.
- Panasonic NCR18650B, NCA (University of Malaya; Mendeley 10.17632/29kw38kzwj.1): 45, 25, 5, -5 degC; DST, FUDS,
  UDDS, WLTS, US06. 20 records.
- Murata VTC6, NMC (same record): -5 degC; DST, FUDS, UDDS, WLTS, US06. 5 records.
Secondary: LG INR21700 M50LT, NMC (Yao and Kowal, TU Berlin DepositOnce): 45, 35, 25, 15, 5 degC; 12 cycles over three
cells; 60 records. No OCV test exists: pseudo-OCV (see 3).

Structural rules (fixed from the structure check, `src/data_fresh.py`): Turnigy duplicated files -> the file with the
largest discharged charge; records discharging less than 50% of Q excluded (25 degC Mixed2, -10 degC Mixed5).
Panasonic/Murata UDDS, WLTS, US06 sheets labelled by peak current (3.00, 2.95, 3.89 A); this relabels the rotated
Panasonic -5 degC sheets. Murata: -5 degC only (its other workbooks are not drive-cycle files). Turnigy -20 degC has no
drive cycles. No other record is excluded for any reason.

## 3. Pipeline (frozen code; hashes in 8)

Loaders `src/data_fresh.py` (rules of the earlier HG2 and UM loaders). Characterisation per temperature: Turnigy OCV from
the C/20 discharge, Q from the 1C capacity tests; Panasonic/Murata OCV from HPPC rests >= 3000 s, Q from the HPPC record;
M50LT pseudo-OCV = mean over its three cells of the average of the 1C CC-charge and 1C discharge curves of the 25 degC
capacity test, Q = mean 1C discharge capacity, used at every temperature.

Run generation `experiments/r4_confirm_runs.py`: every profile of a group is a leave-one-profile-out fold. For fold p and
record q at temperature T, the 2-RC ECM is identified (src/ecm.identify) on the group's drive records at T whose profile
is neither p nor q's (only p excluded when q's profile is p); OCV and Q from T's characterisation; residual map from the
fit records. EKF noise (r, q_soc) chosen per (fold, T) on the records at T excluding p (grid of the earlier rounds, 10 s
averages, 4 replays). If fewer than two fit records remain, T's HPPC test is used instead (logged). Sensor corruption as
in every earlier round (offset U(+-B), B = 0.025 A x Q_nom / 1.1 Ah; gain U(+-1%); noise 5 mA / 2 mV), 20 replays per
record (anchor at full charge + four wake starts), seeds 13000 / 14000 / 15000 / 16000 + record index for Turnigy,
Panasonic, Murata, M50LT. Q_nom = 5.0, 3.4, 3.0, 4.93 Ah. Stress scenarios: drift (offset ramp within the datasheet) and
off2x (constant offset up to 2B), only the test-profile records of each fold, fitting and tuning nominal.

Evaluation `evaluation/r4_confirm_eval.py`: calibration = fold p's runs of the other profiles with even run index; test =
profile p's runs with odd run index (faulted runs in the stress scenarios). Every record is tested in exactly one fold.
Methods: `evaluation/r4_st_eval.methods` unchanged (EKF, SCP, Group-SCP, DEN-CP v2, DEN-CP-G, AdaZ, ACI-run, ACIsub and
the guarded variants).

Proposed method P = G-ACI-run(AdaZ): Mondrian split-conformal over temperature band x start type x SOC region, with the
scale (z + 0.005)^g or (z_open + 0.005)^g, g in {1/4, 1/2, 1}, or no scale, chosen by inner leave-profile-out on the
calibration data; per-drive adaptive level alpha_{r+1} = alpha_r + 0.1 (0.1 - miss_r), clipped to [0.005, 0.5], restarted
at 0.1 in every fold, test drives processed in (record, run index, start type) order, a drive's miss rate revealed after
it ends; half-width guarded from below by the global split-conformal quantile. Ablation A = G-ACI-run(Group-SCP): P
without the envelope (scale fixed to 1).

## 4. Hypotheses and tests (primary groups: Turnigy, Panasonic, Murata), `evaluation/r4_confirm_tests.py`

Fixed sequence, one-sided, alpha = 0.05; a hypothesis is tested only if the previous one passed.
- H1 (validity). P meets the validity bar (coverage >= 88.0% after rounding to 0.1 and worst subgroup coverage >= 80%,
  subgroups = temperature band, SOC band, start type; `stress_eval.summarize`) on the pooled nominal test points of the
  three primary groups AND on at least two of the three groups individually. Pass/fail, no p-value.
- H2 (efficiency). Unit = test record. d_r = (W_SCP - W_P) / W_SCP with W = mean Winkler score (alpha = 0.1) of the
  record's test points. One-sided sign-flip test of mean(d_r) > 0 (100 000 draws, seed 2026).
- H3 (physics envelope). As H2 with comparator A (d_r = (W_A - W_P) / W_A).

Interpretation fixed in advance: H1-H3 all pass -> confirmed: valid, more efficient than split conformal, and the
envelope adds efficiency. H1-H2 pass, H3 fails -> the guarded per-drive adaptive method is confirmed; the envelope's
contribution is not. H1 passes, H2 fails -> valid but not more efficient than split conformal. H1 fails -> not
confirmed. Every outcome is reported.

## 5. Secondary analyses (reported, no confirmatory claim)

The H1-H3 criteria on M50LT alone. Per-group validity and coverage for every method. Validity counts and record-level
gains in the drift and off2x scenarios. Mean relative Winkler gains of P and A against the guard DEN-CP-G, Group-SCP and
SCP. EKF estimator RMSE per group. Kalman (EKF +-1.645 sqrt(P)) coverage.

## 6. Deviations

Any deviation from this plan (a crash, a data problem found while running, a necessary code fix) is recorded as a dated
amendment in `evaluation/ROUND4_LOG.md` before the affected numbers are looked at, with the reason, and both the planned
and the amended result are reported when both exist. The plan file itself is not edited after filing.

## 7. Compute

Expected run time on one core: Turnigy about 1 h, Panasonic about 10 min, Murata about 2 min, M50LT about 1 h for the
nominal runs; the stress runs are shorter. Commands:
`python experiments/r4_confirm_runs.py <g> [drift|off2x]` for g in tg, pana, murata, m50; then
`python evaluation/r4_confirm_eval.py <g>`; then `python evaluation/r4_confirm_tests.py`.

## 8. Frozen files (SHA-256)

Listed in `evaluation/ANALYSIS_PLAN.round4.sha256`, generated together with this file.
