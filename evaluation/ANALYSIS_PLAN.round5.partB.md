# Round 5 confirmatory analysis plan, Part B: data, folds and pipeline
# (written after Part A (commit 53f124d, OSF 5ad4h) and Deviation 1, after a structure-only check of the CALB data;
#  committed and hashed before any estimator, envelope or interval is run on CALB)

## 1. Data actually used
CALB L148N58A, 58 Ah prismatic NMC811 cells (Fasolato et al., Data in Brief 58 (2025) 111301; Mendeley
10.17632/ycx459r5c3.2), "Processed Data" .mat files. 11 cells x 3 ambient temperatures (10, 25, 40 degC) x 3 drive
cycles (WLTP, UDDS, US06) = 99 records. Turku and aged-A123 data could not be obtained (ROUND5_LOG Deviation 1); the
confirmatory family is CALB alone.
What was looked at before this file (ROUND5_LOG entries 3-4): file layout; for every record its duration, discharged
fraction of capacity, first/last voltage and the cells' C/20 capacities (experiments/r5_structure_check.py ->
results/r5_structure_calb.csv); the protocol steps of one raw workbook; the start-SOC table below. No estimator,
envelope or interval method has been run on any CALB record.

## 2. Loader rules (src/data_r5.py)
- 1-s synchronous bin means of the 0.1-s processed samples; cell temperature = TempC.
- Q (true capacity) = the cell's own C/20 discharge capacity at that temperature.
- Reference SOC = s0 + charge since the record's start / Q. s0 = laboratory coulomb count since the end of the most
  recent full CCCV charge in the same test session, at the first sample of the record's first step, matched to the
  processed file by its first current and voltage (experiments/r5_calb_start_soc.py -> results/r5_calb_start_soc.csv):
  WLTP 1.000; UDDS 0.822-0.842; US06 0.644-0.667.
- Exclusions (structural, fixed now): records discharging < 0.5 Q (none); records whose session holds no full charge
  before them (s0 = NaN): US06 at 25 degC of cells 59294, 59485, 59690, 59861, 60195, 60644. Records used: 93.
- Characterisation per cell and temperature: pseudo-OCV = mean of the C/20 charge (CC part) and C/20 discharge curves on
  their own throughput SOC axes; HPPC_C3 kept for reference only (not used by the pipeline below).

## 3. Folds and pipeline (experiments/r5_runs.py)
- Folds: leave-one-profile-out over WLTP, UDDS, US06 (3 folds). Fold p: calibration = runs of the other two profiles
  with even run_idx; test = profile p, odd run_idx (nominal); faulted runs of profile p, odd run_idx (drift, off2x).
- Estimator model for record q (cell c, temperature T) in fold p: 2-RC ECM identified (src/ecm.identify) on the drive
  records at T of every other cell whose profile is not p; OCV = mean pseudo-OCV of those cells, Q_model = mean of their
  capacities (a sister-cell capacity table; the reference uses the cell's own Q). Residual map from the fit records.
- EKF noise per (fold, T): experiments/r4_st_drivefit.tune on the drive records at T whose profile is not p, with the
  model identified on all of them.
- Runs: 40 corrupted replays per record, as in every round: 20 anchored at the record's start SOC (known after the rest
  that precedes every drive cycle) and 5 wake starts at each of 20/35/50/65 % of the record with stored-SOC error
  U(+-5 %); seed 17000 + record index (record order of data_r5.calb_segments). Sensor model and B = 0.025 x 58 / 1.1 A as Part A section 2.
- Stress scenarios drift and off2x: experiments/stress_runs.py fault forms, test-profile records only.

## 4. Evaluation and tests
evaluation/r5_confirm_eval.py (methods: r5_redesign_dev.candidates unchanged, plus the EKF band) and
evaluation/r5_confirm_tests.py implement Part A section 4 exactly: H1 on the pooled nominal test points of Sel-G (and 1
of 1 dataset); H2 Sel vs Group-SCP and H3 Sel-G vs DEN-CP-G, per-test-record relative Winkler gain, one-sided sign-flip,
100 000 draws, seed 2027, fixed sequence. 93 test records enter H2/H3 (each record is a test record in exactly one fold).
Everything else in results/r5c_tests.json is secondary.

## 5. Freezing
The SHA-256 of this file and of every pipeline file is listed in evaluation/ANALYSIS_PLAN.round5.partB.sha256 and
checked before and after the run. Deviations are dated entries in evaluation/ROUND5_LOG.md, written before the numbers
they affect are looked at.
