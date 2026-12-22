> **WITHDRAWN 2026-12-22. Do not register.** See MASTER_PLAN.log.md, addendum 5.

# OSF registration text (Open-Ended Registration schema)

**Title**: Guarded conformal SOC bounds: a pre-registered confirmatory test on 28 LCO cells

**Category**: Methods and Measurement

**Description**: Confirmatory analysis plan for a journal rebuild of our earlier work on
distribution-free intervals for battery state-of-charge. The plan tests whether taking the
union of a conformal SOC bound with the global split-conformal interval ("guarding") keeps
the bound valid under cell, temperature, sensor-fault and age shift, at a measured width cost.
Primary method P = G(AgACI), the guarded aggregated adaptive conformal inference, fixed by a
pre-written rule applied to development data across 13 groups x 3 sensor-fault scenarios (39
cells) before any confirmation data was loaded. Confirmation on NASA Randomized Battery
Usage (Bole, Kulkarni & Daigle, 2014; 28 LCO 18650 cells, ~94,000 cell-hours, 1,943 reference
discharges), structure-checked only. Three sequentially tested one-sided hypotheses at
alpha = 0.05.

**Open-Ended Registration summary (field 432-2)**:

1. Headline claim. Taking the union of any conformal SOC bound with the global
   split-conformal interval keeps the bound valid under cell, temperature, sensor-fault and
   age shift, at a width cost that is measured, not assumed.

2. Primary method P = G(AgACI) = aggregated adaptive conformal inference (base method), wrapped
   by the generic guard G(B) = B union [s_hat +- q_SCP]. The base method AgACI was fixed by a
   pre-written rule (MASTER_PLAN.md section 5): "the base with the lowest pooled test-record
   mean Winkler among those whose guarded version G(B) is valid on every one of 24 group x
   scenario cells." The rule, applied to the Phase 2 development runs on 8 groups x 3 scenarios
   = 24 cells (results/p2_stress_<group>.csv), returned B* = AgACI. The subsequent runs on 5
   more groups (Turnigy, Panasonic, Murata, M50LT, CALB) brought the development evidence to 39
   cells; the same rule still returns B* = AgACI on 39 cells (results/p2_summary_all_v3.csv).

3. Confirmation data. NASA Randomized Battery Usage (Bole, Kulkarni & Daigle, 2014), all
   seven Randomized Battery Usage datasets, 28 LCO 18650 cells (RW1 to RW28), room temperature
   and about 40 degC, ~94,000 cell-hours total, 1,943 reference discharge cycles (for capacity
   ground truth). Structure only (file layout, step types, voltage / current / temperature
   ranges, step counts) has been checked; details in results/nasa_structure.json. No estimator,
   SOC, OCV or interval method has been run on any cell of this dataset at the time of
   registration.

4. Hypotheses, fixed sequence, one-sided, alpha = 0.05 (tested only if the previous one passed):

   H1 (validity). P meets the validity bar on the pooled confirmation test points AND per-cell
   coverage >= 85 % on >= 80 % of cells. Validity bar: coverage >= 88.0 % and worst-subgroup
   coverage >= 80 %.

   H2 (the guard works). d_c = worst-subgroup coverage of G(B) minus that of B per cell,
   averaged over six base methods (SCP, iEKF, cKF, ACI, AgACI, CPID, DEN-CP v2). Sign-flip
   test of mean d_c > 0 over cells; 100,000 draws; Holm within family.

   H3 (cost). Width ratio of P to SCP per cell; 95 % confidence interval of the mean ratio;
   claim "P is at most twice SCP's width" passes if upper limit <= 2.0 (fixed from the
   development pooled ratio 48.3 / 41 = 1.18, with ~70 % headroom).

5. Statistics. Cell as the independent unit; one-sided sign-flip, 100,000 draws, Holm
   correction within each family. Clopper-Pearson 95 % intervals for per-cell coverage.

6. Deviations. Any deviation from this plan (a crash, a data problem found while running, a
   necessary code fix) is recorded as a dated amendment in evaluation/MASTER_PLAN.log.md
   before the affected numbers are looked at.

7. Frozen files (SHA-256 at the time of registration):

   f377fe530df185d0bd703ef70ce39543fed3e48574fbb2221c0aa22ab045070c  src/new_baselines.py
   74afada71c65d462b90441e754e7e886f9467edff1965afb02399f6f0d0f4895  src/test_new_baselines.py
   1886ce1ff80b2ffe6895f203b819066849ac809407c9c53b436020e37712b49f  src/sensor_faults.py
   07df19803c50f3f81c8a6e382ad2eff54956232166fbf48238fdb0c88524aa19  src/test_sensor_faults.py
   ba03e8ed6e66c0dda3904f6c047a2feeadac15a3159137978c9fc5bed44bcfa7  src/data_nasa.py
   3be838e738e768067b4e99a154c056aecce4377fcdff9ba62ebbeb8453965735  evaluation/p2_eval.py
   d7f1ddf66c8fbbe29c0917258fcd1800a2952e828f93103ed58b350f317a7b91  evaluation/p2_stress.py
   c51588f256837358bd4b1cdc20a6811672a9c39c7d0b72bff430957928784ffa  evaluation/p2_r4r5.py
   c8b78300cda3fbb3a1a03aafe1fbbc1f5d8b7e727c05ffac9ec1413cfc168211  evaluation/MASTER_PLAN.md

8. Source commit: on branch `master-plan`, commit 6868ab8 of
   github.com/srisai-kedar/den-cp-soc-bounds (plus the addenda commits that follow the plan
   filing but do not touch the frozen files).

**Foreknowledge statement (field 432-4)**:

"Authors' limited observation of the data could not influence their analysis decisions."

The 28 NASA Randomized Battery Usage cells have had only their file layout and ranges inspected
(results/nasa_structure.json; src/data_nasa.py computes no SOC, OCV, estimator state or interval
method output). The primary method's parameters are fixed in src/new_baselines.py and in
evaluation/MASTER_PLAN.md section 5-6; no NASA cell's data was used to choose them.

**License**: CC0 1.0 Universal (schema id 563c1cf88c5e4a3877f9e96c)

**Subject**: Engineering (schema id 584240da54be81056cecaca9)

**Files (432-14)**: evaluation/MASTER_PLAN.md and the eight code files listed above. GitHub
repository link (branch master-plan) and commit hash included in the summary.
