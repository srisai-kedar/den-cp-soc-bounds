# Master-plan log (deviations and amendments)

## 2026-12-20 - plan filed

Master plan drafted and hashed. Development runs on the eight original groups done before
filing (results in `results/p2_summary_all.csv`, `results/p2_stress_<group>.csv`). B* chosen
from these results by the rule in MASTER_PLAN.md section 5: B* = AgACI, P = G(AgACI).
Phase 2 on the round-4/5 groups (Turnigy, Panasonic, Murata, M50LT, CALB) and the
sensor-fault families are not yet run; they are the next step and must complete before the
confirmation data is loaded.

## 2026-12-20 - Phase 2 extension on laptop (addendum 1)

Additional development runs on the laptop VM (sklearn 1.5.2, Python 3.10, OneDrive-mounted
repo):

- Murata: all three scenarios, full LOPO folds (5 profiles) in one pass. Output
  `results/p2_stress_murata.csv`.
- Panasonic: all three scenarios, run per profile (DST, FUDS, UDDS, US06, WLTS) under a
  180 s per-call timeout limit of the laptop shell. Outputs `results/p2_stress_pana_<P>.csv`
  and `results/p2_points_pana_<P>.parquet`. Per-profile summaries are aggregated into
  `results/p2_summary_all_v2.csv` using mean coverage and min-over-profiles worst subgroup
  (conservative; a later pooled summarize over all records will be stricter in one direction
  and looser in the other; the full-pool summary belongs to the final paper).
- Turnigy HWFET: only the nominal fold completed within the laptop timeout; the drift and
  off2x folds were started but not written. Output is not committed.
- M50LT and CALB: not run on the laptop because a single profile's nominal pickle (~300 MB
  for M50LT, ~770 MB for CALB) does not fit in the shell's 180 s I/O budget over the
  OneDrive-mounted path. They will be run via Claude Code on the Windows machine directly
  (the pickles then stream from local disk, not OneDrive), one call per group, using
  `evaluation/p2_r4r5.py`.

Cross-group summary extended from 8 to 10 groups x 3 scenarios = 30 cells (table in
`results/p2_summary_all_v2.csv`). The B* rule gives the same answer: only G(AgACI) and
AgACI are valid on 30/30 cells, with G(AgACI) having lower pooled mean Winkler
(51.7 vs 53.0). B* = AgACI, P = G(AgACI) confirmed.

## 2026-12-20 - fix to new_baselines._scp_width_at (addendum 2)

Vectorised `_scp_width_at` (from a scalar loop to NumPy indexing) accidentally changed the
behaviour at k = 0 (empty-conformal case): the original scalar code returned `s[k-1]`, which
NumPy interprets as `s[-1]` (max residual), but the vectorised version was clipping k - 1 to
0 (min residual). Both edges are defensible, but the original is what the earlier results
used, so `_scp_width_at` was corrected to match it exactly. Re-run of HG2 under the corrected
version reproduces every method's cover, worst, width and Winkler bit-for-bit (ACI 82.96 /
62.05 / 34.03 / 41.32 both before the vectorisation and after the correction). Committed with
the matching patch only; unit tests still pass unchanged.

## What still needs to run before the plan is registered

- Phase 2 on M50LT, CALB and the remaining Turnigy profiles: via Claude Code on the Windows
  run machine, one call per group (`python evaluation/p2_r4r5.py <g>`).
- Sensor-fault families (`src/sensor_faults.py`) wired into `experiments/stress_runs.py` and
  rerun on every group (same machine).
- Leave-one-cell-out splits added for CALB (11 cells) and M50LT (3 cells).
- NASA Randomized Battery Usage download (7 zips from data.nasa.gov) - only the user can do
  this because data.nasa.gov is not in the Claude cloud environment's allow-list and the
  browser-pane download goes to the user's Downloads folder, not to a path the laptop
  bridge can see.
- Structure check of the NASA data (new loader; no estimator or interval method until the
  plan is registered).
- OSF registration.
- Phase 5 (confirmation) and Phase 6 (rewrite) follow registration.
