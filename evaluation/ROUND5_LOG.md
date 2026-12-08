# Round 5 log (development; nothing here is confirmatory)

## Entry 1 — step 1, candidate redesigns on the eight existing groups (2026-12-08T21:28:15+05:30)
Script: evaluation/r5_redesign_dev.py (same LOPO folds and summarize() as stress_eval.py; nominal, drift, off2x).
Outputs: results/r5_dev[_drift|_off2x]_<group>.csv and *_seg_<group>.csv. The eight groups have all been used before
(rounds 1-3), so every number below is in-sample development evidence, and five candidates were tried, so the best
one's advantage is expected to shrink on new data.

Nominal, pooled over 195 test records (sign-flip on per-record mean interval score):
- Throughput conditioning (Group-SCP keys x median split of Ah throughput since the run's start, SOC3xThr2):
  7.4 % lower interval score than Group-SCP, p < 1e-4, lower on 86 % of records and positive on all 8 groups
  (1.2-31.2 %); drift 7.2 %, 2x offset 6.2 %, both p < 1e-4. Valid on 5 groups (Group-SCP 4). Versus DEN-CP v2:
  2.1 %, p = 0.50 (tie). Its guarded version ties DEN-CP-G (0.0 %, p = 0.99, both valid on 7) but has a lower
  worst-group floor (Stanford 35.5 vs 61.6 %; 2x offset 35.7 vs 71.8 %).
- Envelope bins (z as a ranking): Z3 1.5 % (p = 0.49), SOC3xZ2 6.1 % (p < 1e-4) but valid on only 3 groups.
- Conformal selection between the Group-SCP and DEN-CP scores (Sel): 5.6 % (p < 1e-4), valid on 5; guarded Sel-G
  ties DEN-CP-G (-0.3 %).
- Capacity-aware envelope: not tested; needs the filter pipeline rerun with an online capacity estimate.
- For reference on the same 195 records: DEN-CP v2 vs Group-SCP 5.4 % (p = 0.016); DEN-CP-G vs SCP 22.8 %
  (p = 1e-4) but lower on only 28 % of records (gain concentrated in a few records).

Power (bootstrap of the 195 per-record log ratios, sign-flip at 0.05): throughput conditioning vs Group-SCP has
power 0.99 with 40 new records at the development effect, 0.51 at half the effect, 0.89 with 100 records at half.

Decision for the next step: carry forward throughput conditioning (SOC3xThr2) as the single primary candidate, with
Group-SCP as the decisive control; freeze it before any untouched data is loaded; register on OSF; aim for >= 100
untouched test records.
