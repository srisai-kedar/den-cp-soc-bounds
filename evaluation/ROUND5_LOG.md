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

## Entry 2 — step 1b, the same candidates on the four round-4 groups (2026-12-08T23:17:37+05:30)
Script: evaluation/r5_dev_on_r4.py (candidates() of r5_redesign_dev.py unchanged; round-4 LOPO folds and runs, nominal).
Outputs: results/r5_r4_<g>.csv, results/r5_r4_seg_<g>.csv, per-fold parts results/r5_r4_part_<g>_<fold>.pkl.
The round-4 groups were seen in round 4 but none of these candidates had been evaluated on them, and the entry-1 choice
was made before this run. Their ECMs are identified on drive data (round 4), unlike the eight earlier groups.
Per-record relative interval-score gain vs Group-SCP, pooled over 142 records (sign-flip, 100 000 draws):
- Throughput conditioning (entry 1's choice): 2.0 % (p = 0.003, lower on 75 %), per group tg 0.1, pana 1.9,
  murata -2.1, m50 5.9 %; on the three round-4 primary groups -0.6 % (p = 0.53). The entry-1 gain did not carry over.
- DEN-CP v2: -2.8 % (p = 0.35); tg -6.8, pana 12.8, murata 18.0, m50 10.9 %.
- Selection between the Group-SCP and DEN-CP scores (Sel): 6.6 % (p < 1e-4, lower on 67 %); tg 1.0, pana 11.4,
  murata 16.2, m50 10.6 %. On the eight earlier groups: a123 10.5, um 17.9, hg2 1.6, a26 -2.9, st 0.1, pa 3.8,
  inr 21.7, s30 6.0 % (pooled 5.6 %). Positive on 11 of 12 groups.
- Guarded: Sel-G vs DEN-CP-G 3.7 % (p = 2e-4); valid on tg, pana, murata, m50 (DEN-CP-G also all four).
Decision (replaces entry 1's): the round-5 primary candidate is Sel, the envelope used only where a held-out half of the
calibration data shows it narrows the interval, with Group-SCP as the decisive control and Sel-G as the guarded variant.
Throughput conditioning is dropped. Sel is frozen as implemented in r5_redesign_dev.candidates.
