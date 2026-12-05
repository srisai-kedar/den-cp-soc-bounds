# DEN-CP: Drift-Envelope-Normalised Conformal SOC Bounds — Phase 3 repository

Target: IEEE ISIE 2027 (Paris), track *Renewable Energy, Smart Grids and Energy Storage*.

## Layout
| Folder | Content |
|---|---|
| `src/` | data loaders (CALCE A123, UM LFP, LG HG2), 2-RC ECM identification, batched EKF, sensor-corruption simulator, drift envelope `z` |
| `baselines/` | deep-ensemble GRU (DE-GRU) and its training-run generator; all interval baselines live in `evaluation/methods.py` |
| `experiments/` | EKF tuning, cross-cell run generation, confirmatory run generation, cut-off experiments |
| `ablations/` | `run_ablations.sh` (component ablations on the development folds) |
| `evaluation/` | interval methods, fold logic, metrics, sign-flip tests + Holm, tables, mechanism analysis, C micro-benchmark, **pre-registered analysis plan with dated amendments** |
| `figures/` | `make_figs.py`, 300-dpi PNG + vector PDF |
| `tables/` | LaTeX tables + CSV twins, generated from `results/*.parquet` |

## Reproduce (order)
```
python3 src/convert_raw.py data/raw data/proc        # CALCE xlsx -> parquet
python3 src/build_models.py                          # OCV, ECM, model-error map per (cell, T)
python3 experiments/tune_ekf.py                      # EKF (r, q) on the characterisation cell only
python3 experiments/generate_runs.py                 # cross-cell runs, 20 sensor seeds x {anchor, wake}
python3 baselines/gen_train_runs.py && python3 baselines/de_gru.py
python3 evaluation/evaluate.py main && sh ablations/run_ablations.sh
python3 experiments/confirm_runs.py                  # UM LFP + LG HG2 (frozen method)
python3 evaluation/evaluate_confirm.py um && python3 evaluation/evaluate_confirm.py hg2
python3 evaluation/make_tables.py && python3 evaluation/mechanism.py && python3 figures/make_figs.py
python3 experiments/cutoff.py; python3 experiments/cutoff_runlevel.py dev; python3 experiments/cutoff_runlevel.py um
```
Raw data are not redistributed (CALCE terms; Mendeley CC BY 4.0): place the archives under `data/raw/`.

## Data and protocol
- **Development:** CALCE A123 APR18650 LFP, cells A1-007 and A1-008, DST/US06/FUDS from -10 to 50 degC (48 full discharges).
  Model from cell A, calibration/test on cell B, 6 folds (direction x calibration profile).
- **Confirmatory (scored once, after the method was frozen):** UM LiFePO4 18650 (measured 2.5 Ah; 15 discharges at 5/25/45 degC)
  and LG HG2 NMC (Kollmeyer, McMaster; 60 drive files, -20 to 40 degC). Each is modelled from its own characterisation tests only.
- Sensor model: Hall offset +-0.5 % FS, gain +-1 %, 5 mA / 2 mV noise; anchor (full charge) and wake-up (+-5 % stored SOC) starts.
- See `evaluation/ANALYSIS_PLAN.md` for the locked plan, its SHA-256 and four dated amendments.
