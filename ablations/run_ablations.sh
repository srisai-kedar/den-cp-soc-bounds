#!/bin/sh
# Component ablations of DEN-CP on the development folds (descriptive, per the analysis plan)
python3 evaluation/evaluate.py ablation && python3 evaluation/make_ablation_table.py
