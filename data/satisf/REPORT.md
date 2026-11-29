# Property satisfiability — measured, probed, and predicted from structure alone

Task: `task-6`. Question: can a structure meet a property requirement, and can we predict in advance
whether it can? Everything here uses data already in the repo plus the native PDB files from GPU2.
**No GPU was used and no model was run for this analysis.**

## Files

| file | content |
|---|---|
| `per_backbone.tsv` | per-backbone cell means/sds per λ, modifiability, floor, design-level floor, any-arm floor, satisfiability flags at R=0.20/0.15/0.10 |
| `satisfiability_table.md` | Table 1: thresholds × three definitions, bootstrap CIs, confident/ambiguous calls, floor/modifiability distributions, best-arm analysis |
| `probe_results.md` | Table 2: two-point linear (required protocol), log-linear, one-point, LOO-calibrated variants; pass/fail confusion; cost-vs-designs sensitivity |
| `structure_correlations.csv` | 26 model-free PDB features × Pearson/Spearman vs floor and vs modifiability, BH-FDR q |
| `regression_results.md` | Table 3: ridge LOO R², permutation p, α sensitivity, satisfiability AUC/accuracy, probe-vs-structure comparison, standardised coefficients |
| `structure_predictions.tsv` | per-backbone measured floor vs LOO predictions (STRUCT6/7/9) |
| `structure_features.tsv` | the 26 raw features per backbone (provenance: `pdb` column) |
| `satisf_data.json`, `regressions.json` | machine-readable versions of everything above (used by the figure) |

Scripts (repo top level, prefix `satisf_`): `satisf_analysis.py` (floors/probes),
`satisf_features.py` (PDB features), `satisf_predict.py` (correlations + ridge LOO + classification),
`satisf_plot.py` (figure). Deliverables: `figs/satisfiability.png`, `drafts/satisf_section.md`.

## Definitions

- `m(b, λ)` = mean `surf_apolar` over the 16 designs of backbone `b` at λ (cell mean; cell sd kept).
- **modifiability** `M(b) = m(b,2) − m(b,20)` — how far the property travels.
- **floor** `F(b) = min_λ m(b,λ)` — best achievable cell mean. λ=20 is the argmin for **35/35** backbones.
- **satisfiable at R** ⇔ `F(b) ≤ R` (cell-mean definition; design-level reachability reported separately).
- Exposure-masked surface arm = `surf2/surf5/surf10/surf20` only. `surfglob20` is the global-penalty
  ablation and is **not** part of the λ sweep; it is only used in the "any arm" sensitivity.

## Key results

1. **Modifiability spans 6.2×** (2LZM 0.062 … 3PGK 0.384, median 0.182); the median backbone gives up 49% of
   its surface apolarity. **Floor**: median 0.173, IQR 0.142–0.213, range 0.040 (1BDD) … 0.306 (1FKB).
2. **Satisfiability** (cell-mean floor ≤ R): **22/35** at R=0.20 [95% bootstrap 16, 27], **11/35** at 0.15
   [6, 17], **4/35** at 0.10 [1, 8]. Per-design reachability: 29/17/7. Any arm including the global variant:
   27/15/7. Confident calls (floor ± 1.96 SE): 19/5/11, 7/8/20, 4/1/30 (pass/ambiguous/fail).
3. **Two-point probe (λ=2,5 → λ=20).** The required *linear* extrapolation **fails** — MAE 0.169,
   bias −0.165, 16 false positives at R=0.15 — because the λ=2→5 local slope is ~2× the global slope. A
   *log-linear* extrapolation at the same cost (32/64 refolds, 50%) gives MAE 0.045, r=0.82, 27/35 correct
   calls; a LOO-calibrated log-linear probe gives MAE 0.023, 32/35. One-point probe (λ=2 + k=−0.01005,
   16 refolds) gives MAE 0.045 but no ranking signal (R² −0.09). 2 λ × 8 designs (16 refolds, 25%) gives
   MAE 0.050.
4. **Structure-only prediction.** Model-free PDB features predict the floor with ridge LOO
   R² = **0.28** from geometry alone (6 features) and **0.35** with native chemistry (9 features);
   MAE 0.038 vs floor sd 0.059; permutation p = 0.003 / 0.001. Mean CA burial alone gives R² = 0.33, and
   its relation to the floor survives controlling for chain length (partial r = 0.63). Ranking backbones by
   predicted floor separates satisfiable/unsatisfiable at AUC 0.83 (R=0.15), 0.74 (R=0.20); the 11
   most-satisfiable predictions contain 7 true passes.

## Verification of the preliminary numbers in the task brief

The brief quoted modifiability 2LZM 0.072 → 3PGK 0.414 (6×), median floor 0.170, and 25/13/5 backbones
reaching 0.20/0.15/0.10. **These numbers are reproducible only by pooling `surf20` with `surfglob20`**, i.e.
grouping the file by `lam` without filtering by `arm` — at λ=20 the file contains both the masked arm and
the global-penalty ablation (2 arms × 16 designs). Under that (incorrect) pooling the numbers are
0.0715 / 0.4145, median 0.1703, 25/13/5 — exactly the preliminary values.

Corrected, per-arm: modifiability 0.0619 (2LZM) → 0.3838 (3PGK) = **6.2×**, median floor **0.1728**,
counts **22/11/4**. Admitting the global variant as a real extra option gives 27/15/7. The 6× headline
survives; the counts do not. The draft (`drafts/satisf_section.md`) uses the corrected numbers and reports
the two sensitivities.

## Data provenance and reproduction

- Sweep data: `results/lam_sweep/designs_analyzed.tsv` (35 × 4 × 16 = 2,240 designs; 0 missing cells).
- The 11-arm main run (`results/p16/designs_analyzed.tsv`) is used **only** as a toolbox check: no arm in
  it beats the λ=20 masked arm (checked for all 35 backbones).
- Native structures: GPU2 `~/invfold_survey/data/{target}.pdb`, fetched with
  `rsync -az -e "ssh -o ConnectTimeout=25" GPU2:'~/invfold_survey/data/*.pdb' /tmp/satisf_pdb/`
  (35/35 targets present; 40 files total, extra PDBs unused). Only chain A is read, with
  ProteinMPNN's own residue-order parsing (MSE→MET, missing residues as placeholders).
- Re-run, in order, from `invfold_survey/` (CPU only, ~1 min total):
  ```
  /Users/zhangyinghan/miniconda3/bin/python3 satisf_analysis.py   # floors, thresholds, probes
  /Users/zhangyinghan/miniconda3/bin/python3 satisf_features.py   # PDB features
  /Users/zhangyinghan/miniconda3/bin/python3 satisf_predict.py    # correlations, ridge LOO, classification
  /Users/zhangyinghan/miniconda3/bin/python3 satisf_plot.py       # figs/satisfiability.png
  ```
  `satisf_analysis.py` then `satisf_predict.py` must run in that order (the predictor reads
  `per_backbone.tsv` and `satisf_data.json`). Bootstrap seeds are fixed (seed 0), permutation seed 0.

## Data-consistency notes

- `results/lam_sweep` and `results/p16` carry the same `g_surf10` designs for 33 backbones (identical
  sequences), but 16 of those cells (all 1AYE) have slightly different `surf_apolar` values in the two
  files (max |Δ| = 0.074). The λ sweep is internally consistent and is the only source used for the
  quantitative results; the p16 comparison is a rank-level toolbox check and is unaffected (λ=20 masked
  floor is the toolbox minimum for all 35 backbones even with the p16 arms included).
- 1TEN and 1QYS need the ProteinMPNN-aligned exposure mask (MSE / missing-CA handling); `satisf_features.py`
  replicates `lam_gen.py`'s parser so the native exposure statistic uses the same definition as the designs.
