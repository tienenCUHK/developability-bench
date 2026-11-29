# Satisfiability of a surface-apolar requirement

Data: `results/lam_sweep/designs_analyzed.tsv`, exposure-masked surface arm (`surf2/5/10/20`), 35 backbones x 4 lambdas x 16 designs. Quantities are computed on the 16-design cell mean of `surf_apolar`; per-cell sd is kept in `per_backbone.tsv` (mean within-cell sd: lambda=2: 0.0509, lambda=5: 0.0334, lambda=10: 0.0240, lambda=20: 0.0197).

Definitions: **modifiability** = mean surf(λ=2) − mean surf(λ=20); **floor** = min over λ of the 16-design cell mean (attained at λ=20 for all 35/35 backbones); **satisfiable at R** ⇔ floor ≤ R.

## Table 1 — satisfiability at three thresholds

| requirement R | cell-mean floor ≤ R (primary) | 95% bootstrap CI | any of 16 designs at λ=20 ≤ R | 95% bootstrap CI | any-arm floor ≤ R incl. global variant | mean fraction of λ=20 designs passing |
|---|---|---|---|---|---|---|
| 0.20 | **22/35** (62.9%) | [16, 27] | 29/35 | [24, 33] | 27/35 [22, 31] | 0.63 |
| 0.15 | **11/35** (31.4%) | [6, 17] | 17/35 | [11, 23] | 15/35 [9, 21] | 0.34 |
| 0.10 | **4/35** (11.4%) | [1, 8] | 7/35 | [3, 12] | 7/35 [3, 12] | 0.11 |

Confident calls (floor ± 1.96 SE of the 16-design mean, SE = sd/4):

| R | confidently satisfiable | ambiguous | confidently unsatisfiable |
|---|---|---|---|
| 0.20 | 19 | 5 | 11 |
| 0.15 | 7 | 8 | 20 |
| 0.10 | 4 | 1 | 30 |

## Distribution of the two per-backbone quantities

- modifiability: median 0.1822, mean 0.1900 [0.1704, 0.2106], range 0.0619 (2LZM) to 0.3838 (3PGK) → **6.2× spread**
- floor: median 0.1728, mean 0.1776 [0.1576, 0.1974], range 0.0404 (1BDD) to 0.3059 (1FKB)
- among the **15** arms of the lambda sweep (4) and the main run (11), the λ=20 exposure-masked arm attains the lowest 16-design cell mean for **35/35** backbones: the floor is not an artefact of weak guidance or of the arm chosen. Adding the global-penalty variant as a 16th option lowers the cell mean for **31/35** backbones (median gain 0.0157, max 0.0852), but that arm costs ΔscTM = −0.0325 [−0.0748, −0.0019] versus the masked arm (§4.3), so it buys satisfiability with foldability. With it admitted the any-arm floor has median 0.1634 and counts at 0.20/0.15/0.10 = [27, 15, 7].
- no arm anywhere in either dataset beats the λ=20 mask arm; the largest gain from any alternative arm is 0.0852.

> ⚠ The earlier preliminary pass reported 25/13/5 of 35. That number pooled **all rows with `lam == 20`, i.e. the `surf20` and the `surfglob20` arms together (2×16 designs per backbone)**. Filtering by arm (the correct definition of the λ sweep) yields the 22/11/4 in the table above; admitting the global-penalty variant as a separate mechanism yields 27/15/7. Both are reported; the primary row uses the pre-registered lambda sweep.
