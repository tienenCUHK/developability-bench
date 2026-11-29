# Structure-only prediction of the achievable floor

n = 35 backbones. Target: floor = min over lambda of the 16-design cell mean of `surf_apolar` (sd 0.0593). Features come from the native PDB only (`satisf_features.py`); no inverse-folding model is run. Ridge with fixed alpha = 10 on standardised features; predictions are analytic leave-one-out (closed-form hat matrix). Permutation test: 1000 shuffles of the target, same model and alpha.

## Table 3a — univariate structure correlations (BH-FDR)

| feature | r vs floor | p | q | rho vs floor | r vs modifiability | p | q |
|---|---|---|---|---|---|---|---|
| `median_burial` | +0.662 | 0.0000 | 0.0004 | +0.678 | +0.130 | 0.4562 | 0.6612 |
| `mean_burial_buried` | +0.630 | 0.0001 | 0.0005 | +0.706 | +0.161 | 0.3559 | 0.6612 |
| `native_apolar_frac` | +0.627 | 0.0001 | 0.0005 | +0.623 | +0.318 | 0.0623 | 0.4425 |
| `mean_burial` | +0.613 | 0.0001 | 0.0006 | +0.663 | +0.145 | 0.4047 | 0.6612 |
| `mean_nbr_apolar_buried` | +0.594 | 0.0002 | 0.0009 | +0.541 | +0.191 | 0.2717 | 0.6612 |
| `boundary_frac` | -0.564 | 0.0004 | 0.0018 | -0.549 | -0.039 | 0.8219 | 0.8548 |
| `mean_burial_exposed` | +0.556 | 0.0005 | 0.0019 | +0.569 | +0.112 | 0.5222 | 0.7145 |
| `mean_nbr_apolar_exposed` | +0.547 | 0.0007 | 0.0022 | +0.455 | +0.143 | 0.4116 | 0.6612 |
| `exposed_local_density` | +0.501 | 0.0022 | 0.0063 | +0.460 | +0.096 | 0.5849 | 0.7308 |
| `native_surf_apolar` | +0.450 | 0.0067 | 0.0174 | +0.428 | +0.419 | 0.0122 | 0.3163 |
| `contact_density` | -0.434 | 0.0092 | 0.0219 | -0.482 | -0.130 | 0.4577 | 0.6612 |
| `exposed_burial_sd` | +0.418 | 0.0124 | 0.0269 | +0.396 | +0.159 | 0.3611 | 0.6612 |
| `native_buried_apolar` | +0.413 | 0.0137 | 0.0274 | +0.416 | -0.076 | 0.6653 | 0.7454 |
| `asph` | -0.406 | 0.0155 | 0.0288 | -0.418 | +0.157 | 0.3679 | 0.6612 |
Confound check: the burial→floor relation is not just chain length. Partial r(median_burial, floor | length) = +0.63 (p = 5.2e-05); r(mean_burial_buried, floor | length) = +0.57 (p = 3.2e-04). Raw r(floor, length) = +0.36.

## Table 3b — leave-one-out prediction of the floor (ridge, alpha=10)

| model | k | LOO R² | MAE | RMSE | Pearson r | Spearman ρ | permutation p |
|---|---|---|---|---|---|---|---|
| **STRUCT6** — geometry only (length, burial, contact density, Rg, exposed fraction) | 6 | **+0.284** | 0.0378 | 0.0502 | +0.533 | +0.577 | 0.0030 |
| **STRUCT7** — STRUCT6 + native exposed-apolar fraction | 7 | **+0.292** | 0.0389 | 0.0499 | +0.541 | +0.536 | 0.0030 |
| **STRUCT9** — STRUCT6 + native apolar content + local hydrophobic environment | 9 | **+0.351** | 0.0386 | 0.0478 | +0.596 | +0.600 | 0.0010 |
| **ALL** — all features (reference) | 26 | +0.344 | 0.0376 | 0.0481 | +0.600 | +0.583 | — |

Univariate reference models (one feature, same LOO protocol): `mean_burial` R² +0.331 (p=0.0033); `native_surf_apolar` R² +0.158 (p=0.0066); `mean_burial_buried` R² +0.350 (p=0.0033).

Alpha sensitivity of the LOO R² (α = 0.1 → 1000):

| model | 0.1 | 0.3 | 1 | 3 | 10 | 30 | 100 | 300 | 1000 |
|---|---|---|---|---|---|---|---|---|---|
| STRUCT6 | +0.275 | +0.292 | +0.313 | +0.310 | +0.284 | +0.253 | +0.202 | +0.128 | +0.054 |
| STRUCT7 | +0.225 | +0.247 | +0.278 | +0.291 | +0.292 | +0.277 | +0.228 | +0.147 | +0.064 |
| STRUCT9 | +0.202 | +0.237 | +0.291 | +0.329 | +0.351 | +0.353 | +0.310 | +0.210 | +0.095 |
| ALL | -0.275 | -0.023 | +0.160 | +0.268 | +0.344 | +0.374 | +0.371 | +0.312 | +0.183 |

## Table 3c — satisfiability decisions from the structure-only prediction

AUC ranks backbones by predicted floor (higher = better separation of satisfiable vs not). `acc` is the natural rule `predicted floor <= R`; `majority` is the always-fail/always-pass baseline. Shortlist precision = fraction of the k most-satisfiable predictions that truly pass (k = measured number of passing backbones).

| model | R | LOO AUC | acc | majority baseline | sens | spec | shortlist precision |
|---|---|---|---|---|---|---|---|
| STRUCT6 | 0.20 | 0.738 | 0.657 | 0.629 | 0.86 | 0.31 | 0.77 |
| STRUCT6 | 0.15 | 0.833 | 0.829 | 0.686 | 0.64 | 0.92 | 0.64 |
| STRUCT6 | 0.10 | 0.984 | 0.886 | 0.886 | 0.00 | 1.00 | 0.75 |
| STRUCT7 | 0.20 | 0.717 | 0.600 | 0.629 | 0.77 | 0.31 | 0.73 |
| STRUCT7 | 0.15 | 0.807 | 0.743 | 0.686 | 0.45 | 0.88 | 0.64 |
| STRUCT7 | 0.10 | 0.992 | 0.886 | 0.886 | 0.00 | 1.00 | 0.75 |
| STRUCT9 | 0.20 | 0.752 | 0.743 | 0.629 | 0.91 | 0.46 | 0.82 |
| STRUCT9 | 0.15 | 0.822 | 0.771 | 0.686 | 0.55 | 0.88 | 0.55 |
| STRUCT9 | 0.10 | 0.968 | 0.914 | 0.886 | 0.25 | 1.00 | 0.75 |
| ALL | 0.20 | 0.710 | 0.714 | 0.629 | 0.82 | 0.54 | 0.77 |
| ALL | 0.15 | 0.886 | 0.829 | 0.686 | 0.64 | 0.92 | 0.64 |
| ALL | 0.10 | 0.992 | 0.914 | 0.886 | 0.25 | 1.00 | 0.75 |

## Table 3d — structure-only prediction vs the fold-based probe

| approach | refolds per backbone | MAE vs measured floor | R² |
|---|---|---|---|
| two-point linear probe | 32 | 0.1685 | -13.536 |
| two-point log-linear probe | 32 | 0.0453 | +0.179 |
| one-point probe (global slope) | 16 | 0.0446 | -0.087 |
| two-point log-linear, LOO-calibrated | 32 | 0.0231 | +0.746 |
| structure-only ridge STRUCT6 | 0 | 0.0378 | +0.284 |
| structure-only ridge STRUCT7 | 0 | 0.0389 | +0.292 |
| structure-only ridge STRUCT9 | 0 | 0.0386 | +0.351 |
| structure-only ridge ALL | 0 | 0.0376 | +0.344 |

## Standardised ridge coefficients (α=10, fitted on all backbones)

| feature | coefficient (STRUCT6) | coefficient (STRUCT9) |
|---|---|---|
| `n_ca` | -0.0058 | -0.0062 |
| `mean_burial` | +0.0224 | +0.0133 |
| `contact_density` | -0.0101 | -0.0079 |
| `rg` | -0.0049 | -0.0041 |
| `exposed_frac` | +0.0068 | +0.0073 |
| `mean_burial_exposed` | +0.0100 | +0.0087 |
| `native_surf_apolar` | — | +0.0013 |
| `native_apolar_frac` | — | +0.0117 |
| `mean_nbr_apolar_exposed` | — | +0.0106 |

## One-line answer

**Yes, partially.** Pure geometric features read off the native structure (length, burial, contact density, Rg, exposed fraction, burial of the exposed set) predict the achievable floor with leave-one-out R² = 0.28 (MAE 0.038, Spearman ρ = 0.58, permutation p = 0.0030); adding native chemistry raises it to 0.35. Ranking of satisfiable backbones reaches AUC 0.83 at R=0.15 and 0.74 at R=0.20, i.e. the structure can triage which backbones are worth a fold budget, but it cannot replace the sweep for a per-backbone guarantee.
