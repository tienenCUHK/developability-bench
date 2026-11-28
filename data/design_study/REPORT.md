# Benchmark design study — how to spend a fixed folding budget

Question: a benchmark has to be built under a budget of ESMFold refolds. Given *B* folds per arm, how should they
be split across backbones and designs per backbone, if the goal is (a) estimating a population effect and
(b) ranking arms?

Data: the measured 16-design scTM matrix, 31 backbones with full coverage of 10 arms.
Model: for backbone *i* and arm *a*, a cell mean has variance σ²_aᵢ/nᵢ; a contrast against ProteinMPNN has variance
(σ²_aᵢ + σ²_vᵢ)/nᵢ. Simulated 2,000 times per budget and strategy; "truth" is the full 16-design estimate.
Code: `design_study.py`. Raw table: `design_study.tsv`. Figure: `figs/fig4_design_study.png`.

## Strategies

| strategy | selection | allocation |
|---|---|---|
| `uniform_all` | all 31 | equal |
| `neyman_all` | all 31 | ∝ σᵢ (oracle σ) |
| `pilot_neyman` | all 31 | 2-design pilot estimates σᵢ, then ∝ σ̂ᵢ |
| `strat_two_stage` | 12 informative + 19 random | half budget to each stage |
| `strat_prop` | all 31, three spread strata | proportional |
| `top_k_spread` | the 12 most discriminating | equal |
| `random_k` | 12 at random | equal |
| `saturated_only` | the 13 least discriminating | equal |

## Result 1 — allocation is a free 2.4× efficiency gain

Folds per arm needed to reach a 95% CI half-width of 0.0074 (the paper's Holm-corrected MDE of 0.0147):

| strategy | folds per arm | vs uniform |
|---|---|---|
| **neyman_all** | **157** | **2.4× cheaper** |
| pilot_neyman | 212 | 1.8× cheaper |
| strat_two_stage | 283 | 1.3× cheaper |
| strat_prop | 372 | — |
| uniform_all | 373 | baseline |
| random_k / top_k_spread / saturated_only | not reached at 496 | — |

At B = 124 the Neyman design has a 34% narrower interval than uniform at the same cost, and it is unbiased: the
allocation uses the same estimator over the same backbone population, only the per-backbone sample sizes change.
The realistic version, where σᵢ must be estimated from a two-design pilot, keeps most of the gain (212 vs 373).

## Result 2 — bias is set by selection and does not shrink with budget

The HyperMPNN effect estimated from the 12 most discriminating backbones:

| B | 31 | 62 | 124 | 248 | 496 |
|---|---|---|---|---|---|
| bias | −0.111 | −0.111 | −0.111 | −0.112 | −0.111 |

It is flat. Adding designs to a biased backbone set makes the estimate *more precise and equally wrong*. The
saturated-only design is the mirror image: half-width 0.0014 (the tightest in the study) with bias +0.071 and rank
recovery 0.34. **Precision without discrimination is worthless.**

## Result 3 — the number of distinct backbones sets a hard floor

Random-12 never gets below a half-width of about 0.0245 no matter how many designs are added, because the finite
number of independent backbones caps the effective sample. `random_k` is unbiased, so its ranking keeps improving
with budget (0.49 → 0.65), but its intervals cannot reach the target at any affordable budget.

## Result 4 — discrimination and precision are orthogonal

| | low bias | high bias |
|---|---|---|
| **precise** | neyman_all, pilot_neyman | saturated_only (precise, wrong) |
| **imprecise** | uniform_all, random_k | top_k_spread (discriminating, biased) |

Ranking and estimation need different designs. A credible benchmark reports both: a ranking from a
discrimination-weighted subset, and an effect estimate from an unbiased, variance-allocated sample.

## Practical protocol

1. **Pilot**: 2 designs per (arm, backbone) on the full backbone set. This costs 2 × 31 = 62 folds per arm and is
   the only pilot needed.
2. **Estimate** the per-backbone contrast variance σ̂ᵢ from the pilot.
3. **Allocate** the remaining budget with nᵢ ∝ σ̂ᵢ, keeping every backbone in the design (so the estimand does not
   change).
4. **Report** the effect estimate with its interval over the full backbone population, and separately report a
   ranking from the informative subset, labelled as a ranking rather than an estimate.

This gives the same MDE as a uniform design at about 57% of the budget, or a 1.3× tighter interval at the same
budget.

## Caveats

- Truth is the full 16-design estimate, not an external ground truth; every statement is conditional on those
  numbers.
- The variance model is normal with per-cell variances estimated from 16 designs; designs beyond 16 per cell are
  extrapolated.
- One effect size (HyperMPNN's) is examined for bias and power; the ranking metric averages over all nine arms.
- Strata defined by effect spread did not help (`strat_prop` ≈ uniform). Only variance-based allocation helped,
  which is a useful negative result: stratifying by *effect size* is not the same as stratifying by *variance*.

## What this means for the paper

The current manuscript (9 pages, frozen) does not contain this analysis. It supports a new subsection arguing that
benchmark construction is an experimental-design problem with two separate objectives, and that the common practice
of adding more designs per backbone is the least efficient way to spend a folding budget. Integrating it needs a
page-budget decision: either replace part of §4.1b/§4.5, or keep this as a companion methods paper.
