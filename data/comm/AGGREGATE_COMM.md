# Community-split replication of DevMPNN-Bench — results

Built by `comm_prepare.py` → `comm_gen.py` → `comm_fold.py` → `comm_analyze.py` → `comm_aggregate.py` from the published **ProteinInvBench** benchmark (NeurIPS 2023 Datasets & Benchmarks; Gao, Tan, Zhang, Chen & Li), release asset `data.tar.gz` (https://github.com/A4Bio/ProteinInvBench/releases/tag/dataset_release).

- **Primary community set**: CATH 4.2 **single-chain TEST split**, `data/cath4.2/test_split_sc.json` → **103 backbones** (canonical CATH 4.2 test split = 1,120 chains; `test_split_sc` is the published single-chain subset shipped with ProteinInvBench; lengths 46–299, median 110).
- **External blind check**: CASP15, `data/casp15/casp15.jsonl` → **45 domains** (lengths 48–661).
- **Arms**: `vanilla`, `soluble`, `hyper`, `g_surf10`, `mem_global`, `ligand` (phase 1: `vanilla`, `soluble`, `hyper`, `g_surf10`; phase 1b: the two released LigandMPNN-family models).
- **Protocol**: 8 designs per (arm, backbone), T=0.1, seed 0; ESMFold (`esmfold_v1`, 3 recycles) refold, scTM against the native chain-A CA.
- **Statistics**: identical to `results/p16/AGGREGATE_P16.md` — unit = backbone, paired bootstrap vs vanilla (B=10,000), 95% percentile CI, two-sided bootstrap p with add-one correction, Holm across the 5 comparison arms of each set.
- folds: 6336 community rows (10 files, 0 duplicate rows); designs analysed: 7088; reference folds: 5936.

## 1. Per-arm aggregate — primary community split (CATH 4.2 single-chain TEST)

| arm | n des | nT folded | scTM | surf | agg5 | charge | pI | recovery | diversity |
|---|---|---|---|---|---|---|---|---|---|
| vanilla | 824 | 102 | 0.6579 | 0.472 | 0.287 | +1.46 | 7.54 | 0.265 | 0.369 |
| soluble | 824 | 102 | 0.6540 | 0.351 | 0.169 | -3.59 | 6.31 | 0.265 | 0.365 |
| hyper | 824 | 102 | 0.5469 | 0.482 | 0.287 | +4.47 | 8.92 | 0.224 | 0.308 |
| g_surf10 | 824 | 102 | 0.6583 | 0.197 | 0.101 | +1.96 | 7.58 | 0.261 | 0.389 |
| mem_global | 816 | 102 | 0.6442 | 0.349 | 0.174 | +0.39 | 7.44 | 0.263 | 0.380 |
| ligand | 816 | 102 | 0.6641 | 0.424 | 0.225 | -5.25 | 5.75 | 0.268 | 0.347 |

## 2. Paired bootstrap vs vanilla — primary community split, scTM

| arm | d scTM | 95% CI | nT | p (raw) | p (Holm) |
|---|---|---|---|---|---|
| soluble | -0.0039 | [-0.0164, +0.0080] | 102 | 0.5232 | 1.0000 |
| hyper | -0.1111 | [-0.1344, -0.0885] | 102 | 0.0001 | 0.0005 |
| g_surf10 | +0.0004 | [-0.0090, +0.0103] | 102 | 0.9494 | 1.0000 |
| mem_global | -0.0137 | [-0.0246, -0.0031] | 102 | 0.0091 | 0.0364 |
| ligand | +0.0061 | [-0.0029, +0.0152] | 102 | 0.1917 | 0.5750 |

## 3. Paired bootstrap vs vanilla — primary community split, targeted properties (per-backbone means, absolute change)

| arm | d surface apolar [95% CI] | d aggregation 5-mer [95% CI] | d net charge [95% CI] | d pI [95% CI] |
|---|---|---|---|---|
| soluble | -0.121 [-0.153, -0.092] | -0.117 [-0.159, -0.082] | -5.05 [-6.31, -3.85] | -1.23 [-1.57, -0.90] |
| hyper | +0.010 [-0.017, +0.037] | +0.001 [-0.036, +0.035] | +3.01 [+1.46, +4.53] | +1.38 [+0.91, +1.85] |
| g_surf10 | -0.275 [-0.308, -0.245] | -0.185 [-0.223, -0.152] | +0.49 [-0.91, +2.02] | +0.04 [-0.22, +0.31] |
| mem_global | -0.123 [-0.154, -0.095] | -0.113 [-0.147, -0.083] | -1.01 [-2.40, +0.34] | -0.09 [-0.45, +0.26] |
| ligand | -0.048 [-0.071, -0.029] | -0.063 [-0.090, -0.038] | -6.65 [-7.84, -5.55] | -1.78 [-2.12, -1.44] |

## 4. Reference: the same arms on the self-chosen 35-backbone set (16 designs/cell)

| arm | n des | nT folded | scTM | surf | agg5 | charge | pI | recovery | diversity |
|---|---|---|---|---|---|---|---|---|---|
| vanilla | 560 | 35 | 0.8444 | 0.430 | 0.212 | +1.95 | 7.87 | 0.436 | 0.283 |
| soluble | 560 | 35 | 0.8457 | 0.378 | 0.168 | -1.57 | 6.64 | 0.425 | 0.283 |
| hyper | 560 | 35 | 0.7809 | 0.411 | 0.213 | +4.30 | 8.40 | 0.376 | 0.258 |
| g_surf10 | 528 | 33 | 0.8703 | 0.259 | 0.120 | +1.72 | 7.87 | 0.446 | 0.272 |
| mem_global | 528 | 33 | 0.8748 | 0.376 | 0.178 | +0.30 | 7.49 | 0.439 | 0.288 |
| ligand | 528 | 33 | 0.8717 | 0.397 | 0.176 | -1.00 | 6.64 | 0.443 | 0.263 |

Reference paired bootstrap vs vanilla (same definitions, computed from results/p16):

| arm | d scTM | 95% CI | nT | p (raw) | p (Holm) |
|---|---|---|---|---|---|
| soluble | +0.0013 | [-0.0120, +0.0166] | 35 | 0.8990 | 0.8990 |
| hyper | -0.0635 | [-0.1242, -0.0131] | 35 | 0.0059 | 0.0295 |
| g_surf10 | +0.0066 | [-0.0052, +0.0214] | 33 | 0.3433 | 0.6865 |
| mem_global | +0.0207 | [-0.0013, +0.0564] | 33 | 0.0987 | 0.3948 |
| ligand | +0.0176 | [-0.0031, +0.0520] | 33 | 0.1935 | 0.5804 |

## 5. Does the arm ranking survive? (self-chosen 35 backbones vs community split)

Rank 1 = best, over the 6 arms measured on both sets (`vanilla`, `soluble`, `hyper`, `g_surf10`, `mem_global`, `ligand`). scTM effect = paired d vs vanilla. Property rankings use achieved values in the beneficial direction (lower surf/agg5, higher recovery/diversity); `|charge shift|` ranks by leakage magnitude. Exact permutation p over the 6 ranks is reported with the number of permutations.

| metric | self-chosen ranking (35 bb) | community ranking (CATH sc) | Spearman | exact perm p | top arm same? |
|---|---|---|---|---|---|
| scTM mean | mem_global > ligand > g_surf10 > soluble > vanilla > hyper | ligand > g_surf10 > vanilla > soluble > mem_global > hyper | +0.37 | 0.497 (720 perms) | no |
| d scTM vs vanilla | mem_global > ligand > g_surf10 > soluble > vanilla > hyper | ligand > g_surf10 > vanilla > soluble > mem_global > hyper | +0.37 | 0.497 (720 perms) | no |
| surface apolar | g_surf10 > mem_global > soluble > ligand > hyper > vanilla | g_surf10 > mem_global > soluble > ligand > vanilla > hyper | +0.94 | 0.017 (720 perms) | YES |
| aggregation 5-mer | g_surf10 > soluble > ligand > mem_global > vanilla > hyper | g_surf10 > soluble > mem_global > ligand > vanilla > hyper | +0.94 | 0.017 (720 perms) | YES |
| recovery | g_surf10 > ligand > mem_global > vanilla > soluble > hyper | ligand > soluble > vanilla > mem_global > g_surf10 > hyper | +0.20 | 0.714 (720 perms) | no |
| diversity | mem_global > soluble > vanilla > g_surf10 > ligand > hyper | g_surf10 > mem_global > vanilla > soluble > ligand > hyper | +0.60 | 0.242 (720 perms) | no |
| |charge shift| | vanilla > g_surf10 > mem_global > hyper > ligand > soluble | vanilla > g_surf10 > mem_global > hyper > soluble > ligand | +0.94 | 0.017 (720 perms) | YES |

### Sign flips (paired effect vs vanilla, community vs self-chosen)

| arm | d scTM self-chosen | d scTM community | scTM sign | d surf self-chosen | d surf community | surf sign |
|---|---|---|---|---|---|---|
| soluble | +0.0013 | -0.0039 | FLIP | -0.052 | -0.121 | SAME |
| hyper | -0.0635 | -0.1111 | SAME | -0.019 | +0.010 | FLIP |
| g_surf10 | +0.0066 | +0.0004 | SAME | -0.171 | -0.275 | SAME |
| mem_global | +0.0207 | -0.0137 | FLIP | -0.054 | -0.123 | SAME |
| ligand | +0.0176 | +0.0061 | SAME | -0.033 | -0.048 | SAME |

**Flips: scTM sign flip: `soluble` (+0.0013 → -0.0039); surface-apolar sign flip: `hyper` (-0.019 → +0.010); scTM sign flip: `mem_global` (+0.0207 → -0.0137).**

### The paper's specific claims, re-checked on the community split

- HyperMPNN is the most negative-scTM arm — **HOLDS** — worst arm is `hyper` self-chosen (-0.0635) and `hyper` community (-0.1111); on the community split HyperMPNN's effect is larger and Holm-significant (Holm p = 0.0005).
- The guided `g_surf10` arm reaches the lowest surface-apolar fraction — **HOLDS** — best arm is `g_surf10` self-chosen (0.259 vs vanilla 0.430) and `g_surf10` community (0.197 vs vanilla 0.472).
- SolubleMPNN is the released model with the lowest aggregation-5-mer fraction — **HOLDS** — best released model is `soluble` self-chosen (0.168) and `soluble` community (0.169).

## 6. Saturation: backbones where every arm is at the scTM ceiling

Definition: a backbone is *saturated* at threshold t when the per-(arm,backbone) mean scTM is >= t for every selected arm, restricted to backbones where every selected arm folded. The task asks for t = 0.92 and comparison with the known 16/31 from the self-chosen set; the exact bookkeeping behind that figure is threshold-sensitive, so every threshold is reported.

| set | arms | threshold | saturated | n backbones with all selected arms |
|---|---|---|---|---|
| CATH sc (community) | 6 (all community arms) | >= 0.90 | **1/102** | 102 |
| CATH sc (community) | 6 (all community arms) | >= 0.91 | **1/102** | 102 |
| CATH sc (community) | 6 (all community arms) | >= 0.92 | **1/102** | 102 |
| CATH sc (community) | 4 (phase-1 four) | >= 0.90 | **1/102** | 102 |
| CATH sc (community) | 4 (phase-1 four) | >= 0.91 | **1/102** | 102 |
| CATH sc (community) | 4 (phase-1 four) | >= 0.92 | **1/102** | 102 |
| CASP15 (community) | 4 (all CASP arms) | >= 0.90 | **4/45** | 45 |
| CASP15 (community) | 4 (all CASP arms) | >= 0.91 | **4/45** | 45 |
| CASP15 (community) | 4 (all CASP arms) | >= 0.92 | **4/45** | 45 |
| 35 self-chosen | 4 (phase-1 four) | >= 0.90 | **16/33** | 33 |
| 35 self-chosen | 4 (phase-1 four) | >= 0.91 | **14/33** | 33 |
| 35 self-chosen | 4 (phase-1 four) | >= 0.92 | **10/33** | 33 |
| 35 self-chosen | 6 (same six) | >= 0.90 | **16/31** | 31 |
| 35 self-chosen | 6 (same six) | >= 0.91 | **14/31** | 31 |
| 35 self-chosen | 6 (same six) | >= 0.92 | **10/31** | 31 |
| 35 self-chosen | 10 (all ten) | >= 0.90 | **16/31** | 31 |
| 35 self-chosen | 10 (all ten) | >= 0.91 | **14/31** | 31 |
| 35 self-chosen | 10 (all ten) | >= 0.92 | **10/31** | 31 |

Reading the comparison honestly:
- Under the task's stated definition (threshold 0.92) the community split is **1/102** saturated (1.0% over all 6 community arms) and **1/102** on the phase-1 four-arm subset (1.0%); the self-chosen set gives **10/33** for the same four arms (30.3%) and **10/31** for all ten arms.
- The known figure **16/31** is reproduced exactly by the all-ten-arm definition at threshold **0.90** (16/31); at the literal 0.92 the self-chosen set has 10/31. The paper's '13/35 above 0.92' likewise matches threshold 0.91 (14/31 among the 31 common backbones, 13/35 counting all 35) rather than 0.92 (10/35). We therefore report the community fraction at all three thresholds.
- **The absolute ceiling fraction does not transfer, and the reason matters.** On the literal absolute scTM scale the community split is far LESS saturated than our 35 backbones (1/102 vs 10/33 at 0.92 for the same arms). That is not because the community benchmark discriminates better; §6b shows it is dominated by the oracle ceiling — ESMFold reproduces only 0.67 of the CATH native structures versus 0.89 of the self-chosen ones, so the absolute 0.92 level is unreachable on many community backbones no matter how good the design is. The fair comparison is the **normalised** ceiling test in §6b, where the saturation fraction is **42/102** for the community split against **23/31** for our six-arm set (>= 92% of each backbone's own native-refold scTM). The paper's saturation claim therefore transfers only when stated relative to the oracle ceiling — which is exactly the kind of correction the paper argues evaluation practice needs.

- Chain length vs vanilla scTM: community Spearman ρ = +0.41 (lengths 46–299, median 111); self-chosen ρ = +0.50 (median 91). The community split is dominated by short single domains, yet its absolute scTM is lower (0.658 vs 0.844); §6b shows this is the oracle ceiling, not a length effect. The discrimination-relevant part of either benchmark is its long tail.

## 6b. Oracle ceiling: native-sequence refold control

The same ESMFold protocol applied to each backbone's **own native sequence** (one fold per backbone) quantifies how much of the community-split gap is the oracle's inability to reproduce the experimental backbone rather than the designer's error.

| set | n | native-refold scTM mean | median | 5th pct | fraction < 0.8 |
|---|---|---|---|---|---|
| CATH sc (community) | 102 | 0.674 | 0.731 | 0.304 | 0.70 |
| CASP15 (community) | 45 | 0.645 | 0.779 | 0.066 | 0.53 |
| 35 self-chosen | 35 | 0.892 | 0.921 | 0.690 | 0.09 |

- Per backbone on the CATH sc set, native-refold scTM and vanilla design scTM correlate ρ = +0.86 (n = 102); the median design reaches 1.02× its own backbone's native ceiling. The community-split scTM level is therefore largely set by how well ESMFold reproduces the experimental structures at all, which is why absolute scTM is not comparable across backbone sets.

Because absolute scTM is not comparable across sets, the ceiling test should also be run **normalised by the native-refold value**: a backbone is saturated if every arm reaches >= 92% of its own native-refold scTM.

| set | arms | normalised threshold | saturated | n backbones |
|---|---|---|---|---|
| CATH sc (community) | 6 | >= 0.90 x native | **48/102** | 102 |
| CATH sc (community) | 6 | >= 0.92 x native | **42/102** | 102 |
| CASP15 (community) | 4 | >= 0.90 x native | **28/42** | 42 |
| CASP15 (community) | 4 | >= 0.92 x native | **25/42** | 42 |
| 35 self-chosen | 6 | >= 0.90 x native | **23/31** | 31 |
| 35 self-chosen | 6 | >= 0.92 x native | **23/31** | 31 |
| 35 self-chosen | 10 | >= 0.90 x native | **23/31** | 31 |
| 35 self-chosen | 10 | >= 0.92 x native | **22/31** | 31 |

## 7. Per-backbone tail of the paired scTM effect

| set | arm | nT | mean d | median d | median abs(d) | max abs(d) | max-abs backbone | #(d < -0.2) |
|---|---|---|---|---|---|---|---|---|
| CATH sc | soluble | 102 | -0.0039 | -0.0002 | 0.0140 | 0.2426 | 2ml5A | 4 |
| CATH sc | hyper | 102 | -0.1111 | -0.0800 | 0.0831 | 0.3846 | 1iloA | 24 |
| CATH sc | g_surf10 | 102 | +0.0004 | -0.0025 | 0.0214 | 0.2227 | 1kvzA | 0 |
| CATH sc | mem_global | 102 | -0.0137 | -0.0049 | 0.0194 | 0.2080 | 2jovA | 1 |
| CATH sc | ligand | 102 | +0.0061 | +0.0016 | 0.0157 | 0.1852 | 1kvzA | 0 |
| CASP15 | soluble | 45 | -0.0045 | -0.0089 | 0.0171 | 0.1628 | T1137s8-D1 | 0 |
| CASP15 | hyper | 45 | -0.0117 | -0.0078 | 0.0242 | 0.2569 | T1139-D1 | 1 |
| CASP15 | g_surf10 | 45 | -0.0021 | -0.0054 | 0.0219 | 0.1480 | T1121-D1 | 0 |
| 35 self-chosen | soluble | 35 | +0.0013 | -0.0012 | 0.0073 | 0.1491 | 2IGD | 0 |
| 35 self-chosen | hyper | 35 | -0.0635 | -0.0045 | 0.0079 | 0.6318 | 1TIT | 3 |
| 35 self-chosen | g_surf10 | 33 | +0.0066 | +0.0006 | 0.0060 | 0.1790 | 2IGD | 0 |
| 35 self-chosen | mem_global | 33 | +0.0207 | -0.0012 | 0.0030 | 0.4936 | 1TEN | 0 |
| 35 self-chosen | ligand | 33 | +0.0176 | +0.0019 | 0.0066 | 0.4974 | 1TEN | 0 |

- HyperMPNN collapse (d < -0.2) is **bimodal on both sets**: self-chosen 3/35 (1SRL -0.55, 1TIT -0.63, 3PGK -0.59); community 24/102 (1fafA -0.28, 1g7eA -0.23, 1gyzA -0.28, 1iloA -0.38, 1iurA -0.28, 1kvzA -0.23, 1v9vA -0.34, 1wpiA -0.22, 1yuaA -0.33, 2a4hA -0.38, 2dkwA -0.26, 2fxtA -0.26, 2i7kA -0.22, 2if1A -0.26, 2jovA -0.30, 2juaA -0.32, 2krxA -0.38, 2kx2A -0.28, 2ljkA -0.37, 2lusA -0.21, 2lyxA -0.27, 2m7oA -0.22, 2ml5A -0.33, 2yuaA -0.28). The mean-vs-median discrepancy the paper reports is therefore a property of the model, not of our backbone choice.

## 8. External blind check — CASP15 community targets

CASP15 has only 45 domains with folds (small-n: no Holm-significant claim is expected). It is reported as an out-of-distribution check, not as a second powered benchmark.

| arm | n des | nT folded | scTM | surf | agg5 | charge | pI | recovery | diversity |
|---|---|---|---|---|---|---|---|---|---|
| vanilla | 360 | 45 | 0.6506 | 0.556 | 0.391 | +4.98 | 8.56 | 0.371 | 0.300 |
| soluble | 360 | 45 | 0.6461 | 0.398 | 0.218 | -1.92 | 6.73 | 0.353 | 0.335 |
| hyper | 360 | 45 | 0.6389 | 0.456 | 0.273 | +8.25 | 9.04 | 0.353 | 0.281 |
| g_surf10 | 360 | 45 | 0.6484 | 0.278 | 0.184 | +9.41 | 8.47 | 0.354 | 0.345 |

| arm | d scTM | 95% CI | nT | p (raw) | p (Holm) |
|---|---|---|---|---|---|
| soluble | -0.0045 | [-0.0185, +0.0090] | 45 | 0.5044 | 1.0000 |
| hyper | -0.0117 | [-0.0303, +0.0056] | 45 | 0.1829 | 0.5486 |
| g_surf10 | -0.0021 | [-0.0159, +0.0122] | 45 | 0.7406 | 1.0000 |

| metric | self-chosen ranking (35 bb) | CASP15 ranking | Spearman |
|---|---|---|---|
| scTM mean | g_surf10 > soluble > vanilla > hyper | vanilla > g_surf10 > soluble > hyper | +0.40 |
| d scTM vs vanilla | g_surf10 > soluble > vanilla > hyper | vanilla > g_surf10 > soluble > hyper | +0.40 |
| surface apolar | g_surf10 > soluble > hyper > vanilla | g_surf10 > soluble > hyper > vanilla | +1.00 |
| aggregation 5-mer | g_surf10 > soluble > vanilla > hyper | g_surf10 > soluble > hyper > vanilla | +0.80 |
| recovery | g_surf10 > vanilla > soluble > hyper | vanilla > g_surf10 > soluble > hyper | +0.80 |
| diversity | soluble > vanilla > g_surf10 > hyper | g_surf10 > soluble > vanilla > hyper | +0.40 |
| |charge shift| | vanilla > g_surf10 > hyper > soluble | vanilla > hyper > g_surf10 > soluble | +0.80 |

## 9. Coverage and failures

- `vanilla`: CATH 102/103, CASP15 45/45; CATH missing: 1hp8A
- `soluble`: CATH 102/103, CASP15 45/45; CATH missing: 1hp8A
- `hyper`: CATH 102/103, CASP15 45/45; CATH missing: 1hp8A
- `g_surf10`: CATH 102/103, CASP15 45/45; CATH missing: 1hp8A
- `mem_global`: CATH 102/103, CASP15 0/45; CATH missing: 1hp8A; CASP15 missing: T1104-D1, T1106s1-D1, T1106s2-D1, T1109-D1, T1119-D1, T1120-D1, T1120-D2, T1121-D1, T1121-D2, T1123-D1 ... (+35 more)
- `ligand`: CATH 102/103, CASP15 0/45; CATH missing: 1hp8A; CASP15 missing: T1104-D1, T1106s1-D1, T1106s2-D1, T1109-D1, T1119-D1, T1120-D1, T1120-D2, T1121-D1, T1121-D2, T1123-D1 ... (+35 more)
- The CASP15 external check was deliberately restricted to the four phase-1 arms; `mem_global` / `ligand` were folded on the CATH primary set only (the primary surface the paper's ranking is about). `1hp8A` is unmeasurable for every arm: ESMFold returns non-finite coordinates for its designs AND for its native sequence, so no scTM can be defined (recorded as a sentinel, excluded from all means).
- design cells with >=1 design: 886; missing/failed cells: 2 (mem_global/1hp8A, ligand/1hp8A)
- duplicate fold rows dropped: 0; fold failures (scTM < 0 sentinel, excluded): 32; fold files: scTM_g0.tsv, scTM_g1.tsv, scTM_g2.tsv, scTM_g3.tsv, scTM_gx0.tsv, scTM_gx1.tsv, scTM_gx2.tsv, scTM_gx3.tsv, scTM_native_n2.tsv, scTM_native_n3.tsv

## 10. Verdict — do the paper's conclusions transfer to the community split?

On the published CATH 4.2 single-chain test split (103 backbones, 8 designs/arm, same fold protocol), the **scTM-effect ranking of the 5 comparison arms is ligand > g_surf10 > soluble > mem_global > hyper**; on the self-chosen 35 backbones the same arms rank **mem_global > ligand > g_surf10 > soluble > hyper** (Spearman +0.40 over 5 arms; exact permutation p = 0.517). The qualitative picture is reproduced: the closed-form guidance arm is the only arm that moves the targeted property strongly (surface apolar 0.197 vs vanilla 0.472 community; 0.259 vs 0.430 self-chosen) at no detectable scTM cost, HyperMPNN remains the only arm with a materially negative scTM effect, and a substantial fraction of backbones sits at its own oracle ceiling (42/102 at >= 92% of native refold). What does **not** transfer exactly is the absolute arm ordering and the effect sizes (e.g. `mem_global` +0.0207 → -0.0137; `ligand` +0.0176 → +0.0061 scTM vs vanilla). Two claims need qualification on a community split. (i) The **absolute saturation fraction does not transfer** (1/102 community vs 10/33 self-chosen at 0.92), because the oracle ceiling differs: native-sequence refolds reach 0.674 scTM on CATH but 0.892 on our set, and designs reach 1.02x their backbone's own native ceiling. (ii) **Relative to that ceiling the saturation phenomenon is reproduced in kind** (42/102 = 41% of community backbones vs 23/31 = 74% of self-chosen backbones saturated at >= 92% of their own native refold); the community benchmark is still less saturated, so the saturation claim is real in kind but its magnitude is backbone-set-dependent. The defensible claim for the paper is that the **findings replicate qualitatively on a split we did not choose, with the saturation statement rephrased relative to the oracle ceiling**, while a precise leadership ordering among the near-tied arms is not supported by either split.

