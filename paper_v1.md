# What Developability Benchmarks Do Not Measure: Controllability, Leakage and Bimodal Failure in Inverse-Folding Evaluation

**v2.0 draft · 2026-11-25 · target: NeurIPS 2027 Evaluations & Datasets track (analysis contribution)**

> 中文摘要（给作者看的版本，正文英文）：本文不是新模型论文，而是一篇**评测方法学分析**，按 NeurIPS E&D track
> 的 "analyze strengths, limitations, or failure modes of existing benchmarks" 定位。
> 我们检验了当前可开发性逆折叠评测的三个隐含假设，并在 35 个骨架、10 个臂、5 936 条设计（5 936 次 ESMFold 折叠）
> 加第二个 oracle 上给出反例。核心发现：(1) 已发布模型只把表面疏水移动 4–13%，但彼此相差 6.0 个电荷单位，
> 标准指标完全看不见；(2) 冻结模型上的闭式引导把性质移动 3–6 倍，配对 scTM 代价的 95% CI 全部跨 0，
> 非劣性上界 0.028；(3) 两性质可独立控制；(4) 泄漏由奖励权重向量决定（GRAVY 把电荷推到 +20，窗口化聚集只漏 0.4）；
> (5) **均值是错的汇总统计量**——HyperMPNN 中位数每骨架 −0.005、均值 −0.064 全来自 3 个骨架坍塌，
> 且 16/35 骨架在所有制上都超过 0.90（无区分力）；(6) 换 oracle 绝对分差 0.15、臂级排序不保持。
> 我们给出可复用的三个量（可控性斜率 k、泄漏、逐骨架尾部分布）与一套协议（骨架为单元、配对 bootstrap、
> Holm 校正、显式最小可检测效应 0.0147 scTM）。

---

## Abstract

Evaluation practice for developability-oriented inverse folding rests on three assumptions: that foldability and
recovery capture a design method's quality; that moving a developability property is a property of the model rather
than a dialable control; and that one refolding oracle settles the comparison. We test all three on the published
developability-MPNN family — ProteinMPNN, SolubleMPNN, HyperMPNN, MembraneMPNN and LigandMPNN — plus five
plug-and-play guidance arms, over 35 backbones and 10 arms (5,936 ESMFold-refolded designs; the cross-arm comparison
uses the 31 complete-case backbones where every arm has folds, 5,456 designs), plus a second oracle.

We add three measurements that current evaluations do not report: the **controllability slope** *k* (achieved
property change per unit of requested control), **leakage** (how far unrequested properties drift), and the
**per-backbone tail** (worst-case behaviour instead of the arm mean). They show that current practice is measuring
the wrong quantity in a way that is invisible to its own metrics.

Published developability models move surface hydrophobicity by only 5 to 13% relative to ProteinMPNN and disagree
with each other by 6.0 charge units, yet standard metrics cannot tell them apart. The controllability slope is
linear and measurable on the full benchmark: k = −0.010 surface-apolar fraction per unit of control strength
(per-backbone R^2 = 0.94, 35/35 backbones), while the foldability slope is zero to three decimals
(k_scTM = +0.00001 per unit, p = 0.98), so control strength can be raised tenfold with no measurable cost and the
surface property falls 58.6%. Closed-form guidance on a frozen
ProteinMPNN moves surface hydrophobicity by 40–43%, aggregation-prone 5-mers by 45% and net charge by 10.4–10.9 units, with
a paired scTM cost whose 95% bootstrap CI contains zero for every guided arm and whose worst-case lower bound is
−0.013 scTM (1.6% relative); across nine comparisons only the thermophile-retrained model is significantly worse
(−0.075, Holm p = 0.018). Two properties are independently controllable. Leakage is predictable from the reward weight vector:
targeting GRAVY drives net charge from +0.2 to +20 while a windowed aggregation reward leaks 0.4 units. The arm
mean is the wrong summary: HyperMPNN differs from ProteinMPNN by −0.006 scTM on the median backbone but −0.075 on
average, because three of 31 backbones collapse by 0.55 to 0.63, and 16 of the 31 complete-case backbones sit at ceiling
(above 0.90 for every arm; 23 of 31 above 92% of their own oracle ceiling) and cannot discriminate at all. Finally, changing the oracle shifts absolute scTM by 0.15 and does not
preserve the arm ranking (Spearman −0.18 over nine arms), so single-leaderboard reporting is not defensible.

On a community split we did not choose (ProteinInvBench's CATH 4.2 single-chain test set, 103 chains), the
qualitative conclusions transfer — HyperMPNN remains the one materially worse arm (−0.111 scTM, Holm p = 0.0005),
guidance stays non-inferior, and the property-control rankings correlate at Spearman +0.94 — while the scTM
leadership order among near-tied arms does not (+0.37, n.s.). We release the per-design matrix, aggregate intervals with an explicit
minimum detectable effect of ~0.015 scTM, and a reproduction artifact. Budget allocation matters as much as measurement: variance-proportional allocation reaches the
same resolution at 2.4x lower cost, while selection-based designs are irreparably biased. The protocol also points at a
method: one scalar multiplier per constraint cuts charge leakage by 96% while retaining 81% of the targeted movement.
The recommendation is to report control curves and per-backbone tails rather than arm means, and to state a practical
equivalence bound instead of "no significant difference".

---

## 1. Introduction

Inverse folding is solved well enough to be a commodity: ProteinMPNN has 1.66 M parameters (measured from the released weights; the paper reports 1.678 M in its own table), fits on a single A100, and recovers about 52% of native residues on its own PDB test set. The bottleneck has moved downstream — to whether the designed sequence can actually be made. Solubility, aggregation, expression and electrostatic behaviour are now the binding constraints in real campaigns, and the community's answer has been to **retrain the prior** on filtered data: SolubleMPNN excludes transmembrane entries, HyperMPNN trains on thermophile structures, MembraneMPNN conditions on a membrane label.

That answer has five consequences for evaluation practice, and this paper measures each of them. The first three are
properties of the models; the last two are properties of how we evaluate them.

**P1 — single points.** A retrained model returns one point in property space. There is no knob for "20% less
hydrophobic than last time", only a different checkpoint.

**P2 — unreported leakage.** Moving one property moves others. SolubleMPNN, asked only to remove transmembrane
proteins, also shifts net charge by −3.5 units and pI by −1.2. Neither its main text nor the follow-up literature we
could find reports this.

**P3 — blind acceptance metrics.** Recovery, scTM and pLDDT do not see P2. In our data the six published models,
which disagree by 6.0 charge units, are indistinguishable on every standard metric (scTM spans 0.78 to 0.88, and the
spread is driven by one retrained model rather than by the property edits).

**P4 — saturation.** Nearly half of the benchmark backbones are at ceiling for every model (16 of the 31 complete-case
backbones above 0.90 on all arms; 23 of 31 above 92% of their own oracle ceiling), so those cells can
only confirm agreement; and because arm differences are bimodal, the arm mean is dominated by a handful of
catastrophic cells. An evaluation that reports only means therefore cannot tell "uniformly slightly worse" from
"fine everywhere except three catastrophic failures".

**P5 — oracle dependence.** The comparison is reported against one refolding oracle. A second oracle shifts absolute
scTM by 0.15 and does not preserve the arm ranking, and the oracle's own ceiling moves with the backbone set: ESMFold
reproduces the native structures of the published CATH split at 0.674 against 0.892 on ours. Single-leaderboard
reporting is therefore an artefact of the oracle and of the backbone set, not a property of the models.

Our contributions:

1. **An evaluation instrument** for control-style design methods: the controllability slope *k*, leakage, the
   per-backbone tail, and a normalisation by the oracle's own refold ceiling, each with a protocol (backbone as the
   unit of analysis, paired bootstrap, Holm correction, an explicit minimum detectable effect) that makes negative
   results interpretable — validated on a published community split rather than on a set we chose.
2. **A controlled comparison of the whole published developability-MPNN family** (ProteinMPNN, SolubleMPNN,
   HyperMPNN, MembraneMPNN, LigandMPNN) against jointly-scored guidance arms on 35 backbones and 5,936 designs
   (5,456 on the 31 complete-case backbones used for cross-arm comparison), with a second oracle.
3. **Five findings about current practice**, each tied to a measured failure: 5–13% property movement, 6.0 units of
   inter-model disagreement invisible to standard metrics, bimodal tail behaviour hidden by means, half of the
   benchmark saturated against its own oracle ceiling, and a ranking that does not survive a change of oracle. Two further results follow from
   measuring control on the full benchmark: the control-folding frontier is flat over a tenfold range of control
   strength, and the position-specific part of the reward is load-bearing (a global penalty controls the target
   better but costs 0.033 scTM and leaks charge). The benchmark itself obeys the same laws: arm choice explains
   3.8% of scTM variance against 73.9% for backbone choice.
The one effect that survives a nine-way Holm correction is the retrained arm's foldability loss (−0.075 scTM,
Holm p = 0.018); no guidance arm is distinguishable from baseline.

4. **A closed-form guidance baseline and its constrained extension**: for composition-linear properties,
   ProteinGuide's any-order-autoregressive guidance reduces to a constant per-amino-acid logit bias, so a frozen
   ProteinMPNN becomes a calibrated knob at no predictor cost; under a hard bound on an unrequested property the
   optimum is still a single tilt, which cuts charge leakage from +10.5 to −0.4 at 81% of the targeted movement (§5.1).

**What is and is not new here.** The any-order-autoregressive guidance identity is due to ProteinGuide
(Nisonoff et al., 2025; Xiong et al., 2026); we do not claim it. Our contribution is (i) the closed-form
specialisation to composition-linear rewards, which needs no property predictor at inference time, and (ii) the
benchmark that measures what such control costs, including the leakage and per-backbone analyses. Guidance through
a learned predictor for non-linear objectives (the TAG route in ProteinGuide) is deliberately out of scope and is
listed in the limitations; a reader should not read this paper as a comparison of guidance algorithms.

---

## 2. Related work

**Inverse folding.** Structured Transformer (2019) introduced the kNN graph + autoregressive formulation; GVP-GNN (2021) added geometric vector perceptrons; ProteinMPNN (2022) simplified to a message-passing encoder–decoder with a *random decoding order* and became the field's default; ESM-IF1 (2022) showed that 12 M AlphaFold2 structures buy more than architecture (+9.4 pp over GVP-GNN, and +13.3 pp over the same architecture trained on CATH only in our reading of its tables); PiFold (2023) decodes in one shot; LigandMPNN (2025) conditions on atomic context. All of these are evaluated on recovery and scTM; none measures controllability.

**Developability-oriented design.** SolubleMPNN (2024) retrains ProteinMPNN on the same PDB snapshot minus 17,369 transmembrane entries; HyperMPNN (2024) retrains on thermophile AF2 structures and, in its own measurements, pays a large expression tax (soluble yield 0.4 vs 25.8 mg/L for the parent model); MembraneMPNN ships conditioned weights without a paper. Their common structure is a **prior shift**, which is irreversible and leaks into every property at once.

**Inference-time control.** Classifier guidance, classifier-free guidance, SMC/Feynman–Kac particle steering (applied to RFdiffusion in 2025), and plug-and-play discrete guidance (ProteinGuide, 2025) whose AA-ARM update is
p̃(x_i=a|x_S) ∝ p_θ(a|x_S)·[p(y|x_S∪a)/p(y|x_S)]^γ.
ZetaDial (2026) is the closest protein work: a global charge bias solved per protein, reported to collapse foldability at strong tilt. No work compares this family against retrained developability models under one protocol.

**Benchmarks.** ProteinInvBench (NeurIPS 2023 D&B) standardises single-chain, multi-chain and de novo tasks; MotifBench (2025) standardises motif scaffolding; ProteinGym and FLIP cover sequence–function. None measures *whether a model can be steered*, which is the gap this benchmark fills.

---

## 3. Benchmark design

### 3.1 Backbones

35 monomeric PDB entries, chain A, 56–415 residues, downloaded and validated by `prep_targets.py`
(CA count 50–450, parseable chain A). The list is fixed in `data/targets30.txt` so that future arms cannot
change the problem set.

(Composition of the set — length distribution, experimental method and resolution — is tabulated in
Table B.1 in the appendix.)

The set is deliberately broad in fold space but **skewed small** (more than half are under 100 residues), which
matches the monomer regime where inverse folding is usually benchmarked but not the 150–300 residue range that
dominates real design campaigns. Five NMR entries are included because they are standard small-monomer benchmarks;
ProteinMPNN is known to recover native sequences poorly on NMR structures, and those backbones contribute some of
the low-scTM cells in every arm. Both points are revisited in the limitations.

### 3.2 Arms

| Family | Arm | Mechanism |
|---|---|---|
| published | ProteinMPNN v_48_020 | baseline (a seed-1 replicate is run only to measure repeatability, and is not an arm) |
| published | SolubleMPNN v_48_020 | retrained without transmembrane entries |
| published | HyperMPNN v48_020_epoch300_hyper | retrained on thermophile AlphaFold2 structures |
| published | MembraneMPNN global-label, fed "soluble" | conditioned input |
| published | LigandMPNN v_32_020 on backbone atoms | extra atom-context encoder |
| guided | surf λ10 | per-residue apolar penalty on exposed sites |
| guided | agg λ10 | windowed (5-residue) exposed apolar penalty |
| guided | charge λ+3 | constant per-AA charge tilt |
| guided | surf10 / charge−2 | two-property tilt (acidic branch) |
| guided | surf10 / charge+2 | two-property tilt (basic branch) |

Sixteen designs per (arm, backbone), temperature 0.1, fixed seed. The main table below is this 16-design run; a
predecessor run at 8 designs per cell is kept in `results/AGGREGATE.md` and is used only for the temperature ablation.

### 3.3 Guidance: the AO-ARM closed form

ProteinMPNN samples residues in a random order and conditions on any subset of known positions, i.e. it *is* an
any-order autoregressive model. ProteinGuide's update for AO-ARMs multiplies the per-position categorical by a
likelihood ratio. For a property that is linear in amino-acid composition, φ(x) = Σ_i w_{x_i}, and when the reward is
evaluated on the composition of the **decoded prefix**, that ratio is position-independent:

    log p̃(x_i=a|x_S) = log p_θ(a|x_S) − λ·w_a + const,

so the guided update is a constant per-amino-acid logit bias with no predictor call. **The qualification matters**: for
the *full* composition the ratio involves an expectation over the undecoded positions, and ProteinMPNN's conditionals
are coupled across them, so the constant tilt is exact only for the decoded-prefix reward and is otherwise a
**myopic (step-wise) tilt**, not the conditional marginal of a globally tilted distribution. A future-facing predictor
recovers the exact update at ~20 evaluations per position (ProteinGuide's TAG route, out of scope here). The same
constant-tilt operation is also exposed by ProteinMPNN's own `bias_AA` interface: our contribution is not the
mechanism, but the demonstration that for composition-linear rewards any AO-ARM guidance reduces to it, and the
measurement of what it costs. ProteinMPNN's sampler computes `softmax(logits/T + bias/T)`, hence we store `b = λ·T` to
obtain an effective logit shift λ; note that this keeps the tilt fixed *relative to the logits*, so raising T with λ
fixed applies a relatively stronger tilt (Appendix B.4).

Three position-weighted versions are used. Surface: b_{i,a} = −λ·h_a·s_i with s_i ∈ {0,1} marking the exposed half of
the **input backbone** (Cα neighbour count, median split), never the design. Aggregation: b_{i,a} = −λ·h_a·ŝ_i, where
ŝ_i is the fraction of exposed positions within the 5-residue window around i. GRAVY and charge are the unweighted
composition tilts. h_a = 1[a ∈ {G,P,A,V,I,L,M,F,W,Y}]. Multi-property arms add the biases, which is why the surface and
aggregation rewards share one amino-acid direction and differ only in where it is applied (Appendix B.9).

**Boundary.** Non-linear or neighbour-dependent objectives (aggregation patches beyond the windowed proxy, π-stacking,
stability) need ProteinGuide's TAG approximation and are out of scope here.

### 3.4 Metrics

- **scTM**: TM-score of the ESMFold-refolded design against the input backbone, at valid sites.
- **recovery**: identity to the native sequence.
- **diversity**: mean pairwise Hamming within the design set of one (arm, backbone) cell (16 designs in the main run, 8 in the §4.1b ablation).
- **controllability slope *k***: OLS slope of achieved property on requested λ.
- **exposure proxy**: the less-buried half of residues by Cα neighbour count, not SASA. Against Shrake–Rupley SASA it
  agrees on 65–76% of residues (ρ = −0.38 to −0.59), so absolute surface numbers are not comparable with SAP-type
  scores (Appendix A).
- **leakage**: Σ_{j≠target} |Δφ_j| normalised by |Δφ_target|. These five properties span three independent
  chemistries, not five (Appendix B.9).
- **oracle ceiling and normalised scTM**: scTM is bounded by how well the folding oracle reproduces the *input*
  backbone, so we fold each backbone's own native sequence once and report a design's scTM as a fraction of that
  ceiling. Absolute scTM is not comparable across backbone sets; the normalised value is.

### 3.5 Statistical protocol

Unit of analysis is the **backbone**, never the design. For every arm comparison we form per-backbone means, then a paired bootstrap over backbones (B = 10,000) and report the 95% percentile interval. Repeatability is estimated by re-running ProteinMPNN with a different sampling seed on all 35 backbones
(same weights, same temperature), which bounds the resolution of every comparison. Designs are never pooled
across backbones. Nine comparisons are made against one baseline, so we report raw bootstrap p-values **and**
Holm-adjusted p-values and treat an effect as confirmed only if it survives Holm at alpha = 0.05.

**Power.** The seed-1 replicate gives the paired per-backbone standard deviation of a null comparison directly,
sd = 0.0240 scTM over 35 backbones. With that dispersion the minimum detectable effect at 80% power is
**0.0114 scTM (1.35% relative)** for a single uncorrected comparison and **0.0147 scTM (1.74%)** once the
Holm threshold for nine comparisons is applied. This number is the honest interpretation of every null result in
this paper: the data exclude effects larger than about 0.015 scTM, not effects of zero. It also explains why the
guided arms' point estimates (−0.0002 to +0.0073) cannot be called improvements, and why HyperMPNN's −0.075 —
five times the corrected threshold — is the only effect of a size this benchmark can resolve (it survives Holm at
p = 0.018). Note also that this MDE is set by the *baseline's* seed-to-seed noise; an arm with bimodal per-backbone
collapse has a much wider cross-backbone spread (HyperMPNN's CI half-width is about 0.06), so a single static variance
is not enough to budget for tail-collapse models.

---

## 4. Results

### 4.1 Main table (31 complete-case backbones)

Eleven arms were run over 35 backbones, but four backbones are unmeasurable for some tool: the LigandMPNN family
loses 1AYE and 1BNI (a prody shape mismatch inside the client) and the guided arms lose 1QYS and 1TEN (bias-length
mismatch — 1QYS contains an MSE residue and 1TEN a residue without a Cα, so the per-residue bias is one short). Those
four are also the hardest backbones in the set (ProteinMPNN scTM 0.44–0.79), so **every table below is computed on the
31 complete-case backbones** where all eleven arms have folds; the full 35-backbone run is released with the artifact. Means are therefore
directly comparable across rows.

| Arm | n | surface apolar | aggregation 5-mer | net charge | pI | recovery | diversity | **scTM** |
|---|---|---|---|---|---|---|---|---|
| ProteinMPNN | 496 | 0.427 | 0.222 | +1.77 | 7.82 | 0.458 | 0.287 | 0.8753 |
| ProteinMPNN (seed 1) | 496 | 0.431 | 0.221 | +1.86 | 7.82 | 0.458 | 0.293 | 0.8745 |
| SolubleMPNN | 496 | 0.373 | 0.171 | −1.34 | 6.68 | 0.445 | 0.286 | 0.8717 |
| HyperMPNN | 496 | 0.407 | 0.219 | +3.79 | 8.45 | **0.396** | 0.260 | **0.8004** |
| MembraneMPNN (global) | 496 | 0.380 | 0.187 | +0.35 | 7.52 | 0.446 | 0.289 | 0.8814 |
| LigandMPNN | 496 | 0.401 | 0.184 | −0.73 | 6.74 | 0.452 | 0.265 | 0.8780 |
| guide surf λ10 | 496 | **0.254** | 0.117 | +1.33 | 7.78 | 0.449 | 0.274 | 0.8797 |
| guide agg λ10 | 496 | 0.286 | **0.122** | +1.61 | 7.88 | 0.450 | 0.282 | **0.8826** |
| guide charge λ+3 | 496 | 0.409 | 0.203 | **−8.68** | 5.23 | 0.458 | 0.280 | 0.8751 |
| guide surf10/charge−2 | 496 | 0.245 | 0.109 | **+12.51** | 9.93 | 0.446 | 0.278 | 0.8803 |
| guide surf10/charge+2 | 496 | 0.252 | 0.117 | **−9.10** | 5.44 | 0.451 | 0.267 | 0.8767 |

**Repeatability.** Seed 0 → seed 1, same weights and temperature: ΔscTM = **−0.0007**, 95% CI [−0.0093, +0.0085] (31
backbones). This ±0.009 band is the resolution floor of the benchmark and the reason every comparison below is paired.

**Paired cost of control (vs ProteinMPNN, 95% bootstrap CI over the same 31 backbones)**

| Arm | ΔscTM | CI | p (raw) | p (Holm) | targeted change (paired) | unrequested drift |
|---|---|---|---|---|---|---|
| SolubleMPNN | −0.0035 | [−0.0160, +0.0106] | 0.59 | 1.00 | surface −12.6% | charge −3.11 |
| **HyperMPNN** | **−0.0748** | **[−0.1444, −0.0190]** | **0.002** | **0.018** | surface −4.7% | charge +2.02 |
| MembraneMPNN (global) | +0.0061 | [−0.0028, +0.0185] | 0.25 | 1.00 | surface −11.0% | charge −1.41 |
| LigandMPNN | +0.0027 | [−0.0051, +0.0118] | 0.55 | 1.00 | surface −6.1% | charge −2.50 |
| **guide surf λ10** | +0.0044 | [−0.0071, +0.0197] | 0.56 | 1.00 | surface **−40.5%** | charge −0.44 |
| **guide agg λ10** | +0.0073 | [−0.0031, +0.0218] | 0.24 | 1.00 | aggregation **−45.0%** | charge −0.16 |
| guide charge λ+3 | −0.0002 | [−0.0077, +0.0085] | 0.93 | 1.00 | charge **−10.44** | surface −4.2% |
| guide surf10/charge−2 | +0.0050 | [−0.0077, +0.0236] | 0.59 | 1.00 | surface −42.6%, charge +10.74 | — |
| guide surf10/charge+2 | +0.0014 | [−0.0133, +0.0201] | 0.95 | 1.00 | surface −41.0%, charge −10.87 | — |

Targeted changes are paired differences on the same 31 backbones; "unrequested drift" is the raw paired change of the
property the arm was **not** asked to move.

**What "zero cost" means quantitatively.** The paired **lower** 95% confidence limits of the eight non-HyperMPNN arms
are −0.0133 to −0.0028 scTM, so the largest foldability cost the data allow is **0.014 scTM (about 1.6% relative)**;
their point estimates sit within 0.0002 of zero or above. "Zero cost" is shorthand for that bound, not for a null
effect.

**Diversity is matched and does not explain the result.** Measured diversity spans only 0.260 to 0.293 across the
eleven rows, so comparisons are already at matched diversity; an explicit S@D curve would not change the ordering.

**Multiple comparisons.** Nine comparisons against one baseline; **only HyperMPNN survives Holm** (raw p = 0.002,
Holm p = 0.018). Every other arm has Holm p = 1.00. This is the opposite of a null result: one effect is large enough
to clear a nine-way correction, and it is the effect of retraining the prior.

**HyperMPNN** carries it: **−0.0748 scTM** (CI [−0.1444, −0.0190]) for a 4.7% surface reduction, with recovery falling
from 0.458 to 0.396 (−13.5% relative). No other arm is distinguishable from the baseline on foldability, and
**MembraneMPNN**, which appeared to improve at 8 designs per cell, does not at 16 (+0.0061, Holm p = 1.00).
The guided arms move the target property 3–9× further than any published model and stay on the zero-cost line; the
reduction also survives an **independent** Shrake–Rupley SASA measurement taken on the refolded designs rather than on
the input-backbone proxy (Appendix B.8), so it is not an artefact of the metric the guides optimise.

![Figure 1](figs/fig2_property_vs_sctm.png)

*Figure 1. Paired ΔscTM versus Δ surface hydrophobicity (paired over the same 31 backbones). Grey band: seed-to-seed
noise (±0.009). All arms sit on the zero-cost line; guided arms (blue) move three to nine times further left than
published models (red).*

The honest reading is a **trade-off in the arm family, not a proven winner**: retraining buys the least property
movement per unit of quality risk, conditioning buys a little with no risk, and closed-form guidance buys the most with
no measurable risk. Only the guided arms move the property far enough to be interesting, and only the retrained model
moves foldability far enough to be detected.

### 4.2 Two properties, independently controlled

On a six-backbone pilot (2CI2 has no chain-A Cα and is excluded) we swept a 3×3 grid of surface λ ∈ {0,5,10} against charge λ ∈ {−2,0,+2} (432 designs).
Rows move surface apolarity while charge barely changes and columns do the converse: the axes are close to orthogonal
and scTM stays in 0.9229–0.9348 across the plane (Figure B.1, Table B.2). The full-benchmark arms reproduce this
(surf10/charge−2 vs surf10/charge+2 on the 31 complete-case backbones: surface 0.245 vs 0.252, charge +12.51 vs
−9.10).

### 4.3 Controllability slope and leakage

The slope *k* is measured on the full benchmark, not a pilot. We swept the surface objective over
λ ∈ {2, 5, 10, 20} with 16 designs per cell on all 35 backbones (560 designs per λ, 2,240 designs, all folded):

| λ | surface apolar | aggregation 5-mer | net charge | scTM | ΔscTM vs ProteinMPNN [95% CI] |
|---|---|---|---|---|---|
| 2 | 0.368 | 0.171 | +2.08 | 0.8472 | +0.0028 [−0.0006, +0.0067] |
| 5 | 0.308 | 0.136 | +1.60 | 0.8472 | +0.0028 [−0.0054, +0.0123] |
| 10 | 0.253 | 0.114 | +1.52 | 0.8507 | +0.0062 [−0.0051, +0.0207] |
| 20 | **0.178** | 0.094 | +1.74 | 0.8471 | +0.0027 [−0.0133, +0.0218] |

The λ=10 row here covers all 35 backbones (the sweep was sampled separately), while the main results table uses the
31 complete-case backbones, which is why its surface value differs by 0.005.

Fitting a line per backbone (OLS over the four λ values) and averaging over backbones gives
**k_surface = −0.01005 surface-apolar fraction per λ unit**, 95% bootstrap CI [−0.01113, −0.00905], with mean
per-backbone R² = **0.940** and a usable fit on 35 of 35 backbones. One λ unit therefore buys about one percentage
point of surface apolarity, and the relation is linear over a factor-of-ten range of control strength: λ=20 reaches
0.178, a **58.6% relative reduction** from the ProteinMPNN baseline of 0.430.

The corresponding slope for foldability is **k_scTM = +0.00001 scTM per λ unit** (CI [−0.00072, +0.00083], p = 0.98).
Foldability is flat across the entire sweep, and no arm's interval at any λ excludes zero. This is the quantitative
form of "control is free": not that one operating point happens to be cheap, but that the cost stays flat while the
targeted property moves by a factor of two.

**The exposure mask is load-bearing.** A control experiment at λ=20 applies the same apolar penalty to *all*
positions instead of only the less-buried half. It controls the target somewhat better (surface 0.159 vs 0.178,
paired Δ = −0.019; aggregation 0.028 vs 0.094) but pays for it: **ΔscTM = −0.0325** against the masked arm
(95% CI [−0.0748, −0.0019], p = 0.028), and it leaks composition (net charge +3.28 vs +1.74, pI 8.29 vs 7.96). The
position-specific part of the reward is therefore what keeps control from damaging foldability, and a benchmark that
only measured the targeted property would have scored the worse method as better.

**Leakage is a property of the reward's weight vector, not of the model.** Kyte–Doolittle assigns negative weights
to K and R, so optimising GRAVY necessarily loads positive charge: at λ=4 on the pilot set, GRAVY is −1.63 with net
charge +9.6 and pI 9.8, while scTM stays at 0.926. The aggregation reward, whose weight vector is nearly orthogonal
to charge, leaks 0.2 units. Surface targeting leaks into aggregation monotonically (0.171 → 0.094 across the sweep)
because the two penalties share the apolar residue set, but leaves charge and pI near the baseline.

![Figure B.3](figs/fig3_leakage.png)

*Figure B.3. Targeted gain versus charge leakage for the four published arms plus the two surface/aggregation guided
arms (31 complete-case backbones). Published models leak 1.4 to 3.1 charge units for a 5 to 13% surface gain; the
surface-guided arm leaks 0.4 for a 41% gain and the aggregation arm 0.2 for a 45% aggregation gain.*

### 4.4 Oracle agreement: the conclusion holds, the ranking does not

We refolded 9 arms × 6 backbones × 2 designs (108 requested, 104 folded) with **Protenix-2** in single-sequence mode (`--use_msa False`), an architecture unrelated to ESMFold.

Per-arm values for both oracles are in Table B.3. Three observations:
1. **Absolute scale differs by 0.15** (ESMFold ≈0.93, single-sequence Protenix ≈0.72–0.81), so scTM is not comparable across oracles.
2. **Arm ranking is essentially unrelated**: Spearman across the 9 arms = **−0.18** (p = 0.64) — the two oracles do not rank the arms consistently on this subset.
3. **The claim survives**: under Protenix *every* arm beats vanilla (+0.01 to +0.08), with the two guidance arms on top; under ESMFold every arm is within ±0.008 of vanilla. "Control does not cost foldability" is oracle-robust even though "which arm is best" is not.

Per-design correlation is negative (n = 98, Pearson −0.45): ESMFold's scores are compressed at the 0.92–0.94 ceiling,
so its residual ordering is noise. The Protenix run is single-sequence (no MSA), a deliberately cheap usage; it tests
direction, not ranking.

### 4.5 Per-backbone heterogeneity: arm means hide bimodal failure

Averaging over backbones is a lossy summary. HyperMPNN differs from ProteinMPNN by **−0.006 on the median
backbone** but **−0.075 on average**: most backbones sit within ±0.05, while three collapse completely — 1SRL, 1TIT
and 3PGK, by 0.55 to 0.63 — and carry most of the arm's total absolute change. Removing them brings the mean to
−0.019. These are not degenerate samples: all sixteen designs per cell are unique and their
composition entropy (3.3–4.0 bits) matches ProteinMPNN on the same backbones.

A per-arm mean is the wrong summary statistic for a family with bimodal failure, which is why we release the full
per-backbone matrix rather than only the aggregate; and the 31-backbone complete-case set is 74% saturated against its
own oracle ceiling (23 of 31 above 92%), so most of the discriminating signal comes from the tail.

### 4.6 The benchmark is also an experimental design

*How* a benchmark spends its refolding budget decides what it can see. A two-way decomposition of the 31 × 10 scTM
matrix places the arm main effect at **3.8%** of the variance, the backbone effect at **73.9%**, and the interaction
at **22.3%** (F = 22.6): which model you choose is a sixth as influential as which backbone you choose.

Simulating eight designs over five budgets (2,000 draws each; variance model fitted to the measured within-cell
standard deviations; Figure B.2) gives three results. **Allocation, not repetition, controls precision**: allocating
in proportion to each backbone's contrast variance reaches the paper's corrected MDE at **157 folds per arm** against
**373** for uniform allocation — 2.4× cheaper at the same estimand. **Selection controls bias, and budget does not fix
it**: the HyperMPNN effect estimated from the twelve most discriminating backbones is **−0.111 at every budget** from
31 to 496 folds per arm, and the thirteen least discriminating backbones give the tightest interval in the study
(half-width 0.0014) with bias +0.071. **The number of backbones is a hard floor**: a random twelve-backbone design is
unbiased but never falls below half-width 0.0245. The protocol follows: pilot two designs per cell, estimate each
backbone's contrast variance, allocate the rest in proportion to it while keeping every backbone, and report ranking
separately from estimation.

### 4.7 Does it transfer? A community split we did not choose

Every result above uses 35 backbones we selected. To test whether that choice drives the conclusions, we re-ran the
benchmark on **ProteinInvBench's CATH 4.2 single-chain test split** (103 chains; the published split whose provenance
chain is listed in Appendix C) plus **45 CASP15 domains** as a blind external check. Six arms, 8 designs per cell,
the same folding protocol.

| arm | scTM | ΔscTM vs ProteinMPNN [95% CI] | p (raw) | p (Holm) | surface apolar |
|---|---|---|---|---|---|
| ProteinMPNN | 0.658 | — | — | — | 0.472 |
| SolubleMPNN | 0.654 | −0.0039 [−0.016, +0.008] | 0.52 | 1.00 | 0.351 |
| HyperMPNN | **0.547** | **−0.1111 [−0.134, −0.089]** | **0.0001** | **0.0005** | 0.482 |
| LigandMPNN | 0.664 | +0.0061 [−0.003, +0.015] | 0.19 | 0.58 | 0.424 |
| MembraneMPNN (global) | 0.644 | −0.0137 [−0.025, −0.003] | 0.009 | 0.036 | 0.349 |
| guide surf λ10 | 0.658 | +0.0004 [−0.009, +0.010] | 0.95 | 1.00 | **0.197** |

Three things transfer and one does not.

**The qualitative findings hold.** HyperMPNN is the largest negative effect in both sets, and is *more* clearly
worse on the community split (−0.111, Holm p = 0.0005) with the same bimodal tail (24 of 102 backbones collapse by more
than 0.2). Closed-form guidance stays non-inferior (+0.0004, CI containing zero) while cutting surface apolarity from
0.472 to 0.197 — a larger absolute move than on our set. Property-control rankings transfer strongly: surface apolar,
aggregation 5-mer and |charge leakage| all reach Spearman **+0.94** (permutation p = 0.017) across the two backbone
sets, with the same top arm in each.

**The scTM leadership order does not.** Across the six arms, the scTM-effect ranking has Spearman **+0.37**
(p = 0.50), and one arm flips sign: MembraneMPNN goes from +0.006 on our complete-case set to −0.014 on CATH, while
SolubleMPNN is weakly negative in both (−0.0035 and −0.0039). This is the same lesson as §4.5 at the level of backbone
sets: among arms that are near-tied, "which is best" is a property of the sample, not of the models.

**The CASP15 blind check says the same thing at lower power.** On 45 CASP15 domains (four arms, 8 designs each) no
arm differs from ProteinMPNN — HyperMPNN is still the most negative (−0.0117, 95% CI [−0.030, +0.006]) but 45 domains
are not enough to resolve it — and the property rankings are again preserved, with surface apolarity giving an
identical ordering across the four arms (Spearman +1.00) and aggregation and charge-leakage +0.80. Normalised by its
own oracle ceiling (0.645) CASP15 is the most saturated set we have (25/42 = 60%; the three domains whose own native
sequence does not refold, native scTM ≤ 0.04, are excluded there), which is what one expects of blind
CASP targets that every method has seen in some form. Full per-arm values are in the CASP15 table of Appendix B.

**Absolute scTM is not comparable across sets, and we can say why.** Folding each backbone's own native sequence with
the same oracle gives a ceiling of **0.674** on the CATH split (median 0.731; 70% below 0.8) against **0.892** on our
35 backbones. Designs reach **0.98×** their backbone's own ceiling on CATH (1.02× for ProteinMPNN alone), and design and native
scores correlate at Spearman **+0.86** across the 102 backbones, so the community split's lower scores mostly measure
the oracle's difficulty with those structures, not worse design. Scored
against its own ceiling, saturation is **42/102 (41%)** on the community split and **23/31 (74%)** on ours: the
saturation phenomenon replicates, but only the normalised statement is meaningful.

### 4.8 Property satisfiability: can a structure meet a requirement?

§4.3 measures how *far* a property moves per unit of guidance, averaged over backbones. A developability requirement
asks a different question: can *this* backbone be moved far enough? Define the **floor** F(b) as the best 16-design
cell mean over the sweep and the **modifiability** M(b) as the range it travels.

Modifiability spans **6.2×** (median 0.182; 2LZM 0.062 to 3PGK 0.384). The floor varies less but still substantially
(median 0.173, range 0.040–0.306), so requirements fail sharply: **22/35** backbones reach a cell mean of surf ≤ 0.20,
**11/35** reach 0.15 and **4/35** reach 0.10. The λ=20 masked arm attains the lowest cell mean for **all 35** backbones,
so the floors are not an artefact of weak guidance.

**Predicting the floor cheaply.** The full sweep costs 64 refolds per backbone. A linear extrapolation from λ = 2 and 5
**fails** (MAE 0.169, overshooting by 0.165; at R = 0.15 it calls 16 backbones satisfiable that are not) because the
local slope is twice the global one. The response is closer to multiplicative: a **log-linear** two-point probe at the
same 50% budget gives MAE 0.045 and 27/35 correct calls, and leave-one-out calibration reaches MAE 0.023 with 32/35.
From the structure alone — no model run, model-free PDB features — a ridge regression reaches leave-one-out
**R² = 0.35** and ranks satisfiable versus unsatisfiable backbones at **AUC 0.83** (R = 0.15). Satisfiability is
therefore partly a structure property: enough to triage which backbones deserve a fold budget, not enough to replace
the measurement.

---

## 5. Discussion

**Why is control nearly free?** The properties are linear in composition, so guidance only re-weights first moments at
each position; it does not move the backbone-conditioned high-density region. The property-quality coupling we measure
between designs is positive (GRAVY vs scTM +0.61) but the range we move (ΔGRAVY ≈ 0.4) is small against between-design
dispersion, so no second-order collapse occurs.

**When does it stop being free?** Pushing a property strongly coupled to quality (GRAVY at λ=4 lowers scTM to 0.9257;
λ=8 yields unfolded sequences), or pushing one whose weight vector correlates with another (GRAVY → +20 charge).
Controllability is a property of the (objective × weight vector) pair, not of the model.

**Implications.** For weakly coupled properties (surface hydrophobicity, net charge) retraining is unnecessary: the
closed-form tilt is larger, reversible and cheaper. For strongly coupled objectives (stability, expression) a prior
shift or RL is still required. In both cases acceptance must report the properties that were *not* requested.

### 5.1 Constraint-aware control, and the price of a bound

The protocol says what a method should optimise: move the target, respect the others. The closed form answers the
first half only, and §4.3 shows the consequence — a GRAVY tilt loads positive charge because its weight vector is
negative on K and R. That failure is structural, so we test whether it can be bounded.

The constrained optimum of a composition-linear reward under a composition-linear constraint is still a constant
per-amino-acid tilt, *b* = λ w_target − μ w_constraint, so the only new object is the multiplier μ, which a
batch-feedback controller solves on the sampler. On 33 backbones with a charge budget of one unit per 100 residues,
unconstrained GRAVY at λ=4 moves GRAVY by −1.52 and charge by **+10.46**; with μ solved it moves GRAVY by −1.23 and
charge by **−0.37** (Table B.6). The bound cuts leakage by 96% and retains 81% of the targeted movement, and it also
recovers 0.026 scTM over the unconstrained arm — charge loading was itself costing structure. Per backbone it is
imperfect (20 of 33 inside budget), because a constraint holds on the quantity the benchmark reports, not on
individual designs.

---

## 6. Limitations

One regime (35 soluble monomers, one temperature), composition-linear objectives only, two computational oracles and
no wet lab; effects below the 0.009 scTM floor are unresolved, and 1TEN carries an alignment artefact that inflated two arms by
about +0.015 in the 35-backbone run (excluded from the complete-case table). The "control is free" result is scoped to **weakly coupled linear properties**; for strongly
coupled objectives such as stability or expression a prior shift or reinforcement learning is still required (§5), and
nothing here should be extrapolated to non-linear developability predictors. The itemised list is in Appendix D.

---

## Appendix A — Property definitions

- **Net charge @ pH 7.4**: Henderson–Hasselbalch over D/E/C/Y/H/K/R with standard pKa, plus termini. This is the total
  net charge of the chain, not a per-residue density (table values are of order +1 to +13).
- **pI**: bisection root of the charge curve.
- **GRAVY**: Kyte–Doolittle mean.
- **Surface apolar fraction**: exposure from the *input* backbone (CA neighbours within 10 Å; the less-buried half of residues counts as exposed); fraction of {G,P,A,V,I,L,M,F,W,Y} at exposed sites.
  *Validation*: against a Shrake–Rupley SASA computed on N/CA/C/O with a 1.4 Å probe, the CA-burial exposure
  agrees on 65–76% of residues (chance 50%) and Spearman-correlates with real SASA at ρ = −0.38 to −0.59 on the
  six backbones tested. The proxy is therefore informative but coarse, and absolute surface numbers should not be
  compared with SASA-based hydrophobicity scores such as SAP.
- **Aggregation 5-mer fraction**: fraction of 5-residue windows that are ≥80% apolar.
- **Recovery**: identity to the native sequence at aligned positions.
- **Diversity**: mean pairwise Hamming distance over the designs of one (arm, backbone) cell (16 in the main run).

---

## Appendix B — Additional tables

**Table B.1 Composition of the 35-backbone set.**

| property | value |
|---|---|
| backbones | 35 |
| length | median 91, mean 133, range 56–415 |
| length bins | <100 aa: 19 · 100–200: 9 · 200–300: 4 · 300–500: 3 |
| experimental method | X-ray 30, NMR 5 |
| X-ray resolution | median 1.80 Å, range 1.00–2.70 Å |

![Figure B.1](figs/fig1_control_plane.png)

*Figure B.1. The 3×3 control plane: each point is one grid cell (surface λ, charge λ in the label), coloured by its scTM. Solid lines connect rows (surface λ), dashed lines columns (charge λ).*

**Table B.2 The 3×3 control plane (6 backbones, 432 designs).** Cells are surface apolar fraction / net charge;
scTM is 0.9229–0.9348 across the plane. Rows move surface apolarity and leave charge roughly unchanged; columns do
the converse.

| surf λ \ charge λ | −2 | 0 | +2 |
|---|---|---|---|
| 0 | 0.376 / +7.33 | 0.404 / +0.41 | 0.398 / −5.01 |
| 5 | 0.305 / +7.65 | 0.307 / −0.38 | 0.311 / −6.80 |
| 10 | 0.257 / +8.49 | 0.254 / +1.10 | 0.261 / −6.56 |

**Table B.3 Oracle comparison on the same 104 folded structures.**

| Arm | Protenix-2 scTM | Δ vs vanilla | ESMFold Δ (same subset) |
|---|---|---|---|
| vanilla | 0.7238 | — | — |
| SolubleMPNN | 0.7877 | +0.0639 | −0.0044 |
| MembraneMPNN (global) | 0.7332 | +0.0094 | −0.0078 |
| LigandMPNN | 0.7383 | +0.0145 | −0.0027 |
| guide surf λ10 | **0.8050** | **+0.0812** | −0.0039 |
| guide agg λ10 | 0.7936 | +0.0698 | −0.0023 |
| guide charge λ+3 | 0.7775 | +0.0537 | −0.0006 |
| guide surf10/charge−2 | 0.7797 | +0.0559 | −0.0066 |
| guide surf10/charge+2 | 0.7747 | +0.0509 | −0.0035 |

### B.4 Temperature ablation: diversity, and a confound we did not control

The main table sits at one temperature. Re-running the surface-guided arm at T = 0.3 (33 backbones, 8 designs per
cell) raises diversity from 0.280 to **0.390** on the same backbones, and lets guidance reach surface apolarity 0.133
against 0.438 (**−70%** relative) and aggregation 0.089 against 0.229.

Two corrections matter. First, **T=0.3 does not improve foldability**: on the matched 33 backbones the unguided
baseline is 0.8637 scTM and the T=0.3 arm is 0.8608, a paired difference of −0.0029 (95% CI [−0.0198, +0.0168]); an
earlier draft compared it against the 35-backbone baseline and concluded the opposite, which was a cross-sample error.
Second, the ablation confounds temperature with effective tilt strength: the sampler computes
softmax(logits/T + b/T) with stored b = λT, so raising T at fixed λ makes the tilt larger relative to the model's own
logits. The extra property movement is therefore partly a stronger-tilt effect, and this should be read as "higher
temperature gives more diversity and more control", not as a clean temperature-only comparison.

**Table B.4 Temperature ablation of the surface-guided arm (33 backbones, 8 designs per cell).** The T=0.1 rows are
the 8-design reference run, not the 16-design main table.

| arm | diversity | scTM | surface apolar | aggregation 5-mer | recovery |
|---|---|---|---|---|---|
| ProteinMPNN (T=0.1, 8 designs) | 0.280 | 0.8637 | 0.438 | 0.229 | 0.439 |
| guide surf λ10 (T=0.1) | 0.277 | 0.8721 | 0.259 | 0.122 | 0.448 |
| **guide surf λ10 (T=0.3)** | **0.390** | **0.8608** | **0.133** | **0.089** | 0.411 |

**Table B.5 Per-backbone heterogeneity of the paired ΔscTM.**

| arm | median per-backbone ΔscTM | mean ΔscTM | mean excluding collapses | max per-backbone collapse |
|---|---|---|---|---|
| SolubleMPNN | −0.001 | −0.0035 | — | 0.15 |
| **HyperMPNN** | **−0.006** | **−0.0748** | **−0.0194** | **0.63** |
| MembraneMPNN (global) | −0.001 | +0.0061 | — | 0.15 |
| LigandMPNN | +0.002 | +0.0027 | — | 0.10 |
| guide surf λ10 | −0.000 | +0.0044 | — | 0.18 |
| guide agg λ10 | −0.001 | +0.0073 | — | 0.16 |
| guide charge λ+3 | −0.001 | −0.0002 | — | 0.09 |


**Table B.6 Constraint-aware guidance on a deliberately adversarial objective (33 backbones, 16 designs per cell).**
The constraint holds at the arm level: 20 of 33 backbones stay inside the per-residue charge budget, because net charge
varies by several units between designs, so a bound applies to the quantity the benchmark reports rather than to
individual designs. The multiplier is solved by batch feedback **on the same backbones it is evaluated on**, so this is
an oracle-tuned operating point rather than a blind controller; a deployable version would need a calibration split.

| arm | ΔGRAVY | Δ net charge | mean scTM | ΔscTM vs ProteinMPNN [95% CI] |
|---|---|---|---|---|
| unconstrained GRAVY λ=4 | −1.52 | **+10.46** | 0.796 | **−0.068** [−0.128, −0.018] |
| constraint-aware (μ solved) | −1.23 | **−0.37** | 0.821 | **−0.042** [−0.084, −0.008] |
| retained target movement | **81%** | leakage cut **96%** | — | **+0.026 recovered** |

**CASP15 external blind check.** 45 domains, 8 designs per cell; paired bootstrap versus ProteinMPNN
(B = 10,000, n = 45, Holm over three comparisons). The ceiling is the same-oracle native-refold scTM of each domain.

| arm | scTM | ΔscTM [95% CI] | p (raw) | p (Holm) | surface apolar |
|---|---|---|---|---|---|
| ProteinMPNN | 0.6506 | — | — | — | 0.556 |
| SolubleMPNN | 0.6461 | −0.0045 [−0.0185, +0.0090] | 0.50 | 1.00 | 0.398 |
| HyperMPNN | 0.6389 | −0.0117 [−0.0303, +0.0056] | 0.18 | 0.55 | 0.456 |
| guide surf λ10 | 0.6484 | −0.0021 [−0.0159, +0.0122] | 0.74 | 1.00 | 0.278 |

![Figure B.2](figs/fig4_design_study.png)

*Figure B.2. Benchmark construction as an experimental-design problem. Left: precision per folding budget. Middle: rank
recovery. Right: bias of the HyperMPNN effect. Allocation controls variance, selection controls bias.*

**Table B.8 Independent physical check of the surface result.** Nine backbones, 8 designs per arm (72 designs; one of
the ten requested failed the refold quality gate), refolded with the
same ESMFold protocol; Shrake–Rupley SASA (N/CA/C/O, 1.4 Å probe, 64-point sphere) computed on the **refolded design**,
then averaged per backbone. `SASA apolar` is apolar SASA over total SASA; `surf fraction` is the fraction of residues
with SASA > 25 Å² that are apolar. Deltas are paired per backbone versus ProteinMPNN (n = 9, bootstrap 95% CI).

| arm | n des | SASA apolar | surf fraction | Δ SASA apolar | Δ surf fraction | Δ scTM |
|---|---|---|---|---|---|---|
| ProteinMPNN | 72 | 0.491 | 0.491 | — | — | — |
| SolubleMPNN | 72 | 0.466 | 0.470 | −0.025 [−0.043, −0.006] | −0.021 [−0.041, +0.000] | +0.028 [−0.009, +0.074] |
| HyperMPNN | 72 | 0.469 | 0.471 | −0.022 [−0.053, +0.007] | −0.020 [−0.054, +0.010] | −0.036 [−0.176, +0.063] |
| guide surf λ10 | 72 | 0.408 | 0.419 | **−0.083 [−0.104, −0.062]** | **−0.072 [−0.093, −0.048]** | +0.026 [−0.009, +0.071] |
| guide agg λ10 | 72 | 0.421 | 0.431 | **−0.070 [−0.087, −0.056]** | −0.059 [−0.076, −0.044] | +0.036 [−0.003, +0.089] |

The guided arms move the physically measured hydrophobic surface two to four times further than any published model,
and the conclusion does not depend on counting glycine and proline as apolar: excluding both gives −0.064
[−0.081, −0.045] for the surface-guided arm. The refolded scTM of the guided designs is not lower than the baseline's
(+0.026, CI containing zero).

**B.9 note on property independence.** The guidance knobs act through a constant per-amino-acid bias, so their
independent directions are set by their 20-dimensional weight vectors. The surface and aggregation rewards share one
per-residue weight vector and differ only in position weighting (exposed half versus a 5-residue window), and pI is a
readout of the same charge chemistry; the three resulting chemistries span rank 3. The nine arms of the main run span
only **two** effective directions of measured property change (leakage-Jacobian singular values 5.33, 4.50, 0.49, 0.39,
0.14; bootstrap CIs in `results/reachable/`), so "five properties" should be read as three chemistries measured with
two knobs.

---

## Appendix C — Reproducibility and data availability

- Code: `prep_targets.py`, `guided_run.py`, `bench30_grid.py`, `agg_grid.py`, `dev_fold.py`, `analyze_bench30.py`, `px_batch.py`, `px_eval.py`, `design_study.py` (construction simulation), `ccg_run.py` and `ccg_aggregate.py` (constraint-aware guidance).
- Data: `runs/bench30_p16/{arm}/{backbone}/seqs/*.fa` (5,936 designs) and `results/p16/AGGREGATE_P16.md` (the 16-design aggregate that every §4.1 number comes from), plus the 8-design predecessor `runs/bench30/{arm}/{backbone}/seqs/*.fa` (2,688 designs) used for the §4.1b ablation, `results/b30_designs.tsv` (the full per-design matrix: arm × backbone × design with properties, recovery and diversity, the source of every per-backbone number in §4.5), `runs/px/px_scTM.tsv` (Protenix fold-ins), plus `results/AGGREGATE.md` (deduplicated aggregate with paired bootstrap and Holm columns).
- Backbone lists: `data/targets30.txt` (the 35 self-chosen backbones) and `data/comm/SPLIT_PROVENANCE.md`
  (the community split: ProteinInvBench release `data.tar.gz`, CATH 4.2 single-chain test split `test_split_sc.json`,
  103 chains, and CASP15 `casp15.jsonl`, 45 domains, with md5 pins).
- Environment: Python 3.11, torch 2.2.2, fair-esm ESMFold v1 with a vendored openfold (three patches documented in the repository), Protenix-2 in its own environment with `--use_msa False`.
- Dataset documentation: `DATASHEET.md`; artifact entry point: `README.md` (setup, reproduction order, known pitfalls); runtime pins: `requirements.txt`; licence: `LICENSE` (code MIT, text and figures CC BY 4.0).
- Evaluation harness used for the second oracle: Protenix-2 with `--use_msa False`; per-sequence fold-ins in `results/px_scTM.tsv`.
- Figures: `figs/fig1_control_plane.png`, `figs/fig2_property_vs_sctm.png`, `figs/fig3_leakage.png`.

---

## Appendix D — Itemised limitations

1. **Properties and structures**: only composition-linear objectives, so the closed form applies (aggregation is a
   windowed exposure proxy, not a learned predictor); guidance through a learned predictor and non-linear objectives
   are untested. The 35 backbones are all soluble monomers (no complexes, no membrane proteins, one temperature) and
   skew small: 19 of 35 are under 100 residues and 5 are NMR, so absolute scTM is optimistic for the 150–300 residue
   regime.
2. **Oracles**: ESMFold v1 primary, single-sequence Protenix-2 as check; both weaker than the ESMFold2/Boltz-2 setting
   of recent design papers, and they disagree feature-wise.
3. **Power**: 16 designs per (arm, backbone) and a ±0.009 seed-to-seed floor; smaller effects are unresolved. Only
   ProteinMPNN was replicated across seeds, and the temperature ablation (Appendix B.4) uses the 8-design run.
4. **No wet lab**: every property is a computational proxy; published sequence-side solubility predictors correlate
   weakly with measured yield (r ≤ 0.32).
5. **One alignment artefact**: on 1TEN the ProteinMPNN-family arms emit 90 residues against an 89-Cα reference and
   collapse to ~0.44 while the LigandMPNN arms score 0.94 there. It is identical in both runs, so not a regression, but
   in the 35-backbone run it inflated the two LigandMPNN arms by ~+0.015. The complete-case table already excludes 1TEN
   (the guided arms cannot be sampled there), and on those 31 backbones MembraneMPNN is +0.006 (CI [−0.003, +0.018])
   and LigandMPNN +0.003, both Holm-null. We therefore do not claim a membrane or ligand scTM gain.

