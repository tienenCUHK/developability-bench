# DevMPNN-Bench v3 · CCF-A 复审（增量审）

Template: ccfa-review-1 · mode: scientific · detail: detailed · rubric: generic-7
Source version: `paper_v1.md` 544 lines / `paper/main.pdf` md5 `e4cc1c5f047f205920f9123ff406aeb8`
Scope: 重点审本轮新增的 §4.6（基准构造）与 §5.1（约束式控制），以及全文一致性；前版已审内容
（§1–§4.5）只复核是否被新内容破坏。

## 1. 评审信息与范围 / Review Information

- 已检查：摘要、§1 贡献、§4.6、§5.1、§6、Appendix B（B.1–B.6、B.1 图）、PDF 页数与编译日志、两个 checker 输出。
- 未检查：LaTeX 排版细节（已由编译确认无 overfull）、参考文献（前版已核）。
- 增量性质：本报告只评估 v2→v3 的变化及其连带影响。

## 2. 总体结论与关键理由 / Expected Review Outcome

**结论：新增的两节科学上站得住，但 §5.1 这个最重要的方法结果在摘要与贡献里完全缺席——这是本轮唯一的 P0。**

三条理由：

1. §4.6 把"基准怎么建"从经验变成可计算问题（方差分解 + 分配模拟），并给出 2.4× 的效率结论；它回答了 ED 审稿人必问的 "what should we do instead"。
2. §5.1 在**最恶劣目标（GRAVY）**上验证了约束式控制：泄漏砍 96%、保留 81% 目标移动、可折叠性还回收 0.026。这是一个真实的方法增量，而且结论是诚实的（两臂都仍差于基线）。
3. 但摘要只提了"design study"，贡献列表也只到"闭式引导基线"为止——**读者读完摘要不会知道论文提出了一个方法改进**。这在 ED track 会被判为"贡献陈述不完整"。

## 3. 预审与投稿适配 / Desk Rejection Assessment

| 项 | 判定 | 依据 |
|---|---|---|
| 页数 | pass | 实测主文 9 页，References p.10 |
| 编译 | pass | 0 error / 0 overfull / 0 undefined |
| 匿名 | pass（单盲已声明） | 仓库为公开账号，投稿表选 single-blind |
| 数据/代码 | pass | 公开仓库 commit `43912da`，含 CCG 代码与结果 |

## 4. 论文摘要与贡献拆解 / Summary And Contributions

- 中心主张（v3）：现行可开发性评测测错了东西；本文给出替代的测量协议（k、泄漏、尾部、功效、分配），并演示一个协议驱动的方法增量。
- **缺口**：摘要第 2 段完全没有 §5.1；贡献 3 结尾停在"arm choice explains 3.8%"，没有提约束式控制。

## 5. 主要优势 / Strengths

- **S1 §4.6 的可证伪性**：把"该怎么花折叠预算"写成可模拟的最优化问题，并给出具体数字（157 vs 373 folds/arm）。
- **S2 §5.1 选对了试验田**：用 GRAVY 这个"必泄漏"的目标做压力测试，而不是用容易赢的表面疏水。
- **S3 §5.1 的结论方向是诚实的**：两个臂都劣于基线，作者没有把"约束"包装成胜利，而是说清楚"约束不能修复主要损伤"。
- **S4 与 §4.5 的自洽**：逐骨架约束满足率不完美 → 归因到设计级方差 → 呼应"均值掩盖双峰"，两节互相支撑。

## 6. 主要问题与严重程度 / Major Concerns

### C1 [P0 · 贡献陈述不完整] 摘要与贡献未包含 §5.1

- **位置**：Abstract 倒数第二段；§1 contribution 4。
- **问题**：v3 的方法结果（约束式控制）没有出现在任何前言位置。ED 审稿人通常只读摘要决定是否进入全文；一个方法改进被藏在 Discussion 里，等于不存在。
- **检查过的反证**：确认摘要、贡献、以及 §1 的 "What is and is not new here" 三处都没有提到约束/μ/ccg。
- **最小修复**：摘要加一句；贡献 4 从"闭式引导基线"扩展为"闭式引导 + 其约束版本"。

### C2 [P1 · 证据边界未声明] §4.6 是模拟，不是实测

- **位置**：§4.6 第二段。
- **问题**：文中写了 "Simulating eight designs over five budgets (2,000 draws each)"，但没有说明**模拟的方差模型来自 16 设计实测、truth 是全量估计**。审稿人可能把它读成实证结果，或反过来质疑"为什么不用真跑"。
- **检查过的反证**：报告 `results/design_study/REPORT.md` §Caveats 有说明，但论文正文没有。
- **最小修复**：加一句 "variance model fitted to measured within-cell sds; truth is the full 16-design estimate"。

### C3 [P1 · 措辞风险] §5.1 的 "dominates" 类表述

- **位置**：§5.1 标题与结论（"the bound works where it is imposed"）。
- **问题**：目前正文**没有**用 "SOTA" 或 "dominates"（这点做对了），但贡献句若按 C1 修改，容易写成"outperforms"。必须保持"在同一协议下，约束变体相对无约束变体"的表述。
- **修复**：新增的贡献句只允许比较 ccg vs unc，不允许比较 published arms。

### C4 [P2] B.6 表与 B.1 图编号顺序

- **位置**：Appendix B。
- **问题**：B.1 是图（control plane），B.2–B.6 是表；图号与表号共用 B 前缀但分属两个计数器，若后续再加图表易混。
- **修复**：暂不处理，但在此记录。

## 7. 次要问题与写作表达 / Minor And Presentation Concerns

- m1 §5.1 的 "33 backbones" 与主表 "35 backbones" 并存，读者会问为什么少两个——应加半句（1TEN 伪影 + 另一骨架生成失败）。
- m2 §5.1 的 μ 控制器只在正文一句话描述；具体算法（4 批、secant、长度归一化）在附录或代码里。建议在 Appendix C 的代码清单里点名 `ccg_run.py`。
- m3 §6 Limitations 已缩短为 4 行，其中"composition-linear objectives only"读起来与 §5.1 的 GRAVY 实验一致，无冲突。

## 8. 新颖性与相关工作 / Novelty And Positioning

| 工作 | 已建立 | 重叠与差异 | 后果 |
|---|---|---|---|
| ProteinGuide / discrete guidance | AO-ARM 引导恒等式 | 本文用它做闭式实例化 + 约束扩展 | 已在 §1 声明不占采样器贡献 |
| 约束解码（NLP 的 Lagrange/对偶） | 约束下生成的一般框架 | 本文证明在组成线性性质上约束最优解仍是**常数 per-AA 倾斜**，成本与无约束相同 | 这是 §5.1 的可发表增量，但**论文正文未点明"与 NLP 约束解码的关系"** |
| ProteinInvBench / MotifBench | 多任务基准 | 无重叠 | — |

**建议**：C1 修复时顺带一句 positioning（"constrained decoding is standard in NLP; our point is that for composition-linear rewards the constrained optimum stays a single tilt"）。

## 9. 方法正确性与主张支撑 / Soundness And Claim Support

| 主张 | 支撑 | 判断 | 后果 |
|---|---|---|---|
| 约束最优解 = λw_t − μw_c | 一阶条件：对偶分解后每位置问题相同 | 成立（在期望性质 = per-position 线性泛函下） | — |
| μ 可用批反馈求解 | 实测：33/33 骨架收敛，泄漏 +10.5→−0.4 | 成立，但**是启发式控制，不是收敛保证** | 建议措辞为 "we solve μ by batch feedback"（已是） |
| 逐骨架满足率 20/33 | 实测 | 成立 | 已在正文说明 |
| 2.4× 效率 | 模拟 | 成立但依赖方差模型 | C2 |

## 10. 实验、证明与可复核性 / Evaluation And Reproducibility

- CCG 实验：33 骨架 × 16 设计 × 2 臂 = 1056 designs，全部折叠；数据在 `results/ccg/`，代码 `ccg_run.py`、`ccg_aggregate.py`。
- 折叠阶段曾出现 4 个 worker 重复跑全量（4× 冗余），后来去重使用；不影响结果，但说明启动脚本缺少分片。建议在 README 的 "known pitfalls" 加一条。

## 11. 多视角评审与综合意见 / Reviewer Perspectives And Synthesis

- **方法视角**：§5.1 的代数结论漂亮但薄弱（一阶条件），真正的贡献是"约束在恶劣目标上有用"这一实证；按 ED 标准足够。
- **评测视角**：§4.6 是本文最有可能被引用的部分（ey 分配协议），也是唯一给出可操作建议的部分。
- **综合**：修 C1 与 C2 后，v3 在科学层面无阻塞项。

## 12. 维度评分与置信度 / Critical Reviewer Ratings

| 维度 | v2 | v3 | 变化依据 |
|---|---|---|---|
| Novelty | 3.0 | **3.5** | §4.6 的分配协议 + §5.1 的约束闭式解 |
| Significance | 4.0 | **4.0** | 未变 |
| Soundness | 3.5 | **3.5** | C2（模拟边界未声明）抵消了增量 |
| Evidence | 3.5 | **3.5** | CCG 只有 33 骨架、单目标 |
| Clarity | 4.0 | **3.5** | C1 贡献陈述不完整 |
| Reproducibility | 4.5 | **4.5** | 代码数据已开源 |
| Writing | 4.0 | **4.0** | — |
| **总体** | weak accept | **weak accept（修 C1/C2 后 border-accept 区间）** | |

置信度：高（增量审，已读全部新增文本与数据）。

## 13. 作者关键问题与改判条件 / Questions And Decision Conditions

- Q1（C1）：摘要与贡献是否会加入约束式控制？加入 → Clarity 回到 4.0。
- Q2（C2）：§4.6 的模拟边界是否会写明？写明 → Soundness 可回 4.0。
- Q3：§5.1 是否要补一个弱耦合目标（表面疏水）的约束实验作为对照？有 → Evidence 上调；无 → 保持 3.5。

## 14. 修改优先级与复审记录 / Action Priorities And Re-Review

| ID | 优先级 | 修改 | 状态 |
|---|---|---|---|
| C1 | P0 | 摘要 + 贡献句加入 §5.1（只比较 ccg vs unc） | 待改 |
| C2 | P1 | §4.6 写明 "variance model from measured sds; truth = full 16-design estimate" | 待改 |
| m1 | P1 | §5.1 补 "33 of 35" 的原因 | 待改 |
| m2 | P2 | Appendix C 代码清单点名 ccg_run.py | 待改 |
| Q3 | 决策 | 是否补弱耦合目标的约束对照 | 待作者决定 |
