# Paper A frozen — v1.0 (submission candidate)

Frozen on 2026-11-30. Do not edit these artifacts; paper B work happens in a separate directory.

| artifact | value |
|---|---|
| manuscript source (markdown) | `paper_v1.md` (696 lines, md5 `f5b7596d1ed6117d9a36b97fd929744b`) |
| submission PDF | `paper/main.pdf` (24 pages, main text 9 pages; md5 `305b25de28d3a2c8eff802ea2616cc6c`) |
| LaTeX tree | `paper/sections/*.tex`, `paper/refs.bib`, `paper/main.tex` |
| checks | `check_latex.py` PASS, `verify_against_source.py` PASS (13 tables cell-by-cell) |
| tag | `v1.0-submission` |

Scope: evaluation/benchmark paper (NeurIPS 2027 E&D target). Includes §4.7 community split
(ProteinInvBench CATH 4.2 single-chain 103 chains + CASP15 45 domains), §4.8 satisfiability,
Appendix B.8 independent Shrake–Rupley SASA validation, Appendix B.9 protocol notes.
