"""Aggregate the CCG (constraint-aware closed-form guidance) experiment.

Compares, on the same 33 backbones:
  gravy4_unc  unconstrained GRAVY tilt  (leaks positive charge)
  gravy4_ccg  same target, charge-constrained multiplier (batch feedback)
against the 16-design ProteinMPNN baseline of the main run.

Outputs results/ccg/AGGREGATE_CCG.md and a paired bootstrap table.
"""
import csv, glob, os, statistics as st
import numpy as np

ROOT = os.path.expanduser("~/invfold_survey")
BASE = f"{ROOT}/results/p16/designs_analyzed.tsv"
CCG_TSV = f"{ROOT}/results/ccg/per_backbone.tsv"
ARMS = ["gravy4_unc", "gravy4_ccg"]


def load_sctm():
    cell = {}
    for f in glob.glob(f"{ROOT}/runs/ccg/scTM_ccg*.tsv"):
        for r in csv.DictReader(open(f), delimiter="\t"):
            cell.setdefault((r["model"], r["target"]), []).append(float(r["scTM"]))
    return {k: st.mean(v) for k, v in cell.items()}


def bootstrap_ci(d, B=10000, seed=0):
    rng = np.random.default_rng(seed)
    d = np.asarray(d)
    bs = np.array([d[rng.integers(0, len(d), len(d))].mean() for _ in range(B)])
    return d.mean(), np.percentile(bs, 2.5), np.percentile(bs, 97.5)


def main():
    per = {r["target"]: r for r in csv.DictReader(open(CCG_TSV), delimiter="\t")}
    sctm = load_sctm()
    # baseline properties and scTM from the p16 run
    base_q, base_g = {}, {}
    for r in csv.DictReader(open(BASE), delimiter="\t"):
        if r["arm"] == "vanilla":
            base_q.setdefault(r["target"], []).append(float(r["charge74"]))
            base_g.setdefault(r["target"], []).append(float(r["gravy"]))
    base_q = {t: st.mean(v) for t, v in base_q.items()}
    base_g = {t: st.mean(v) for t, v in base_g.items()}

    rows = []
    for t in sorted(per):
        if t not in base_q:
            continue
        r = per[t]
        row = dict(target=t, L=int(r["L"]),
                   base_q=base_q[t], base_g=base_g[t],
                   unc_dq=float(r["unc_q"]) - base_q[t], ccg_dq=float(r["ccg_q"]) - base_q[t],
                   unc_dg=float(r["unc_g"]) - base_g[t], ccg_dg=float(r["ccg_g"]) - base_g[t])
        for a, pre in (("gravy4_unc", "unc"), ("gravy4_ccg", "ccg")):
            if (a, t) in sctm:
                row[f"{pre}_sctm"] = sctm[(a, t)]
                row[f"{pre}_dsctm"] = sctm[(a, t)] - sctm.get(("vanilla", t), float("nan"))
        rows.append(row)

    # baseline scTM from p16 folds
    van = {}
    for f in glob.glob(f"{ROOT}/results/p16/scTM_g*.tsv"):
        for r in csv.DictReader(open(f), delimiter="\t"):
            if r["model"] == "vanilla":
                van.setdefault(r["target"], []).append(float(r["scTM"]))
    van = {t: st.mean(v) for t, v in van.items()}
    for R in rows:
        for pre in ("unc", "ccg"):
            if f"{pre}_sctm" in R and R["target"] in van:
                R[f"{pre}_dsctm"] = R[f"{pre}_sctm"] - van[R["target"]]

    ok = [R for R in rows if "unc_dsctm" in R and "ccg_dsctm" in R]
    lines = ["# Constraint-aware closed-form guidance (CCG)", "",
             f"- backbones with both arms folded: {len(ok)}",
             "- target: reduce GRAVY via a constant per-AA tilt (lambda=4)",
             "- constraint: net charge change per residue within 0.01 (one charge per 100 residues)",
             "- baseline: 16-design ProteinMPNN run (results/p16)", "",
             "| quantity | unconstrained GRAVY | CCG (charge-constrained) |",
             "|---|---|---|"]
    dg_u = [R["unc_dg"] for R in ok]; dg_c = [R["ccg_dg"] for R in ok]
    dq_u = [R["unc_dq"] for R in ok]; dq_c = [R["ccg_dq"] for R in ok]
    ds_u = [R["unc_dsctm"] for R in ok]; ds_c = [R["ccg_dsctm"] for R in ok]
    def fmt(mu, ci, nd=3):
        return f"{mu:+.{nd}f} [{ci[1]:+.{nd}f}, {ci[2]:+.{nd}f}]"
    lines.append(f"| mean dGRAVY vs baseline | {fmt(*bootstrap_ci(dg_u))} | {fmt(*bootstrap_ci(dg_c))} |")
    lines.append(f"| mean d charge vs baseline | {fmt(*bootstrap_ci(dq_u))} | {fmt(*bootstrap_ci(dq_c))} |")
    lines.append(f"| mean dscTM vs vanilla | {fmt(*bootstrap_ci(ds_u))} | {fmt(*bootstrap_ci(ds_c))} |")
    frac = lambda xs, b: sum(1 for x in xs if abs(x) <= b) / len(xs)
    lines.append(f"| backbones with |dQ| <= 0.5 | {frac(dq_u,0.5):.2f} | {frac(dq_c,0.5):.2f} |")
    lines.append(f"| backbones with |dQ| <= 1.5 | {frac(dq_u,1.5):.2f} | {frac(dq_c,1.5):.2f} |")
    lines.append(f"| backbones with |dQ/L| <= 0.01 | {frac([R['unc_dq']/R['L'] for R in ok],0.01):.2f} | "
                 f"{frac([R['ccg_dq']/R['L'] for R in ok],0.01):.2f} |")
    keep = (st.mean(dg_c) / st.mean(dg_u)) if st.mean(dg_u) else float("nan")
    lines.append(f"| retained GRAVY movement | 100% | {keep*100:.0f}% |")

    os.makedirs(f"{ROOT}/results/ccg", exist_ok=True)
    open(f"{ROOT}/results/ccg/AGGREGATE_CCG.md", "w").write("\n".join(lines) + "\n")
    with open(f"{ROOT}/results/ccg/ccg_per_backbone.tsv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(ok[0].keys()), delimiter="\t")
        w.writeheader(); [w.writerow(R) for R in rows]
    print("\n".join(lines))


if __name__ == "__main__":
    main()
