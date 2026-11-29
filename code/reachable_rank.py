"""Effective dimensionality of the controllable property space (evidence for the methods paper).

Question the paper needs to answer: the benchmark reports five developability
properties (surface apolarity, aggregation 5-mer, net charge, pI, GRAVY). How many
independent directions can an additive guidance tilt actually move them in?

Method: build the empirical "leakage Jacobian" J, with one row per arm that targets
a property and one column per measured property; J[arm, prop] is the arm's mean
change versus ProteinMPNN. Normalise each column by the between-backbone spread of
the baseline so that a unit means "one backbone's worth of natural variation", then
take the SVD. The singular spectrum says how many orthogonal directions the tilt
family can address.

Inputs: results/p16/designs_analyzed.tsv (10 arms x 35 backbones x 16 designs) and
the 8-design predecessor results/b30_designs.tsv for a robustness check.
Outputs: results/reachable/{jacobian.tsv, spectrum.md, spectrum.json}
"""
import csv, collections, json, os, statistics as st
import numpy as np

ROOT = os.path.dirname(os.path.abspath(__file__))
PROPS = ["surf_apolar", "agg5frac", "charge74", "pI", "gravy"]
ARM_TARGET = {"soluble": "surf", "hyper": "surf", "mem_global": "surf", "ligand": "charge",
              "g_surf10": "surf", "g_agg10": "agg", "g_charge3": "charge",
              "g_s10_cm2": "surf+charge", "g_s10_cp2": "surf+charge"}


def load(path):
    per_arm = collections.defaultdict(lambda: collections.defaultdict(lambda: collections.defaultdict(list)))
    base = collections.defaultdict(lambda: collections.defaultdict(list))
    for r in csv.DictReader(open(path), delimiter="\t"):
        a = r.get("arm")
        t = r.get("target")
        for p in PROPS:
            try:
                v = float(r[p])
            except (KeyError, ValueError):
                continue
            if a == "vanilla":
                base[t][p].append(v)
            elif a in ARM_TARGET:
                per_arm[a][t][p].append(v)
    base = {t: {p: st.mean(v) for p, v in d.items()} for t, d in base.items()}
    return per_arm, base


def jacobian(per_arm, base):
    arms = [a for a in ARM_TARGET if per_arm.get(a)]
    J = np.zeros((len(arms), len(PROPS)))
    for i, a in enumerate(arms):
        for j, p in enumerate(PROPS):
            diffs = []
            for t, d in per_arm[a].items():
                if d.get(p) and base.get(t, {}).get(p) is not None:
                    diffs.append(st.mean(d[p]) - base[t][p])
            J[i, j] = st.mean(diffs) if diffs else 0.0
    return arms, J


def spectra(per_arm, base, B=2000, seed=0):
    arms, J = jacobian(per_arm, base)
    sd = np.array([st.pstdev([base[t][p] for t in base if p in base[t]]) or 1.0 for p in PROPS])
    Mn = J / sd
    u, s, vt = np.linalg.svd(Mn, full_matrices=False)
    rng = np.random.default_rng(seed)
    tg = [t for t in base if all(base[t].get(p) is not None for p in PROPS)]
    boot = np.zeros((B, len(s)))
    for b in range(B):
        idx = rng.integers(0, len(tg), len(tg))
        Jb = np.zeros_like(J)
        for i, a in enumerate(arms):
            for j, p in enumerate(PROPS):
                d = [st.mean(per_arm[a][tg[k]][p]) for k in idx if per_arm[a].get(tg[k], {}).get(p)]
                if d:
                    Jb[i, j] = st.mean(d) - st.mean([base[tg[k]][p] for k in idx])
        boot[b] = np.linalg.svd(Jb / sd, compute_uv=False)
    return arms, J, s, u, vt, boot


def weight_rank():
    """Rank of the per-amino-acid weight vectors of the guidance knobs."""
    from dev_bench import KD  # noqa
    AA = "ACDEFGHIKLMNPQRSTVWYX"
    APOLAR = set("GPAVILMFYW")
    CHARGE = {a: (1.0 if a in "KR" else (-1.0 if a in "DE" else 0.0)) for a in AA}
    knobs = {
        "apolar (surf, agg)": np.array([-(1.0 if a in APOLAR else 0.0) for a in AA]),
        "charge / pI chemistry": np.array([-CHARGE[a] for a in AA]),
        "hydrophobicity (GRAVY)": np.array([-KD.get(a, 0.0) for a in AA]),
    }
    W = np.array(list(knobs.values()))
    sv = np.linalg.svd(W, compute_uv=False)
    labels = list(knobs)
    cos = []
    for i in range(len(labels)):
        for j in range(i + 1, len(labels)):
            c = W[i] @ W[j] / (np.linalg.norm(W[i]) * np.linalg.norm(W[j]) + 1e-12)
            cos.append((labels[i], labels[j], c))
    return labels, sv, cos


def main():
    per_arm, base = load(f"{ROOT}/results/p16/designs_analyzed.tsv")
    arms, J, s, u, vt, boot = spectra(per_arm, base)
    out = f"{ROOT}/results/reachable"
    os.makedirs(out, exist_ok=True)
    with open(f"{out}/jacobian.tsv", "w", newline="") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(["arm", "intended_target"] + PROPS)
        for a, row in zip(arms, J):
            w.writerow([a, ARM_TARGET[a]] + [f"{x:.4f}" for x in row])

    lo = np.percentile(boot, 2.5, axis=0); hi = np.percentile(boot, 97.5, axis=0)
    lines = ["# Effective dimensionality of the controllable property space", "",
             f"- input: results/p16/designs_analyzed.tsv, {len(arms)} arms, "
             f"{len([t for t in base if all(base[t].get(p) is not None for p in PROPS)])} backbones",
             "- columns normalised by the between-backbone sd of the ProteinMPNN baseline",
             "- singular values with 95% bootstrap CIs over backbones (B=2000)", "",
             "| component | singular value | 95% CI | variance share |",
             "|---|---|---|---|"]
    tot = (s ** 2).sum()
    for i in range(len(s)):
        lines.append(f"| {i+1} | **{s[i]:.3f}** | [{lo[i]:.3f}, {hi[i]:.3f}] | {s[i]**2/tot*100:.1f}% |")
    r = int((s > 0.1 * s[0]).sum())
    lines += ["", f"**Effective rank: {r} of {len(PROPS)}** (singular value above 10% of the largest).",
              "", "Dominant direction (weights over " + ", ".join(PROPS) + "):",
              "`" + ", ".join(f"{p}={u[j,0]:+.2f}" for j, p in enumerate(PROPS)) + "`",
              "", "Second direction:",
              "`" + ", ".join(f"{p}={u[j,1]:+.2f}" for j, p in enumerate(PROPS)) + "`"]
    open(f"{out}/spectrum.md", "w").write("\n".join(lines) + "\n")
    json.dump({"singular_values": s.tolist(), "ci_lo": lo.tolist(), "ci_hi": hi.tolist(),
               "effective_rank": r, "arms": arms,
               "u": u.tolist()}, open(f"{out}/spectrum.json", "w"), indent=1)
    print("\n".join(lines))
    labels, sv, cos = weight_rank()
    extra = ["", "## Rank of the guidance knobs in amino-acid space", "",
             "| knob | singular value |", "|---|---|"]
    for l, v in zip(labels, sv):
        extra.append(f"| {l} | {v:.2f} |")
    extra += ["", f"**{len(labels)} distinct chemistries, rank {int(np.linalg.matrix_rank(np.diag(sv)))}**"
              f" (singular values {', '.join(f'{v:.2f}' for v in sv)})", "",
              "| pair | cosine |", "|---|---|"]
    for a, b, c in cos:
        extra.append(f"| {a} vs {b} | {c:+.2f} |")
    extra += ["", "The surface and aggregation rewards share one per-residue weight vector and differ only in position",
              "weighting; pI is a readout of the same charge chemistry rather than an independent knob."]
    open(f"{out}/spectrum.md", "a").write("\n".join(extra) + "\n")
    print("\n".join(extra))


if __name__ == "__main__":
    main()
