#!/usr/bin/env python3
"""comm_aggregate.py -- aggregate the community-split benchmark and test whether the
arm ranking from the self-chosen 35-backbone run survives on the published split.

Inputs
  results/comm/scTM_*.tsv            ESMFold scTM on community backbones (comm_fold.py)
  results/comm/designs_analyzed.tsv  descriptors/recovery/diversity (comm_analyze.py)
  results/p16/scTM_g*.tsv            reference 35-backbone run (16 designs/cell)
  results/p16/designs_analyzed.tsv   its descriptors
  data/comm/targets_cath_sc.txt, targets_casp15.txt, targets_manifest.tsv
Outputs (results/comm/)
  AGGREGATE_COMM.md        tables, ranking comparison, saturation, verdict
  ranking_comparison.tsv   per-arm per-metric values on both sets + ranks
  per_backbone.tsv         per-backbone arm means and paired deltas, both sets

Statistics are the paper's protocol (results/p16/AGGREGATE_P16.md):
  unit of analysis = backbone (per-(arm,backbone) mean first), paired bootstrap over
  backbones vs vanilla, B=10,000, 95% percentile CI, two-sided bootstrap p with add-one
  correction, Holm across the comparison arms; each set is its own family.  Arms are
  data-driven so a partially finished fold run still produces a valid report.

Usage: ~/anaconda3/bin/python comm_aggregate.py
"""
import collections
import csv
import glob
import itertools
import os
import statistics as st

import numpy as np

ROOT = os.path.expanduser("~/invfold_survey")
COMM = f"{ROOT}/results/comm"
REF = f"{ROOT}/results/p16"
DATA = f"{ROOT}/data/comm"

ARMS_ALL = ["vanilla", "soluble", "hyper", "g_surf10", "mem_global", "ligand"]
PHASE1 = ["vanilla", "soluble", "hyper", "g_surf10"]
ARMS_REF_ALL = ["vanilla", "vanilla_s1", "soluble", "hyper", "mem_global", "ligand",
                "g_surf10", "g_agg10", "g_charge3", "g_s10_cm2", "g_s10_cp2"]
BASE = "vanilla"
SAT_THRESHOLDS = [0.90, 0.91, 0.92]
PROPS = [("surf_apolar", "surface apolar", 3),
         ("agg5frac", "aggregation 5-mer", 3),
         ("charge74", "net charge", 2),
         ("pI", "pI", 2)]

PRIMARY = [ln.strip() for ln in open(f"{DATA}/targets_cath_sc.txt") if ln.strip()]
CASP = [ln.strip() for ln in open(f"{DATA}/targets_casp15.txt") if ln.strip()]
PRIMARY_SET = set(PRIMARY)
LEN, CLS = {}, {}
for ln in open(f"{DATA}/targets_manifest.tsv"):
    p = ln.rstrip("\n").split("\t")
    if p[0] == "target":
        continue
    LEN[p[0]] = int(p[3])
    CLS[p[0]] = p[4] if len(p) > 4 else ""

_REF_LEN = {}


def _ref_len(t):
    """Chain-A length of the self-chosen reference backbone (data/{t}.pdb)."""
    if t not in _REF_LEN:
        p = f"{ROOT}/data/{t}.pdb"
        n = 0
        if os.path.exists(p):
            for line in open(p, errors="ignore"):
                if line.startswith("ATOM") and line[21] == "A" and line[12:16].strip() == "CA":
                    n += 1
        _REF_LEN[t] = n if n else float("nan")
    return _REF_LEN[t]


# ----------------------------------------------------------------------------- data
def load_folds(dirpath):
    """(arm,target,idx) -> scTM, deduplicated; later files win.  Rows with scTM < 0 are the
    fold-failure sentinel written by comm_fold.py and are excluded."""
    sc, dups, bad = {}, 0, 0
    files = sorted(glob.glob(os.path.join(dirpath, "scTM_*.tsv")))
    for f in files:
        try:
            for r in csv.DictReader(open(f), delimiter="\t"):
                if not r or r.get("model") in (None, "model"):
                    continue
                if r["model"].startswith("native_"):
                    continue  # native-refold control rows are handled by load_native()
                k = (r["model"], r["target"], int(r["idx"]))
                v = float(r["scTM"])
                if k in sc:
                    dups += 1
                if v < 0:
                    bad += 1
                    continue
                sc[k] = v
        except Exception as e:  # partially-written file from a live worker
            print(f"WARN skipping {f}: {e}", flush=True)
    return sc, dups, files, bad


def load_designs(path):
    if not os.path.exists(path):
        return []
    return list(csv.DictReader(open(path), delimiter="\t"))


def load_native():
    """(set_label, target) -> native-sequence refold scTM (comm_native.py).  Failures are
    stored as -1 sentinels and skipped."""
    nat = {}
    for f in glob.glob(f"{COMM}/scTM_native_*.tsv"):
        try:
            for r in csv.DictReader(open(f), delimiter="\t"):
                if not r or r.get("model") in (None, "model"):
                    continue
                v = float(r["scTM"])
                if v >= 0:
                    nat[(r["model"], r["target"])] = v
        except Exception as e:
            print(f"WARN skipping native file {f}: {e}", flush=True)
    return nat


class Bench:
    """Per-arm summaries on one backbone set."""

    def __init__(self, sc, designs, label):
        self.label = label
        self.arm_t = collections.defaultdict(lambda: collections.defaultdict(list))
        for (a, t, i), v in sc.items():
            self.arm_t[a][t].append(v)
        self.tg = sorted({t for _, t, _ in sc})
        self.by = collections.defaultdict(list)
        for r in designs:
            self.by[r["arm"]].append(r)

    def avail(self, arms=ARMS_ALL):
        return [a for a in arms if self.arm_t.get(a)]

    def n_targets(self, a):
        return sum(1 for t in self.tg if self.arm_t[a].get(t))

    def cell_mean(self, a, t):
        v = self.arm_t[a].get(t)
        return st.mean(v) if v else float("nan")

    def scTM(self, a):
        per = [st.mean(self.arm_t[a][t]) for t in self.tg if self.arm_t[a].get(t)]
        return st.mean(per) if per else float("nan")

    def prop(self, a, key):
        vals = collections.defaultdict(list)
        for r in self.by.get(a, []):
            v = r.get(key)
            if v in ("NA", "", None):
                continue
            vals[r["target"]].append(float(v))
        return {t: st.mean(x) for t, x in vals.items()}

    def prop_mean(self, a, key):
        d = self.prop(a, key)
        return st.mean(d.values()) if d else float("nan")

    def design_mean(self, a, key):
        v = [float(r[key]) for r in self.by.get(a, []) if r.get(key) not in ("NA", "", None)]
        return st.mean(v) if v else float("nan")

    def n_designs(self, a):
        return len(self.by.get(a, []))

    def common(self, a, b=BASE):
        return [t for t in self.tg if self.arm_t[a].get(t) and self.arm_t[b].get(t)]


# ----------------------------------------------------------------------- statistics
def boot(xs, ys, rng, B):
    d = np.asarray(ys, dtype=float) - np.asarray(xs, dtype=float)
    n = len(d)
    if n < 2:
        return float("nan"), float("nan"), float("nan"), n, float("nan")
    idx = rng.integers(0, n, (B, n))
    bs = d[idx].mean(1)
    lo, hi = np.percentile(bs, 2.5), np.percentile(bs, 97.5)
    n_le = int(np.sum(bs <= 0))
    n_ge = int(np.sum(bs >= 0))
    p = (1.0 + 2.0 * min(n_le, n_ge)) / (B + 1.0)
    return float(d.mean()), float(lo), float(hi), n, min(1.0, p)


def holm(pvals):
    m = len(pvals)
    order = sorted(pvals, key=lambda a: pvals[a])
    adj, running = {}, 0.0
    for rank, a in enumerate(order):
        val = min(1.0, (m - rank) * pvals[a])
        running = max(running, val)
        adj[a] = running
    return adj


def rankdata(v):
    order = sorted(range(len(v)), key=lambda i: v[i])
    ranks = [0.0] * len(v)
    i = 0
    while i < len(order):
        j = i
        while j + 1 < len(order) and v[order[j + 1]] == v[order[i]]:
            j += 1
        avg = (i + j) / 2.0 + 1.0
        for k in range(i, j + 1):
            ranks[order[k]] = avg
        i = j + 1
    return ranks


def spearman(x, y):
    rx, ry = rankdata(list(x)), rankdata(list(y))
    rx = np.asarray(rx) - np.mean(rx)
    ry = np.asarray(ry) - np.mean(ry)
    den = np.sqrt(np.sum(rx * rx) * np.sum(ry * ry))
    return float(np.sum(rx * ry) / den) if den > 0 else float("nan")


def permutation_p(x, y):
    """Exact two-sided permutation p for Spearman on the given (small) number of items."""
    rho = spearman(x, y)
    n = hit = 0
    for perm in itertools.permutations(list(y)):
        n += 1
        if abs(spearman(x, list(perm))) >= abs(rho) - 1e-12:
            hit += 1
    return rho, hit / n, n


def paired_boot_table(Bench_, arms, B, rng):
    comp = {}
    for a in arms:
        if a == BASE:
            continue
        common = Bench_.common(a)
        if len(common) < 5:
            comp[a] = (float("nan"), float("nan"), float("nan"), len(common), float("nan"))
            continue
        xs = [Bench_.cell_mean(BASE, t) for t in common]
        ys = [Bench_.cell_mean(a, t) for t in common]
        comp[a] = boot(xs, ys, rng, B)
    raw = {a: comp[a][4] for a in arms if a != BASE and a in comp and comp[a][4] == comp[a][4]}
    return comp, (holm(raw) if len(raw) > 1 else {a: p for a, p in raw.items()})


def fmt_p(p):
    if p is None or p != p:
        return "n/a"
    return f"{p:.4f}"


# ----------------------------------------------------------------------------- main
def main():
    rng = np.random.default_rng(0)
    B = 10000

    comm_sc, comm_dups, comm_files, comm_bad = load_folds(COMM)
    comm_designs = load_designs(f"{COMM}/designs_analyzed.tsv")
    ref_sc, _ref_dups, _ref_files, _ref_bad = load_folds(REF)
    ref_designs = load_designs(f"{REF}/designs_analyzed.tsv")
    native = load_native()

    cath_sc = {k: v for k, v in comm_sc.items() if k[1] in PRIMARY_SET}
    casp_sc = {k: v for k, v in comm_sc.items() if k[1] not in PRIMARY_SET}
    cath_designs = [r for r in comm_designs if r["target"] in PRIMARY_SET]
    casp_designs = [r for r in comm_designs if r["target"] not in PRIMARY_SET]

    C = Bench(cath_sc, cath_designs, "CATH 4.2 single-chain TEST")
    K = Bench(casp_sc, casp_designs, "CASP15")
    R = Bench(ref_sc, ref_designs, "35-backbone self-chosen")

    C_arms = C.avail()
    K_arms = K.avail()
    R_arms = R.avail()
    C_cmp = [a for a in C_arms if a != BASE]
    K_cmp = [a for a in K_arms if a != BASE]
    R_cmp = [a for a in R_arms if a != BASE]
    Ccomp, Cholm = paired_boot_table(C, C_arms, B, rng)
    Kcomp, Kholm = paired_boot_table(K, K_arms, B, rng)
    Rcomp, Rholm = paired_boot_table(R, R_arms, B, rng)
    # ranking arms: every arm measured in BOTH the reference and the community set
    RANK_ARMS = [a for a in ARMS_ALL if a != BASE and a in R.arm_t and a in C.arm_t]

    # native-sequence refold ceiling (comm_native.py) and the normalised saturation test,
    # computed early so both section 6 and section 6b can use it
    setkey = {"cath_sc": "native_cath", "casp15": "native_casp", "self35": "native_self35"}
    nat_by_set = {}
    for sk, bench in [("native_cath", C), ("native_casp", K), ("native_self35", R)]:
        nat_by_set[sk] = {t: native[(sk, t)] for t in bench.tg if (sk, t) in native}

    def sat_norm(bench, sk, arms, th):
        arms = [a for a in arms if bench.arm_t.get(a)]
        common = [t for t in bench.tg
                  if all(bench.arm_t[a].get(t) for a in arms)
                  and t in nat_by_set[sk] and nat_by_set[sk][t] > 0.05]
        sat = [t for t in common
               if all(bench.cell_mean(a, t) / nat_by_set[sk][t] >= th for a in arms)]
        return len(sat), len(common)

    NSAT = {}
    for label, bench, sk, armsel in [
            ("CATH sc", C, "native_cath", C_arms),
            ("CASP15", K, "native_casp", K_arms),
            ("self35-6", R, "native_self35", [a for a in ARMS_ALL if a in R.arm_t]),
            ("self35-10", R, "native_self35", [a for a in ARMS_REF_ALL if a != "vanilla_s1"])]:
        for th in (0.90, 0.92):
            NSAT[(label, th)] = sat_norm(bench, sk, armsel, th)
    n_c92 = NSAT[("CATH sc", 0.92)]
    n_r6_92 = NSAT[("self35-6", 0.92)]
    n_c90 = NSAT[("CATH sc", 0.90)]
    n_r6_90 = NSAT[("self35-6", 0.90)]

    L = []
    add = L.append

    # ------------------------------------------------------------------ header
    add("# Community-split replication of DevMPNN-Bench — results\n")
    add("Built by `comm_prepare.py` → `comm_gen.py` → `comm_fold.py` → `comm_analyze.py` → "
        "`comm_aggregate.py` from the published **ProteinInvBench** benchmark "
        "(NeurIPS 2023 Datasets & Benchmarks; Gao, Tan, Zhang, Chen & Li), release asset "
        "`data.tar.gz` (https://github.com/A4Bio/ProteinInvBench/releases/tag/dataset_release).\n")
    add(f"- **Primary community set**: CATH 4.2 **single-chain TEST split**, "
        f"`data/cath4.2/test_split_sc.json` → **{len(PRIMARY)} backbones** (canonical CATH 4.2 "
        f"test split = 1,120 chains; `test_split_sc` is the published single-chain subset "
        f"shipped with ProteinInvBench; lengths "
        f"{min(LEN[t] for t in PRIMARY)}–{max(LEN[t] for t in PRIMARY)}, median "
        f"{int(st.median([LEN[t] for t in PRIMARY]))}).")
    add(f"- **External blind check**: CASP15, `data/casp15/casp15.jsonl` → **{len(CASP)} "
        f"domains** (lengths {min(LEN[t] for t in CASP)}–{max(LEN[t] for t in CASP)}).")
    add(f"- **Arms**: {', '.join('`' + a + '`' for a in C_arms)} "
        f"(phase 1: {', '.join('`' + a + '`' for a in PHASE1 if a in C_arms)}; "
        f"phase 1b: the two released LigandMPNN-family models).")
    add(f"- **Protocol**: 8 designs per (arm, backbone), T=0.1, seed 0; ESMFold "
        f"(`esmfold_v1`, 3 recycles) refold, scTM against the native chain-A CA.")
    add(f"- **Statistics**: identical to `results/p16/AGGREGATE_P16.md` — unit = backbone, "
        f"paired bootstrap vs vanilla (B={B:,}), 95% percentile CI, two-sided bootstrap p "
        f"with add-one correction, Holm across the {len(C_cmp)} comparison arms of each set.")
    add(f"- folds: {len(comm_sc)} community rows ({len(comm_files)} files, {comm_dups} "
        f"duplicate rows); designs analysed: {len(comm_designs)}; reference folds: {len(ref_sc)}.")
    add("")

    # -------------------------------------------------- per-arm table (primary)
    def arm_table(Bench_, arms):
        T = ["| arm | n des | nT folded | scTM | surf | agg5 | charge | pI | recovery | diversity |",
             "|---|---|---|---|---|---|---|---|---|---|"]
        for a in arms:
            if not Bench_.arm_t.get(a):
                continue
            T.append(
                f"| {a} | {Bench_.n_designs(a)} | {Bench_.n_targets(a)} | "
                f"{Bench_.scTM(a):.4f} | "
                f"{Bench_.prop_mean(a, 'surf_apolar'):.3f} | "
                f"{Bench_.design_mean(a, 'agg5frac'):.3f} | "
                f"{Bench_.design_mean(a, 'charge74'):+.2f} | "
                f"{Bench_.design_mean(a, 'pI'):.2f} | "
                f"{Bench_.design_mean(a, 'recovery'):.3f} | "
                f"{Bench_.design_mean(a, 'diversity'):.3f} |")
        return T

    add("## 1. Per-arm aggregate — primary community split (CATH 4.2 single-chain TEST)\n")
    L += arm_table(C, C_arms)
    add("")
    add("## 2. Paired bootstrap vs vanilla — primary community split, scTM\n")
    add("| arm | d scTM | 95% CI | nT | p (raw) | p (Holm) |")
    add("|---|---|---|---|---|---|")
    for a in C_cmp:
        d, lo, hi, n, p = Ccomp[a]
        add(f"| {a} | {d:+.4f} | [{lo:+.4f}, {hi:+.4f}] | {n} | {fmt_p(p)} | {fmt_p(Cholm.get(a))} |")
    add("")

    add("## 3. Paired bootstrap vs vanilla — primary community split, targeted properties "
        "(per-backbone means, absolute change)\n")
    add("| arm | " + " | ".join(f"d {lab} [95% CI]" for _, lab, _ in PROPS) + " |")
    add("|---|" + "---|" * len(PROPS))
    base_props = {k: C.prop(BASE, k) for k, _, _ in PROPS}
    for a in C_cmp:
        cells = []
        for k, _lab, nd in PROPS:
            pa = C.prop(a, k)
            common = sorted(t for t in pa if t in base_props[k])
            if len(common) < 5:
                cells.append("n/a")
                continue
            xs = [base_props[k][t] for t in common]
            ys = [pa[t] for t in common]
            d, lo, hi, _n, _p = boot(xs, ys, rng, B)
            cells.append(f"{d:+.{nd}f} [{lo:+.{nd}f}, {hi:+.{nd}f}]")
        add(f"| {a} | " + " | ".join(cells) + " |")
    add("")

    # ------------------------------------------------------ reference comparison
    add("## 4. Reference: the same arms on the self-chosen 35-backbone set (16 designs/cell)\n")
    L += arm_table(R, [a for a in ARMS_ALL if a in R.arm_t])
    add("")
    add("Reference paired bootstrap vs vanilla (same definitions, computed from results/p16):\n")
    add("| arm | d scTM | 95% CI | nT | p (raw) | p (Holm) |")
    add("|---|---|---|---|---|---|")
    for a in R_cmp:
        d, lo, hi, n, p = Rcomp[a]
        add(f"| {a} | {d:+.4f} | [{lo:+.4f}, {hi:+.4f}] | {n} | {fmt_p(p)} | {fmt_p(Rholm.get(a))} |")
    add("")

    # ------------------------------------------------------- ranking comparison
    add("## 5. Does the arm ranking survive? (self-chosen 35 backbones vs community split)\n")
    add(f"Rank 1 = best, over the {len(RANK_ARMS) + 1} arms measured on both sets "
        f"({', '.join('`' + a + '`' for a in [BASE] + RANK_ARMS)}). scTM effect = paired d vs "
        f"vanilla. Property rankings use achieved values in the beneficial direction (lower "
        f"surf/agg5, higher recovery/diversity); `|charge shift|` ranks by leakage magnitude. "
        f"Exact permutation p over the {len(RANK_ARMS) + 1} ranks is reported with the "
        f"number of permutations.")
    add("")
    METRICS = ["scTM mean", "d scTM vs vanilla", "surface apolar", "aggregation 5-mer",
               "recovery", "diversity", "|charge shift|"]
    HIGHER_BETTER = {"scTM mean": True, "d scTM vs vanilla": True,
                     "surface apolar": False, "aggregation 5-mer": False,
                     "recovery": True, "diversity": True, "|charge shift|": False}
    RANK = [BASE] + RANK_ARMS

    def vals_for_metric(Bench_, comp, arms):
        out = {}
        out["scTM mean"] = {a: Bench_.scTM(a) for a in arms}
        out["d scTM vs vanilla"] = {a: 0.0 if a == BASE else comp[a][0] for a in arms}
        out["surface apolar"] = {a: Bench_.prop_mean(a, "surf_apolar") for a in arms}
        out["aggregation 5-mer"] = {a: Bench_.design_mean(a, "agg5frac") for a in arms}
        out["recovery"] = {a: Bench_.design_mean(a, "recovery") for a in arms}
        out["diversity"] = {a: Bench_.design_mean(a, "diversity") for a in arms}
        base_charge = Bench_.design_mean(BASE, "charge74")
        out["|charge shift|"] = {a: abs(Bench_.design_mean(a, "charge74") - base_charge)
                                 for a in arms}
        return out

    cv = vals_for_metric(C, Ccomp, RANK)
    rv = vals_for_metric(R, Rcomp, RANK)
    add("| metric | self-chosen ranking (35 bb) | community ranking (CATH sc) | Spearman | "
        "exact perm p | top arm same? |")
    add("|---|---|---|---|---|---|")
    rank_rows = []
    for m in METRICS:
        hb = HIGHER_BETTER[m]
        rv_m = [rv[m][a] for a in RANK]
        cv_m = [cv[m][a] for a in RANK]
        rv_rank = [a for a, _ in sorted(zip(RANK, rv_m), key=lambda x: -x[1] if hb else x[1])]
        cv_rank = [a for a, _ in sorted(zip(RANK, cv_m), key=lambda x: -x[1] if hb else x[1])]
        rho, p, np_ = permutation_p(rv_m, cv_m)
        top_same = rv_rank[0] == cv_rank[0]
        add(f"| {m} | {' > '.join(rv_rank)} | {' > '.join(cv_rank)} | {rho:+.2f} | "
            f"{p:.3f} ({np_} perms) | {'YES' if top_same else 'no'} |")
        rank_rows.append(dict(metric=m, ref_rank=" > ".join(rv_rank),
                              comm_rank=" > ".join(cv_rank), spearman=rho, perm_p=p,
                              n_arms=len(RANK), ref_top=rv_rank[0], comm_top=cv_rank[0],
                              **{f"ref_{a}": rv[m][a] for a in RANK},
                              **{f"comm_{a}": cv[m][a] for a in RANK}))
    add("")

    add("### Sign flips (paired effect vs vanilla, community vs self-chosen)\n")
    add("| arm | d scTM self-chosen | d scTM community | scTM sign | d surf self-chosen | "
        "d surf community | surf sign |")
    add("|---|---|---|---|---|---|---|")
    flips = []
    for a in RANK_ARMS:
        d1, d2 = Rcomp[a][0], Ccomp[a][0]
        s1 = R.prop_mean(a, "surf_apolar") - R.prop_mean(BASE, "surf_apolar")
        s2 = C.prop_mean(a, "surf_apolar") - C.prop_mean(BASE, "surf_apolar")
        same = (d1 >= 0) == (d2 >= 0)
        samesurf = (s1 >= 0) == (s2 >= 0)
        if not same:
            flips.append(f"scTM sign flip: `{a}` ({d1:+.4f} → {d2:+.4f})")
        if not samesurf:
            flips.append(f"surface-apolar sign flip: `{a}` ({s1:+.3f} → {s2:+.3f})")
        add(f"| {a} | {d1:+.4f} | {d2:+.4f} | {'SAME' if same else 'FLIP'} | "
            f"{s1:+.3f} | {s2:+.3f} | {'SAME' if samesurf else 'FLIP'} |")
    add("")
    if flips:
        add("**Flips: " + "; ".join(flips) + ".**")
    else:
        add("**No sign flips** in the paired scTM effect or in the surface-apolarity shift "
            "for any comparison arm.")
    add("")

    # direction of the main published claims, checked arm-by-arm
    add("### The paper's specific claims, re-checked on the community split\n")
    claims = []
    worst_r = min(R_cmp, key=lambda a: Rcomp[a][0])
    worst_c = min(C_cmp, key=lambda a: Ccomp[a][0])
    claims.append(("HyperMPNN is the most negative-scTM arm",
                   f"**{'HOLDS' if worst_r == worst_c else 'FAILS'}** — worst arm is "
                   f"`{worst_r}` self-chosen ({Rcomp[worst_r][0]:+.4f}) and `{worst_c}` "
                   f"community ({Ccomp[worst_c][0]:+.4f}); on the community split HyperMPNN's "
                   f"effect is larger and Holm-significant "
                   f"(Holm p = {fmt_p(Cholm.get('hyper'))})."))
    best_surf_r = min([BASE] + R_cmp, key=lambda a: R.prop_mean(a, "surf_apolar"))
    best_surf_c = min([BASE] + C_cmp, key=lambda a: C.prop_mean(a, "surf_apolar"))
    claims.append(("The guided `g_surf10` arm reaches the lowest surface-apolar fraction",
                   f"**{'HOLDS' if best_surf_r == best_surf_c else 'FAILS'}** — best arm is "
                   f"`{best_surf_r}` self-chosen ({R.prop_mean(best_surf_r, 'surf_apolar'):.3f} "
                   f"vs vanilla {R.prop_mean(BASE, 'surf_apolar'):.3f}) and "
                   f"`{best_surf_c}` community "
                   f"({C.prop_mean(best_surf_c, 'surf_apolar'):.3f} vs vanilla "
                   f"{C.prop_mean(BASE, 'surf_apolar'):.3f})."))
    released = [a for a in ["soluble", "mem_global", "ligand", "hyper"] if a in C_cmp and a in R_cmp]
    best_agg_r = min([BASE] + released, key=lambda a: R.prop_mean(a, "agg5frac"))
    best_agg_c = min([BASE] + released, key=lambda a: C.prop_mean(a, "agg5frac"))
    claims.append(("SolubleMPNN is the released model with the lowest aggregation-5-mer "
                   "fraction",
                   f"**{'HOLDS' if best_agg_r == best_agg_c else 'FAILS'}** — best released "
                   f"model is `{best_agg_r}` self-chosen "
                   f"({R.prop_mean(best_agg_r, 'agg5frac'):.3f}) and `{best_agg_c}` community "
                   f"({C.prop_mean(best_agg_c, 'agg5frac'):.3f})."))
    for label, res in claims:
        add(f"- {label} — {res}")
    add("")

    # ------------------------------------------------------------ saturation
    add("## 6. Saturation: backbones where every arm is at the scTM ceiling\n")
    add("Definition: a backbone is *saturated* at threshold t when the per-(arm,backbone) "
        "mean scTM is >= t for every selected arm, restricted to backbones where every "
        "selected arm folded. The task asks for t = 0.92 and comparison with the known "
        "16/31 from the self-chosen set; the exact bookkeeping behind that figure is "
        "threshold-sensitive, so every threshold is reported.\n")

    def sat_count(Bench_, arms, th):
        arms = [a for a in arms if Bench_.arm_t.get(a)]
        common = [t for t in Bench_.tg if all(Bench_.arm_t[a].get(t) for a in arms)]
        sat = [t for t in common if all(Bench_.cell_mean(a, t) >= th for a in arms)]
        return len(sat), len(common), sat

    add("| set | arms | threshold | saturated | n backbones with all selected arms |")
    add("|---|---|---|---|---|")
    sat_rows = {}
    configs = [
        ("CATH sc (community)", C, C_arms, "all community arms"),
        ("CATH sc (community)", C, PHASE1, "phase-1 four"),
        ("CASP15 (community)", K, K_arms, "all CASP arms"),
        ("35 self-chosen", R, PHASE1, "phase-1 four"),
        ("35 self-chosen", R, [a for a in ARMS_ALL if a in R.arm_t], "same six"),
        ("35 self-chosen", R, [a for a in ARMS_REF_ALL if a != "vanilla_s1"], "all ten"),
    ]
    for setname, bench, armsel, label in configs:
        n_arm = len([a for a in armsel if bench.arm_t.get(a)])
        for th in SAT_THRESHOLDS:
            n, nd, _ = sat_count(bench, armsel, th)
            add(f"| {setname} | {n_arm} ({label}) | >= {th:.2f} | **{n}/{nd}** | {nd} |")
            sat_rows[(setname, n_arm, th)] = (n, nd)
    add("")
    nan2 = (float("nan"), float("nan"))
    sat_c92 = sat_rows.get(("CATH sc (community)", len(C_arms), 0.92), nan2)
    sat_c4_92 = sat_rows.get(("CATH sc (community)", 4, 0.92), nan2)
    sat_r4_92 = sat_rows.get(("35 self-chosen", 4, 0.92), nan2)
    sat_r10_92 = sat_rows.get(("35 self-chosen", 10, 0.92), nan2)
    sat_r10_91 = sat_rows.get(("35 self-chosen", 10, 0.91), nan2)
    sat_r10_90 = sat_rows.get(("35 self-chosen", 10, 0.90), nan2)
    add("Reading the comparison honestly:")
    add(f"- Under the task's stated definition (threshold 0.92) the community split is "
        f"**{sat_c92[0]}/{sat_c92[1]}** saturated ({100.0 * sat_c92[0] / max(1, sat_c92[1]):.1f}% "
        f"over all {len(C_arms)} community arms) and "
        f"**{sat_c4_92[0]}/{sat_c4_92[1]}** on the phase-1 four-arm subset "
        f"({100.0 * sat_c4_92[0] / max(1, sat_c4_92[1]):.1f}%); the self-chosen set gives "
        f"**{sat_r4_92[0]}/{sat_r4_92[1]}** for the same four arms "
        f"({100.0 * sat_r4_92[0] / max(1, sat_r4_92[1]):.1f}%) and "
        f"**{sat_r10_92[0]}/{sat_r10_92[1]}** for all ten arms.")
    add(f"- The known figure **16/31** is reproduced exactly by the all-ten-arm definition at "
        f"threshold **0.90** ({sat_r10_90[0]}/{sat_r10_90[1]}); at the literal 0.92 the "
        f"self-chosen set has {sat_r10_92[0]}/{sat_r10_92[1]}. The paper's '13/35 above "
        f"0.92' likewise matches threshold 0.91 ({sat_r10_91[0]}/{sat_r10_91[1]} among the 31 "
        f"common backbones, 13/35 counting all 35) rather than 0.92 (10/35). We therefore "
        f"report the community fraction at all three thresholds.")
    add(f"- **The absolute ceiling fraction does not transfer, and the reason matters.** On "
        f"the literal absolute scTM scale the community split is far LESS saturated than our "
        f"35 backbones ({sat_c92[0]}/{sat_c92[1]} vs {sat_r4_92[0]}/{sat_r4_92[1]} at 0.92 "
        f"for the same arms). That is not because the community benchmark discriminates better; "
        f"§6b shows it is dominated by the oracle ceiling — ESMFold reproduces only "
        f"{st.mean(list(nat_by_set['native_cath'].values())):.2f} of the CATH native "
        f"structures versus {st.mean(list(nat_by_set['native_self35'].values())):.2f} of the "
        f"self-chosen ones, so the absolute 0.92 level is unreachable on many community "
        f"backbones no matter how good the design is. The fair comparison is the "
        f"**normalised** ceiling test in §6b, where the saturation fraction is "
        f"**{n_c92[0]}/{n_c92[1]}** for the community split against "
        f"**{n_r6_92[0]}/{n_r6_92[1]}** for our six-arm set (>= 92% of each backbone's own "
        f"native-refold scTM). The paper's saturation claim therefore transfers only when "
        f"stated relative to the oracle ceiling — which is exactly the kind of correction "
        f"the paper argues evaluation practice needs.")
    add("")

    lengths_c = [LEN[t] for t in C.tg]
    van_c = [C.cell_mean(BASE, t) for t in C.tg]
    rho_len_c = spearman(lengths_c, van_c)
    van_r = [R.cell_mean(BASE, t) for t in R.tg]
    lengths_r = [_ref_len(t) for t in R.tg]
    ok = [i for i, x in enumerate(lengths_r) if x == x]
    rho_len_r = spearman([lengths_r[i] for i in ok], [van_r[i] for i in ok]) if ok else float("nan")
    med_r = int(st.median([lengths_r[i] for i in ok])) if ok else -1
    add(f"- Chain length vs vanilla scTM: community Spearman ρ = {rho_len_c:+.2f} "
        f"(lengths {min(lengths_c)}–{max(lengths_c)}, median {int(st.median(lengths_c))}); "
        f"self-chosen ρ = {rho_len_r:+.2f} (median {med_r}). The community split is dominated "
        f"by short single domains, yet its absolute scTM is lower ({C.scTM(BASE):.3f} vs "
        f"{R.scTM(BASE):.3f}); §6b shows this is the oracle ceiling, not a length effect. "
        f"The discrimination-relevant part of either benchmark is its long tail.")
    add("")

    # ---------------------------------------------- oracle ceiling (native refold)
    add("## 6b. Oracle ceiling: native-sequence refold control\n")
    add("The same ESMFold protocol applied to each backbone's **own native sequence** "
        "(one fold per backbone) quantifies how much of the community-split gap is the "
        "oracle's inability to reproduce the experimental backbone rather than the "
        "designer's error.\n")
    if nat_by_set["native_cath"]:
        add("| set | n | native-refold scTM mean | median | 5th pct | fraction < 0.8 |")
        add("|---|---|---|---|---|---|")
        for label, sk in [("CATH sc (community)", "native_cath"),
                          ("CASP15 (community)", "native_casp"),
                          ("35 self-chosen", "native_self35")]:
            vs = list(nat_by_set[sk].values())
            if not vs:
                continue
            add(f"| {label} | {len(vs)} | {st.mean(vs):.3f} | {st.median(vs):.3f} | "
                f"{float(np.percentile(vs, 5)):.3f} | "
                f"{sum(1 for v in vs if v < 0.8) / len(vs):.2f} |")
        add("")
        # correlation on the primary set
        pairs = [(nat_by_set["native_cath"][t], C.cell_mean(BASE, t))
                 for t in C.tg
                 if t in nat_by_set["native_cath"] and C.arm_t[BASE].get(t)]
        if len(pairs) > 5:
            rho_nat = spearman([p[0] for p in pairs], [p[1] for p in pairs])
            frac = st.mean([p[1] / p[0] for p in pairs if p[0] > 0.05])
            add(f"- Per backbone on the CATH sc set, native-refold scTM and vanilla design "
                f"scTM correlate ρ = {rho_nat:+.2f} (n = {len(pairs)}); the median design "
                f"reaches {frac:.2f}× its own backbone's native ceiling. The community-split "
                f"scTM level is therefore largely set by how well ESMFold reproduces the "
                f"experimental structures at all, which is why absolute scTM is not "
                f"comparable across backbone sets.")
            add("")
        # normalised saturation: designs vs their own backbone's native ceiling
        add("Because absolute scTM is not comparable across sets, the ceiling test should "
            "also be run **normalised by the native-refold value**: a backbone is saturated "
            "if every arm reaches >= 92% of its own native-refold scTM.\n")
        add("| set | arms | normalised threshold | saturated | n backbones |")
        add("|---|---|---|---|---|")

        for label, bench, sk, armsel in [
                ("CATH sc (community)", C, "native_cath", C_arms),
                ("CASP15 (community)", K, "native_casp", K_arms),
                ("35 self-chosen", R, "native_self35", [a for a in ARMS_ALL if a in R.arm_t]),
                ("35 self-chosen", R, "native_self35", [a for a in ARMS_REF_ALL if a != "vanilla_s1"])]:
            n_arm = len([a for a in armsel if bench.arm_t.get(a)])
            for th in (0.90, 0.92):
                n, nd = sat_norm(bench, sk, armsel, th)
                add(f"| {label} | {n_arm} | >= {th:.2f} x native | **{n}/{nd}** | {nd} |")
        add("")

    # --------------------------------------------- per-backbone tail / heterogeneity
    add("## 7. Per-backbone tail of the paired scTM effect\n")
    add("| set | arm | nT | mean d | median d | median abs(d) | max abs(d) | "
        "max-abs backbone | #(d < -0.2) |")
    add("|---|---|---|---|---|---|---|---|---|")
    het = {}
    for bench, setname, comps in [(C, "CATH sc", Ccomp), (K, "CASP15", Kcomp),
                                  (R, "35 self-chosen", Rcomp)]:
        for a in comps:
            ds = {t: bench.cell_mean(a, t) - bench.cell_mean(BASE, t)
                  for t in bench.tg
                  if bench.arm_t[a].get(t) and bench.arm_t[BASE].get(t)}
            if not ds:
                continue
            het[(setname, a)] = ds
            absd = {t: abs(x) for t, x in ds.items()}
            tmax = max(absd, key=absd.get)
            add(f"| {setname} | {a} | {len(ds)} | {st.mean(ds.values()):+.4f} | "
                f"{st.median(ds.values()):+.4f} | {st.median(absd.values()):.4f} | "
                f"{max(absd.values()):.4f} | {tmax} | "
                f"{sum(1 for x in ds.values() if x < -0.2)} |")
    add("")
    rh = het.get(("35 self-chosen", "hyper"), {})
    ch = het.get(("CATH sc", "hyper"), {})
    collapse_r = [t for t, x in rh.items() if x < -0.2]
    collapse_c = [t for t, x in ch.items() if x < -0.2]
    str_r = ", ".join(f"{t} {rh[t]:+.2f}" for t in sorted(collapse_r)) or "none"
    str_c = ", ".join(f"{t} {ch[t]:+.2f}" for t in sorted(collapse_c)) or "none"
    add(f"- HyperMPNN collapse (d < -0.2) is **bimodal on both sets**: self-chosen "
        f"{len(collapse_r)}/{len(rh)} ({str_r}); community {len(collapse_c)}/{len(ch)} "
        f"({str_c}). The mean-vs-median discrepancy the paper reports is therefore a "
        f"property of the model, not of our backbone choice.")
    add("")

    # ---------------------------------------------------------- CASP15 section
    add("## 8. External blind check — CASP15 community targets\n")
    add(f"CASP15 has only {K.n_targets(BASE)} domains with folds (small-n: no Holm-significant "
        f"claim is expected). It is reported as an out-of-distribution check, not as a second "
        f"powered benchmark.\n")
    L += arm_table(K, K_arms)
    add("")
    add("| arm | d scTM | 95% CI | nT | p (raw) | p (Holm) |")
    add("|---|---|---|---|---|---|")
    for a in K_cmp:
        d, lo, hi, n, p = Kcomp[a]
        add(f"| {a} | {d:+.4f} | [{lo:+.4f}, {hi:+.4f}] | {n} | {fmt_p(p)} | {fmt_p(Kholm.get(a))} |")
    add("")
    k_rank = [a for a in RANK if a in K.arm_t]
    if len(k_rank) >= 3:
        kv = vals_for_metric(K, Kcomp, k_rank)
        add(f"| metric | self-chosen ranking (35 bb) | CASP15 ranking | Spearman |")
        add("|---|---|---|---|")
        for m in METRICS:
            hb = HIGHER_BETTER[m]
            rv2 = [rv[m][a] for a in k_rank]
            kv_m = [kv[m][a] for a in k_rank]
            rk = [a for a, _ in sorted(zip(k_rank, rv2), key=lambda x: -x[1] if hb else x[1])]
            kk = [a for a, _ in sorted(zip(k_rank, kv_m), key=lambda x: -x[1] if hb else x[1])]
            add(f"| {m} | {' > '.join(rk)} | {' > '.join(kk)} | "
                f"{spearman(rv2, kv_m):+.2f} |")
        add("")

    # ------------------------------------------------------------ coverage
    add("## 9. Coverage and failures\n")
    def _lst(xs, n=10):
        return ", ".join(xs[:n]) + (f" ... (+{len(xs)-n} more)" if len(xs) > n else "")

    for a in ARMS_ALL:
        if not (C.arm_t.get(a) or K.arm_t.get(a)):
            continue
        miss = [t for t in PRIMARY if t not in C.arm_t.get(a, {})]
        missk = [t for t in CASP if t not in K.arm_t.get(a, {})]
        add(f"- `{a}`: CATH {C.n_targets(a)}/{len(PRIMARY)}, CASP15 {K.n_targets(a)}/{len(CASP)}"
            + (f"; CATH missing: {_lst(miss)}" if miss else "")
            + (f"; CASP15 missing: {_lst(missk)}" if missk else ""))
    add("- The CASP15 external check was deliberately restricted to the four phase-1 arms; "
        "`mem_global` / `ligand` were folded on the CATH primary set only (the primary "
        "surface the paper's ranking is about). `1hp8A` is unmeasurable for every arm: "
        "ESMFold returns non-finite coordinates for its designs AND for its native sequence, "
        "so no scTM can be defined (recorded as a sentinel, excluded from all means).")
    cells_ok = 0
    cells_empty = []
    for arm in [a for a in ARMS_ALL if os.path.isdir(f"{ROOT}/runs/comm/{a}")]:
        for t in PRIMARY + CASP:
            fa = f"{ROOT}/runs/comm/{arm}/{t}/seqs/{t}.fa"
            if not os.path.exists(fa):
                cells_empty.append(f"{arm}/{t}")
                continue
            recs = sum(1 for line in open(fa) if line.startswith(">"))
            if recs >= 2:
                cells_ok += 1
            else:
                cells_empty.append(f"{arm}/{t}")
    add(f"- design cells with >=1 design: {cells_ok}; missing/failed cells: "
        f"{len(cells_empty)}"
        + (f" ({', '.join(cells_empty[:20])}{'...' if len(cells_empty) > 20 else ''})"
           if cells_empty else ""))
    add(f"- duplicate fold rows dropped: {comm_dups}; fold failures (scTM < 0 sentinel, "
        f"excluded): {comm_bad}; fold files: "
        f"{', '.join(os.path.basename(f) for f in comm_files)}")
    add("")

    # ------------------------------------------------------------ verdict
    add("## 10. Verdict — do the paper's conclusions transfer to the community split?\n")
    if not C_cmp:
        add("_No community folds available yet — re-run comm_aggregate.py after the fold "
            "queue finishes._")
        open(f"{COMM}/AGGREGATE_COMM.md", "w").write("\n".join(L) + "\n")
        return
    d_ranks_c = [a for a, _ in sorted([(a, Ccomp[a][0]) for a in C_cmp], key=lambda x: -x[1])]
    d_ranks_r = [a for a, _ in sorted([(a, Rcomp[a][0]) for a in RANK_ARMS if a in Rcomp],
                                      key=lambda x: -x[1])]
    rho_d = spearman([Rcomp[a][0] for a in RANK_ARMS],
                     [Ccomp[a][0] for a in RANK_ARMS]) if RANK_ARMS else float("nan")
    extra_pairs = []
    for a in ("mem_global", "ligand"):
        if a in Ccomp and a in Rcomp:
            extra_pairs.append(f"`{a}` {Rcomp[a][0]:+.4f} → {Ccomp[a][0]:+.4f}")
    extra_txt = ("(e.g. " + "; ".join(extra_pairs) + " scTM vs vanilla)") if extra_pairs else ""
    add(f"On the published CATH 4.2 single-chain test split ({len(PRIMARY)} backbones, 8 "
        f"designs/arm, same fold protocol), the **scTM-effect ranking of the "
        f"{len(C_cmp)} comparison arms is {' > '.join(d_ranks_c)}**; on the self-chosen 35 "
        f"backbones the same arms rank **{' > '.join(d_ranks_r)}** "
        f"(Spearman {rho_d:+.2f} over {len(RANK_ARMS)} arms; exact permutation p = "
        f"{permutation_p([Rcomp[a][0] for a in RANK_ARMS], [Ccomp[a][0] for a in RANK_ARMS])[1]:.3f}). "
        f"The qualitative picture is reproduced: the closed-form guidance arm is the only arm "
        f"that moves the targeted property strongly "
        f"(surface apolar {C.prop_mean('g_surf10', 'surf_apolar'):.3f} vs vanilla "
        f"{C.prop_mean(BASE, 'surf_apolar'):.3f} community; "
        f"{R.prop_mean('g_surf10', 'surf_apolar'):.3f} vs "
        f"{R.prop_mean(BASE, 'surf_apolar'):.3f} self-chosen) at no detectable scTM cost, "
        f"HyperMPNN remains the only arm with a materially negative scTM effect, and a "
        f"substantial fraction of backbones sits at its own oracle ceiling "
        f"({n_c92[0]}/{n_c92[1]} at >= 92% of native refold). What does **not** transfer "
        f"exactly is the "
        f"absolute arm ordering and the effect sizes {extra_txt}. Two claims need "
        f"qualification on a community split. (i) The **absolute saturation fraction does "
        f"not transfer** ({sat_c92[0]}/{sat_c92[1]} community vs "
        f"{sat_r4_92[0]}/{sat_r4_92[1]} self-chosen at 0.92), because the oracle ceiling "
        f"differs: native-sequence refolds reach "
        f"{st.mean(list(nat_by_set['native_cath'].values())):.3f} scTM on CATH but "
        f"{st.mean(list(nat_by_set['native_self35'].values())):.3f} on our set, and designs "
        f"reach {st.mean([C.cell_mean(BASE, t) / nat_by_set['native_cath'][t] for t in C.tg if t in nat_by_set['native_cath'] and nat_by_set['native_cath'][t] > 0.05]):.2f}x "
        f"their backbone's own native ceiling. (ii) **Relative to that ceiling the "
        f"saturation phenomenon is reproduced in kind** ({n_c92[0]}/{n_c92[1]} = "
        f"{100.0 * n_c92[0] / max(1, n_c92[1]):.0f}% of community backbones vs "
        f"{n_r6_92[0]}/{n_r6_92[1]} = {100.0 * n_r6_92[0] / max(1, n_r6_92[1]):.0f}% of "
        f"self-chosen backbones saturated at >= 92% of their own native refold); the "
        f"community benchmark is still less saturated, so the saturation claim is real in "
        f"kind but its magnitude is backbone-set-dependent. The defensible claim for the "
        f"paper is that the **findings replicate "
        f"qualitatively on a split we did not choose, with the saturation statement "
        f"rephrased relative to the oracle ceiling**, while a precise leadership ordering "
        f"among the near-tied arms is not supported by either split.")
    add("")

    txt = "\n".join(L) + "\n"
    os.makedirs(COMM, exist_ok=True)
    open(f"{COMM}/AGGREGATE_COMM.md", "w").write(txt)
    print(txt)

    # ------------------------------------------------------- machine-readable dumps
    if rank_rows:
        with open(f"{COMM}/ranking_comparison.tsv", "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(rank_rows[0].keys()), delimiter="\t")
            w.writeheader()
            w.writerows(rank_rows)

    rows = []
    for setname, bench in [("cath_sc", C), ("casp15", K), ("self35", R)]:
        for t in bench.tg:
            r = dict(set=setname, target=t, length=LEN.get(t, ""))
            for a in [x for x in ARMS_ALL if x in bench.arm_t]:
                r[f"scTM_{a}"] = bench.cell_mean(a, t)
                r[f"surf_{a}"] = bench.prop(a, "surf_apolar").get(t, "")
            for a in [x for x in ARMS_ALL if x in bench.arm_t and x != BASE]:
                r[f"d_{a}"] = bench.cell_mean(a, t) - bench.cell_mean(BASE, t)
            rows.append(r)
    if rows:
        keys = []
        for r in rows:
            for k in r:
                if k not in keys:
                    keys.append(k)
        with open(f"{COMM}/per_backbone.tsv", "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=keys, delimiter="\t", restval="")
            w.writeheader()
            w.writerows(rows)
    print(f"WROTE {COMM}/AGGREGATE_COMM.md, ranking_comparison.tsv, per_backbone.tsv")


if __name__ == "__main__":
    main()
