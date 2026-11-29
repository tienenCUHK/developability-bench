#!/usr/bin/env python3
"""comm_prepare.py -- build the community-split backbone set for DevMPNN-Bench.

WHY: the main benchmark (results/p16) uses 35 backbones that *we* chose.  A reviewer
can object that the arm ranking is a property of our choice.  This script materialises
a backbone set that we did NOT choose, from the published ProteinInvBench benchmark
(NeurIPS'23 D&B, Gao et al.), and writes the exact split provenance into the results.

DATA SOURCE (downloaded once on GPU2, not invented here):
  GitHub A4Bio/ProteinInvBench, release tag `dataset_release`, asset `data.tar.gz`
    https://github.com/A4Bio/ProteinInvBench/releases/download/dataset_release/data.tar.gz
  extracted under data/comm/pib/data/:
    cath4.2/chain_set.jsonl         CATH 4.2 backbone coordinates (N,CA,C,O) + native seq
    cath4.2/chain_set_splits.json   train 18,024 / validation 608 / test 1,120
    cath4.2/test_split_sc.json      single-chain TEST subset (n=103)   <-- PRIMARY SET
    cath4.2/test_split_L100.json    length<=100 TEST subset (n=94)     <-- reported only
    casp15/casp15.jsonl             CASP15 blind targets (n=45)        <-- EXTERNAL CHECK
  The two test_split_* files are the ones ProteinInvBench's own tools/prepare_data/
  download_cath.sh fetches from the upstream GVP/SPIN2 URLs
  (people.csail.mit.edu/ingraham/graph-protein-design/data/SPIN2/); chain_set.jsonl and
  chain_set_splits.json are fetched by the same script from the upstream CATH 4.2 URLs.

Writes (all under data/comm/):
  pdb/{target}.pdb            backbone-only PDB, chain A, atoms N/CA/C/O, resseq 1..L
  targets_cath_sc.txt         103 targets, one per line (primary community split)
  targets_casp15.txt          45 targets, one per line (external blind check)
  targets_manifest.tsv        target, set, source_name, length, classification, split_file
  SPLIT_PROVENANCE.md         what the split is, its md5, and where it came from
"""
import hashlib
import json
import os
import sys

ROOT = os.path.expanduser("~/invfold_survey")
PIB = f"{ROOT}/data/comm/pib"
OUT = f"{ROOT}/data/comm"
PDB = f"{OUT}/pdb"

AA3 = {"A": "ALA", "R": "ARG", "N": "ASN", "D": "ASP", "C": "CYS", "Q": "GLN",
       "E": "GLU", "G": "GLY", "H": "HIS", "I": "ILE", "L": "LEU", "K": "LYS",
       "M": "MET", "F": "PHE", "P": "PRO", "S": "SER", "T": "THR", "W": "TRP",
       "Y": "TYR", "V": "VAL"}

# PDB column layout: record 1-6, serial 7-11, atom 13-16, altloc 17, resname 18-20,
# chain 22, resseq 23-26, x 31-38, y 39-46, z 47-54, occ 55-60, b 61-66, element 77-78
ATOM = ("{rec:<6s}{serial:>5d} {name:<4s}{altloc:1s}{resname:>3s} {chain:1s}"
        "{resseq:>4d}{icode:1s}   {x:>8.3f}{y:>8.3f}{z:>8.3f}{occ:>6.2f}{b:>6.2f}"
        "          {elem:>2s}")
NAMES = {"N": " N", "CA": " CA", "C": " C", "O": " O"}
ELEM = {"N": "N", "CA": "C", "C": "C", "O": "O"}


def md5(path):
    h = hashlib.md5()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def write_pdb(target, seq, coords, path):
    """Backbone-only PDB: one ATOM record per (residue, atom) in N,CA,C,O order."""
    assert len(seq) == len(coords["CA"]) == len(coords["N"]) == len(coords["C"]) == len(coords["O"]), \
        f"{target}: seq/coords length mismatch"
    lines, serial = [], 1
    for i, aa in enumerate(seq):
        resn = AA3.get(aa)
        if resn is None:
            raise ValueError(f"{target}: non-standard residue {aa!r} at {i}")
        for an in ("N", "CA", "C", "O"):
            x, y, z = coords[an][i]
            lines.append(ATOM.format(rec="ATOM", serial=serial, name=NAMES[an], altloc=" ",
                                     resname=resn, chain="A", resseq=i + 1, icode=" ",
                                     x=float(x), y=float(y), z=float(z), occ=1.00, b=0.00,
                                     elem=ELEM[an]))
            serial += 1
    lines.append("TER")
    lines.append("END")
    with open(path, "w") as f:
        f.write("\n".join(lines) + "\n")


def load_jsonl(path):
    out = {}
    for line in open(path):
        line = line.strip()
        if not line:
            continue
        e = json.loads(line)
        out[e["name"]] = e
    return out


def target_code(name):
    """CATH names are 'pdb.chain' -> 'pdbCHAIN'; CASP names ('T1104-D1') keep their form."""
    if "." in name:
        pdb, chain = name.split(".", 1)
        return pdb + chain
    return name.replace(".", "")


def main():
    os.makedirs(PDB, exist_ok=True)
    f_cath = f"{PIB}/data/cath4.2/chain_set.jsonl"
    f_splits = f"{PIB}/data/cath4.2/chain_set_splits.json"
    f_sc = f"{PIB}/data/cath4.2/test_split_sc.json"
    f_l100 = f"{PIB}/data/cath4.2/test_split_L100.json"
    f_casp = f"{PIB}/data/casp15/casp15.jsonl"
    for f in (f_cath, f_splits, f_sc, f_l100, f_casp):
        if not os.path.exists(f):
            sys.exit(f"MISSING {f}; extract data.tar.gz first (see module docstring)")

    splits = json.load(open(f_splits))
    sc = json.load(open(f_sc))["test"]
    l100 = json.load(open(f_l100))["test"]
    cath = load_jsonl(f_cath)
    casp = load_jsonl(f_casp)

    missing = [n for n in sc if n not in cath]
    if missing:
        sys.exit(f"{len(missing)} sc chains missing from chain_set.jsonl: {missing[:5]}")

    rows = []

    # ---- primary: CATH 4.2 single-chain TEST split (n=103) ----
    seen = set()
    for name in sc:
        e = cath[name]
        tgt = target_code(name)
        if tgt in seen:
            sys.exit(f"duplicate target code {tgt} from {name}")
        seen.add(tgt)
        write_pdb(tgt, e["seq"], e["coords"], f"{PDB}/{tgt}.pdb")
        rows.append(dict(target=tgt, set="cath42_sc", source_name=name,
                         length=len(e["seq"]), classification="",
                         split_file="data/cath4.2/test_split_sc.json"))
    n_cath = len(rows)

    # ---- external check: CASP15 domains (n=45) ----
    for name in sorted(casp):
        e = casp[name]
        tgt = target_code(name)
        if tgt in seen:
            sys.exit(f"target code collision {tgt}")
        seen.add(tgt)
        write_pdb(tgt, e["seq"], e["coords"], f"{PDB}/{tgt}.pdb")
        rows.append(dict(target=tgt, set="casp15", source_name=name,
                         length=len(e["seq"]), classification=e.get("classification", ""),
                         split_file="data/casp15/casp15.jsonl"))

    cath_tgts = [r["target"] for r in rows[:n_cath]]
    casp_tgts = [r["target"] for r in rows[n_cath:]]
    open(f"{OUT}/targets_cath_sc.txt", "w").write("\n".join(cath_tgts) + "\n")
    open(f"{OUT}/targets_casp15.txt", "w").write("\n".join(casp_tgts) + "\n")

    with open(f"{OUT}/targets_manifest.tsv", "w") as f:
        f.write("target\tset\tsource_name\tlength\tclassification\tsplit_file\n")
        for r in rows:
            f.write(f"{r['target']}\t{r['set']}\t{r['source_name']}\t{r['length']}\t"
                    f"{r['classification']}\t{r['split_file']}\n")

    # ---- provenance ----
    L = []
    L.append("# Community-split backbone set -- provenance\n")
    L.append("Built by `comm_prepare.py` from the published **ProteinInvBench** benchmark "
             "(NeurIPS 2023 Datasets & Benchmarks, Gao, Tan, Zhang, Chen & Li), "
             "GitHub `A4Bio/ProteinInvBench`, release asset `data.tar.gz`:\n")
    L.append("  https://github.com/A4Bio/ProteinInvBench/releases/download/dataset_release/data.tar.gz\n")
    L.append("## Primary set: CATH 4.2 single-chain TEST split (n = %d)\n" % n_cath)
    L.append("File: `data/cath4.2/test_split_sc.json` inside the release, key `test`, n = %d.\n" % len(sc))
    L.append("This is a subset of the canonical CATH 4.2 test split "
             "(`data/cath4.2/chain_set_splits.json`, key `test`, n = %d, disjoint from the "
             "18,024 train / 608 validation chains). The `sc` file is the *single-chain* test "
             "subset shipped by ProteinInvBench; its own `tools/prepare_data/download_cath.sh` "
             "fetches it (and `test_split_L100.json`, the length<=100 subset, n = %d) from the "
             "upstream GVP/SPIN2 URL\n"
             "  http://people.csail.mit.edu/ingraham/graph-protein-design/data/SPIN2/test_split_sc.json\n"
             "together with `chain_set.jsonl` / `chain_set_splits.json` from\n"
             "  http://people.csail.mit.edu/ingraham/graph-protein-design/data/cath/\n"
             "(the CATH 4.2 dataset of Ingraham et al., GVP, ICLR 2021). We use the release "
             "copy, unmodified. PiFold/ESM-IF-style evaluations report recovery on the full "
             "CATH 4.2 test split and on the L100 / sc subsets, so this is a published "
             "community protocol, not a set we chose.\n" % (len(splits["test"]), len(l100)))
    L.append("Backbone structures are the CATH 4.2 `chain_set.jsonl` N/CA/C/O coordinates "
             "(no RCSB download); one backbone-only PDB per chain, chain A, resseq 1..L. "
             "Lengths: min %d, median %d, mean %.1f, max %d.\n"
             % (min(r["length"] for r in rows[:n_cath]),
                sorted(r["length"] for r in rows[:n_cath])[len(cath_tgts) // 2],
                sum(r["length"] for r in rows[:n_cath]) / n_cath,
                max(r["length"] for r in rows[:n_cath])))
    L.append("## External check: CASP15 (n = %d)\n" % len(casp_tgts))
    L.append("File: `data/casp15/casp15.jsonl` inside the same release, n = %d domains with "
             "per-domain CASP15 classification. These are blind community targets, again not "
             "chosen by us. Classifications present: %s. Lengths: min %d, median %d, mean %.1f, "
             "max %d.\n" % (len(casp), dict(sorted(_count(r["classification"] for r in rows[n_cath:]).items())),
                            min(r["length"] for r in rows[n_cath:]),
                            sorted(r["length"] for r in rows[n_cath:])[len(casp_tgts) // 2],
                            sum(r["length"] for r in rows[n_cath:]) / len(casp_tgts),
                            max(r["length"] for r in rows[n_cath:])))
    L.append("## Pinned file hashes (md5)\n")
    L.append("| file | md5 | n |")
    L.append("|---|---|---|")
    L.append(f"| chain_set.jsonl | {md5(f_cath)} | {len(cath)} entries |")
    L.append(f"| chain_set_splits.json | {md5(f_splits)} | test {len(splits['test'])} |")
    L.append(f"| test_split_sc.json | {md5(f_sc)} | {len(sc)} |")
    L.append(f"| test_split_L100.json | {md5(f_l100)} | {len(l100)} |")
    L.append(f"| casp15.jsonl | {md5(f_casp)} | {len(casp)} |")
    L.append("")
    L.append("## Protocol note\n")
    L.append("A backbone is included only if it appears in the published split file; no "
             "target was added, removed or cherry-picked. The only exclusions are the tool "
             "failures reported in `results/comm/AGGREGATE_COMM.md`.")
    L.append("")
    open(f"{OUT}/SPLIT_PROVENANCE.md", "w").write("\n".join(L) + "\n")

    print(f"WROTE {n_cath} CATH sc backbones, {len(casp_tgts)} CASP15 backbones -> {PDB}")
    print(f"WROTE {OUT}/targets_cath_sc.txt, targets_casp15.txt, targets_manifest.tsv, SPLIT_PROVENANCE.md")


def _count(it):
    import collections
    return collections.Counter(it)


if __name__ == "__main__":
    main()
