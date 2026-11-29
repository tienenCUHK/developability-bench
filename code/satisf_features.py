#!/usr/bin/env python3
"""satisf_features: model-free per-backbone features from the native PDB structures.

No inverse-folding model is run. Everything is computed from chain A of the deposited
structure: CA coordinates plus the native sequence read off the structure.

The exposure definition replicates the benchmark's own surf_apolar metric (lam_gen.py /
dev_bench.descriptors): CA burial = number of CAs within 10 A; the "exposed" half is
burial <= median burial; surf_apolar = fraction of exposed positions whose residue is
apolar (APOLAR = GPAVILMFYW). The native value of that same statistic is one feature
(`native_surf_apolar`), so the predictor sees no design outcome, only the starting point.

PDB source (remote, not in the repo): on GPU2 at ~/invfold_survey/data/{target}.pdb.
Fetch locally with:
    mkdir -p /tmp/satisf_pdb
    rsync -az -e "ssh -o ConnectTimeout=25" GPU2:'~/invfold_survey/data/*.pdb' /tmp/satisf_pdb/

Output: results/satisf/structure_features.tsv (one row per backbone)
Usage:  /Users/zhangyinghan/miniconda3/bin/python3 satisf_features.py [--pdb-dir DIR]
Requires: numpy, pandas only.
"""
import argparse
import glob
import os

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "results", "satisf")
DEFAULT_PDB_DIR = "/tmp/satisf_pdb"
LAM_TSV = os.path.join(HERE, "results", "lam_sweep", "designs_analyzed.tsv")

APOLAR = set("GPAVILMFYW")
AA3_TO_1 = {"ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C", "GLN": "Q",
            "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I", "LEU": "L", "LYS": "K",
            "MET": "M", "PHE": "F", "PRO": "P", "SER": "S", "THR": "T", "TRP": "W",
            "TYR": "Y", "VAL": "V", "MSE": "M"}
GRAVY = {"A": 1.8, "R": -4.5, "N": -3.5, "D": -3.5, "C": 2.5, "Q": -3.5, "E": -3.5,
         "G": -0.4, "H": -3.2, "I": 4.5, "L": 3.8, "K": -3.9, "M": 1.9, "F": 2.8,
         "P": -1.6, "S": -0.8, "T": -0.7, "W": -0.9, "Y": -1.3, "V": 4.2}


def chain_a_positions(pdb):
    """Replicate ProteinMPNN's parse_PDB_biounits for chain A (copied from lam_gen.py).

    Returns a list aligned to ProteinMPNN's residue order of (aa_1letter, CA_xyz|None);
    MSE HETATM records count as MET, missing residues are ('X', None) placeholders.
    """
    xyz, seqd = {}, {}
    min_resn, max_resn = 10 ** 6, -10 ** 6
    for raw in open(pdb, "rb"):
        line = raw.decode("utf-8", "ignore").rstrip()
        if line[:6] == "HETATM" and line[17:20] == "MSE":
            line = line.replace("HETATM", "ATOM  ").replace("MSE", "MET")
        if line[:4] != "ATOM":
            continue
        if line[21:22] != "A":
            continue
        atom = line[12:16].strip()
        resi = line[17:20]
        resn_s = line[22:27].strip()
        try:
            x, y, z = (float(line[30:38]), float(line[38:46]), float(line[46:54]))
        except ValueError:
            continue
        if resn_s[-1].isalpha():
            resa, resn = resn_s[-1], int(resn_s[:-1]) - 1
        else:
            resa, resn = "", int(resn_s) - 1
        min_resn = min(min_resn, resn)
        max_resn = max(max_resn, resn)
        xyz.setdefault(resn, {}).setdefault(resa, {}).setdefault(atom, (x, y, z))
        seqd.setdefault(resn, {}).setdefault(resa, resi)
    if max_resn < min_resn:
        return []
    pos = []
    for resn in range(min_resn, max_resn + 1):
        if resn in seqd:
            for k in sorted(seqd[resn]):
                aa = AA3_TO_1.get(seqd[resn][k], "X")
                ca = xyz.get(resn, {}).get(k, {}).get("CA")
                pos.append((aa, ca))
        else:
            pos.append(("X", None))
    return pos


def burial_of(coords, cutoff=10.0):
    C = np.asarray(coords, float)
    D2 = ((C[:, None, :] - C[None, :, :]) ** 2).sum(-1)
    return (D2 <= cutoff * cutoff).sum(1) - 1


def features_for(pdb):
    pos = chain_a_positions(pdb)
    if not pos:
        return None
    known = [(i, ca) for i, (_, ca) in enumerate(pos) if ca is not None]
    C = np.array([ca for _, ca in known], float)
    seq = [pos[i][0] for i, _ in known]
    L = len(C)
    bur = burial_of(C).astype(float)
    med = float(np.median(bur))
    exp = np.where(bur <= med)[0]
    burd = np.where(bur > med)[0]
    com = C.mean(0)
    rg = float(np.sqrt(((C - com) ** 2).sum(1).mean()))
    D2 = ((C[:, None, :] - C[None, :, :]) ** 2).sum(-1)
    np.fill_diagonal(D2, np.inf)
    nbr10 = D2 <= 100.0
    nbr8 = D2 <= 64.0
    apol = np.array([a in APOLAR for a in seq])
    afn10 = np.array([apol[nbr10[i]].mean() if nbr10[i].sum() > 0 else np.nan for i in range(L)])
    dist_com = np.sqrt(((C - com) ** 2).sum(1))
    core_nbr = np.array([np.isin(np.where(nbr10[i])[0], burd).sum() for i in range(L)], float)
    # gyration tensor / asphericity
    Q = (C - com).T @ (C - com) / L
    ev = np.linalg.eigvalsh(Q)
    asph = float((ev[2] - 0.5 * (ev[0] + ev[1])) / ev.sum())
    f = dict(
        n_pos=len(pos), n_ca=L,
        mean_burial=float(bur.mean()), sd_burial=float(bur.std()), median_burial=med,
        contact_density=float(bur.mean() / L),
        rg=rg, diameter=float(np.sqrt(D2[np.isfinite(D2)].max())), asph=asph,
        n_exposed=int(len(exp)), exposed_frac=float(len(exp) / L),
        mean_burial_exposed=float(bur[exp].mean()),
        mean_burial_buried=float(bur[burd].mean()),
        exposed_burial_ratio=float(bur[exp].mean() / bur.mean()),
        exposed_centroid_dist=float(dist_com[exp].mean() / rg),
        exposed_local_density=float(nbr8[exp].sum(1).mean()),
        exposed_core_nbr=float(core_nbr[exp].mean()),
        exposed_burial_sd=float(bur[exp].std()),
        boundary_frac=float(((bur[exp] >= med - 2) & (bur[exp] <= med)).mean()),
        native_surf_apolar=float(apol[exp].mean()),
        native_buried_apolar=float(apol[burd].mean()),
        native_apolar_frac=float(apol.mean()),
        n_apolar_exposed=int(apol[exp].sum()),
        mean_nbr_apolar_exposed=float(np.nanmean(afn10[exp])),
        mean_nbr_apolar_buried=float(np.nanmean(afn10[burd])),
        seq_gravy=float(np.mean([GRAVY.get(a, 0.0) for a in seq])),
    )
    return f


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--pdb-dir", default=DEFAULT_PDB_DIR)
    ap.add_argument("--out", default=os.path.join(OUT, "structure_features.tsv"))
    args = ap.parse_args()
    os.makedirs(OUT, exist_ok=True)

    lam = pd.read_csv(LAM_TSV, sep="\t")
    targets = sorted(lam.target.unique())
    pdb_paths = {os.path.basename(p)[:-4]: p for p in glob.glob(os.path.join(args.pdb_dir, "*.pdb"))}
    missing = [t for t in targets if t not in pdb_paths]
    assert not missing, f"missing PDB files: {missing}"

    rows = []
    for t in targets:
        f = features_for(pdb_paths[t])
        assert f is not None, t
        f["target"] = t
        rows.append(f)
    F = pd.DataFrame(rows).set_index("target")
    F.insert(0, "pdb", [os.path.basename(pdb_paths[t]) for t in F.index])
    F.to_csv(args.out, sep="\t", float_format="%.4f")
    print(f"wrote {args.out}: {F.shape[0]} backbones x {F.shape[1]} columns")
    print("columns:", ", ".join(F.columns))
    print("NaNs:", int(F.isna().sum().sum()))


if __name__ == "__main__":
    main()
