# Community-split backbone set -- provenance

Built by `comm_prepare.py` from the published **ProteinInvBench** benchmark (NeurIPS 2023 Datasets & Benchmarks, Gao, Tan, Zhang, Chen & Li), GitHub `A4Bio/ProteinInvBench`, release asset `data.tar.gz`:

  https://github.com/A4Bio/ProteinInvBench/releases/download/dataset_release/data.tar.gz

## Primary set: CATH 4.2 single-chain TEST split (n = 103)

File: `data/cath4.2/test_split_sc.json` inside the release, key `test`, n = 103.

This is a subset of the canonical CATH 4.2 test split (`data/cath4.2/chain_set_splits.json`, key `test`, n = 1120, disjoint from the 18,024 train / 608 validation chains). The `sc` file is the *single-chain* test subset shipped by ProteinInvBench; its own `tools/prepare_data/download_cath.sh` fetches it (and `test_split_L100.json`, the length<=100 subset, n = 94) from the upstream GVP/SPIN2 URL
  http://people.csail.mit.edu/ingraham/graph-protein-design/data/SPIN2/test_split_sc.json
together with `chain_set.jsonl` / `chain_set_splits.json` from
  http://people.csail.mit.edu/ingraham/graph-protein-design/data/cath/
(the CATH 4.2 dataset of Ingraham et al., GVP, ICLR 2021). We use the release copy, unmodified. PiFold/ESM-IF-style evaluations report recovery on the full CATH 4.2 test split and on the L100 / sc subsets, so this is a published community protocol, not a set we chose.

Backbone structures are the CATH 4.2 `chain_set.jsonl` N/CA/C/O coordinates (no RCSB download); one backbone-only PDB per chain, chain A, resseq 1..L. Lengths: min 46, median 110, mean 114.7, max 299.

## External check: CASP15 (n = 45)

File: `data/casp15/casp15.jsonl` inside the same release, n = 45 domains with per-domain CASP15 classification. These are blind community targets, again not chosen by us. Classifications present: {'FM': 16, 'FM/TBM': 2, 'TBM-easy': 20, 'TBM-hard': 5, 'not evaluated': 2}. Lengths: min 48, median 194, mean 224.4, max 661.

## Pinned file hashes (md5)

| file | md5 | n |
|---|---|---|
| chain_set.jsonl | cbb61487871603181d5e38e1ebff486a | 21668 entries |
| chain_set_splits.json | 0b84c1c522e51ebfe97e92e5cf0f36cc | test 1120 |
| test_split_sc.json | a5c078cca31df1f842a20cd3a8a381d8 | 103 |
| test_split_L100.json | 9ecd3bc7ea031e9c6e9f9ea849b1f31c | 94 |
| casp15.jsonl | 0472ad6c3b17a83786453fc8533d61a8 | 45 |

## Protocol note

A backbone is included only if it appears in the published split file; no target was added, removed or cherry-picked. The only exclusions are the tool failures reported in `results/comm/AGGREGATE_COMM.md`.

