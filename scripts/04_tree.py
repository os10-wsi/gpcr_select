#!/usr/bin/env python3
"""
04_tree.py
----------
Build a neighbour-joining phylogeny of the 408 human non-olfactory GPCRs from
the 7TM alignment (data/panel_7tm_aln.fasta).

  * pairwise distance = Kimura (1983) protein-corrected fraction of differing
    residues over aligned, ungapped positions;
  * tree  = neighbour joining (Saitou & Nei 1987), implemented in NumPy.

Output: data/gpcr_tree.nwk   (Newick, with branch lengths)

Deep inter-class relationships in any GPCR tree are not strongly supported by
sequence alone; the tree is used to lay out receptors, while class membership
for colouring comes from the curated UniProt annotation (data/gpcr_panel.csv).
"""
import os
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
DATA = os.path.join(ROOT, "data")

AA = "ACDEFGHIKLMNPQRSTVWY"
CODE = {c: i + 1 for i, c in enumerate(AA)}  # 0 reserved for gap/unknown


def read_fasta(path):
    names, seqs, buf = [], [], []
    for line in open(path):
        if line.startswith(">"):
            if buf:
                seqs.append("".join(buf)); buf = []
            names.append(line[1:].strip())
        else:
            buf.append(line.strip())
    if buf:
        seqs.append("".join(buf))
    return names, seqs


def encode(seqs):
    n = len(seqs); L = len(seqs[0])
    arr = np.zeros((n, L), dtype=np.uint8)
    for i, s in enumerate(seqs):
        arr[i] = [CODE.get(c, 0) for c in s]
    return arr


def distance_matrix(arr):
    n, L = arr.shape
    D = np.zeros((n, n))
    nongap = arr != 0
    for i in range(n):
        both = nongap[i] & nongap            # (n, L)
        comparable = both.sum(axis=1).astype(float)
        same = ((arr[i] == arr) & both).sum(axis=1).astype(float)
        comparable[comparable == 0] = np.nan
        p = 1.0 - same / comparable          # fraction different
        # Kimura 1983 protein correction; clamp to keep log defined.
        p = np.clip(p, 0, 0.85)
        d = -np.log(1.0 - p - 0.2 * p * p)
        d[np.isnan(d)] = 2.0                 # no overlap -> large distance
        D[i] = d
    D = (D + D.T) / 2.0
    np.fill_diagonal(D, 0.0)
    return D


def neighbor_joining(D, names):
    D = D.astype(float).copy()
    labels = list(names)
    active = list(range(len(names)))
    # work on a growing matrix via dict-of-dicts for simplicity and speed is OK
    size = len(names)
    # Use list-indexed numpy submatrix each step.
    idx = list(range(size))
    Dm = D
    while len(idx) > 2:
        m = len(idx)
        sub = Dm[np.ix_(idx, idx)]
        r = sub.sum(axis=1) / (m - 2)
        Q = sub - r[:, None] - r[None, :]
        np.fill_diagonal(Q, np.inf)
        a, b = np.unravel_index(np.argmin(Q), Q.shape)
        ia, ib = idx[a], idx[b]
        dab = sub[a, b]
        d_au = 0.5 * dab + 0.5 * (r[a] - r[b])
        d_bu = dab - d_au
        d_au = max(d_au, 0.0); d_bu = max(d_bu, 0.0)
        new_label = f"({labels[ia]}:{d_au:.5f},{labels[ib]}:{d_bu:.5f})"
        # distances from new node u to each other k
        new_row = np.zeros(Dm.shape[0])
        for k in idx:
            if k in (ia, ib):
                continue
            new_row[k] = 0.5 * (Dm[ia, k] + Dm[ib, k] - dab)
        # grow matrix
        u = Dm.shape[0]
        Dm = np.pad(Dm, ((0, 1), (0, 1)), constant_values=0.0)
        for k in idx:
            if k in (ia, ib):
                continue
            Dm[u, k] = Dm[k, u] = new_row[k]
        labels.append(new_label)
        idx = [k for k in idx if k not in (ia, ib)] + [u]
    # two remaining
    i, j = idx
    dij = max(Dm[i, j], 0.0)
    newick = f"({labels[i]}:{dij/2:.5f},{labels[j]}:{dij/2:.5f});"
    return newick


def main():
    names, seqs = read_fasta(os.path.join(DATA, "panel_7tm_aln.fasta"))
    print(f"{len(names)} sequences, {len(seqs[0])} columns")
    arr = encode(seqs)
    print("Computing distance matrix ...")
    D = distance_matrix(arr)
    print("Neighbour joining ...")
    nwk = neighbor_joining(D, names)
    out = os.path.join(DATA, "gpcr_tree.nwk")
    open(out, "w").write(nwk + "\n")
    print(f"Wrote {out} ({len(nwk)} chars)")


if __name__ == "__main__":
    main()
