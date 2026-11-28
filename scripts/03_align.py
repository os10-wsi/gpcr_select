#!/usr/bin/env python3
"""
03_align.py
-----------
Align the extracted 7TM regions (data/panel_7tm.fasta) with FAMSA, a tree-based
aligner well suited to large, divergent protein families.

Output: data/panel_7tm_aln.fasta

(The EMBL-EBI Clustal Omega REST service is a drop-in alternative but is subject
to shared-IP fair-use rate limits from this environment; FAMSA runs locally and
is fully reproducible.)
"""
import os
from pyfamsa import Aligner, Sequence

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
DATA = os.path.join(ROOT, "data")


def read_fasta(path):
    out, name, buf = [], None, []
    for line in open(path):
        if line.startswith(">"):
            if name:
                out.append((name, "".join(buf)))
            name, buf = line[1:].strip(), []
        else:
            buf.append(line.strip())
    if name:
        out.append((name, "".join(buf)))
    return out


def main():
    recs = read_fasta(os.path.join(DATA, "panel_7tm.fasta"))
    seqs = [Sequence(name.encode(), seq.encode()) for name, seq in recs]
    print(f"Aligning {len(seqs)} sequences with FAMSA ...")

    aligner = Aligner(guide_tree="upgma", threads=0)
    msa = aligner.align(seqs)

    out = os.path.join(DATA, "panel_7tm_aln.fasta")
    ncols = 0
    with open(out, "w") as fh:
        for s in msa:
            seq = s.sequence.decode()
            ncols = len(seq)
            fh.write(f">{s.id.decode()}\n")
            for i in range(0, len(seq), 60):
                fh.write(seq[i:i + 60] + "\n")
    print(f"Wrote {out}: {len(msa)} sequences x {ncols} columns")


if __name__ == "__main__":
    main()
