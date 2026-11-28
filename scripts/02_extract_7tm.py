#!/usr/bin/env python3
"""
02_extract_7tm.py
-----------------
Build the alignment input for the phylogeny.

GPCR classes differ enormously in their N-terminal domains (adhesion receptors
carry ectodomains of >1000 aa; class C a Venus-flytrap domain), which are not
homologous across the superfamily and would dominate a full-length alignment.
We therefore align the conserved seven-transmembrane (7TM) bundle only:
for every receptor we extract the span from the start of TM1 to the end of the
last annotated transmembrane helix (UniProt TRANSMEM features), with a small
flank so the connecting loops are retained.

Inputs  (fetched from UniProt by the pipeline / cached in data/raw):
  data/raw/all_gpcr.fasta      - FASTA for all reviewed human GPCRs
  data/raw/all_gpcr_tm.tsv     - accession <tab> TRANSMEM feature text
  data/gpcr_panel.csv          - the 408-receptor panel

Output:
  data/panel_7tm.fasta         - 7TM regions, headers ">GENE|UNIPROT"
"""
import csv
import os
import re

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
DATA = os.path.join(ROOT, "data")
RAW = os.path.join(DATA, "raw")

FLANK = 5  # residues kept either side of the 7TM span

def read_fasta(path):
    seqs, acc, buf = {}, None, []
    for line in open(path):
        if line.startswith(">"):
            if acc:
                seqs[acc] = "".join(buf)
            # UniProt header: >sp|ACC|NAME ...
            acc = line[1:].split("|")[1] if "|" in line else line[1:].split()[0]
            buf = []
        else:
            buf.append(line.strip())
    if acc:
        seqs[acc] = "".join(buf)
    return seqs


def tm_bounds(tm_text):
    """Return (first_start, last_end) 1-based from TRANSMEM feature text."""
    spans = re.findall(r"TRANSMEM (\d+)\.\.(\d+)", tm_text or "")
    if not spans:
        return None
    starts = [int(a) for a, _ in spans]
    ends = [int(b) for _, b in spans]
    return min(starts), max(ends)


def main():
    panel = {r["uniprot"]: r for r in csv.DictReader(open(os.path.join(DATA, "gpcr_panel.csv")))}
    seqs = read_fasta(os.path.join(RAW, "all_gpcr.fasta"))

    tm = {}
    for row in csv.reader(open(os.path.join(RAW, "all_gpcr_tm.tsv")), delimiter="\t"):
        if len(row) >= 2:
            tm[row[0]] = row[1]

    out_path = os.path.join(DATA, "panel_7tm.fasta")
    n_full, n_tm = 0, 0
    with open(out_path, "w") as out:
        for acc, rec in panel.items():
            seq = seqs.get(acc)
            if not seq:
                print(f"WARN no sequence for {acc} ({rec['gene']})")
                continue
            b = tm_bounds(tm.get(acc, ""))
            if b:
                s = max(0, b[0] - 1 - FLANK)
                e = min(len(seq), b[1] + FLANK)
                frag = seq[s:e]
                n_tm += 1
            else:
                frag = seq  # fallback: no TM annotation
                n_full += 1
            out.write(f">{rec['gene']}|{acc}\n")
            for i in range(0, len(frag), 60):
                out.write(frag[i:i + 60] + "\n")

    print(f"Wrote {out_path}: {n_tm} by 7TM span, {n_full} full-length fallback")
    lens = []
    for line in open(out_path):
        if line.startswith(">"):
            lens.append(0)
        else:
            lens[-1] += len(line.strip())
    print(f"n={len(lens)}  length min/median/max = "
          f"{min(lens)}/{sorted(lens)[len(lens)//2]}/{max(lens)}")


if __name__ == "__main__":
    main()
