#!/usr/bin/env python3
"""
01_build_panel.py
-----------------
Assemble the human non-olfactory GPCR "superfamily" panel used for the
phylogenetic analysis, classify every receptor into its GRAFS class, and
flag the 20 receptors selected for deep mutational scanning (DMS) of abundance.

Data source: UniProtKB (reviewed/Swiss-Prot, Homo sapiens, keyword KW-0297
"G-protein coupled receptor"). Olfactory receptors (OR* genes) are excluded,
following the convention for human "GPCRome" trees.

Output: data/gpcr_panel.csv
"""
import csv
import io
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
DATA = os.path.join(ROOT, "data")
RAW = os.path.join(DATA, "raw")
os.makedirs(DATA, exist_ok=True)

# ---- The 20 receptors selected for DMS of abundance -----------------------
TARGETS = [
    "GPR141", "GPR55", "P2RY12", "GPRC5D", "GALR1", "CXCR1", "SSTR5",
    "P2RY1", "GPR173", "S1PR4", "KISS1R", "ADRB3", "ADORA2A", "MLNR",
    "CCKAR", "ADRA2B", "HRH1", "PTGER4", "FZD10", "GPR50",
]

ANNOT_TSV = os.path.join(RAW, "all_gpcr_annot.tsv")


def grafs_class(similarity: str, gene: str) -> str:
    """Return the GRAFS class from the UniProt 'Sequence similarities' text."""
    s = similarity or ""
    if "receptor 1 family" in s:
        # Rhodopsin-like (class A). Taste type-2 are sometimes split out.
        return "Rhodopsin (A)"
    if "T2R family" in s:
        return "Taste 2 (T2R)"
    if "receptor 2 family" in s and ("dhesion" in s):
        return "Adhesion"
    if "receptor 2 family" in s:
        return "Secretin (B)"
    if "receptor 3 family" in s:
        return "Glutamate (C)"
    if "Fz/Smo" in s or "rizzled" in s or "moothened" in s:
        return "Frizzled (F)"
    # Fallbacks for a handful of odd annotations.
    if "CMKLR" in s or "chemokine-like" in s:
        return "Rhodopsin (A)"
    if "OA family" in s:
        return "Rhodopsin (A)"
    return "Other"


def main():
    if not os.path.exists(ANNOT_TSV):
        sys.exit(f"ERROR: {ANNOT_TSV} not found; run 00_fetch_uniprot.py first")
    raw = open(ANNOT_TSV, encoding="utf-8").read()
    reader = csv.DictReader(io.StringIO(raw), delimiter="\t")

    rows = []
    targets_found = set()
    for rec in reader:
        acc = rec["Entry"].strip()
        gene = (rec.get("Gene Names (primary)") or "").strip()
        name = (rec.get("Protein names") or "").strip()
        length = (rec.get("Length") or "").strip()
        sim = (rec.get("Sequence similarities") or "").strip()

        # Exclude olfactory receptors (OR<digit> gene symbols).
        if gene.startswith("OR") and len(gene) > 2 and gene[2].isdigit():
            continue

        cls = grafs_class(sim, gene)
        is_target = gene in TARGETS
        if is_target:
            targets_found.add(gene)
        rows.append({
            "gene": gene,
            "uniprot": acc,
            "grafs_class": cls,
            "is_target": int(is_target),
            "length": length,
            "protein_name": name,
        })

    # Sanity-check that all 20 targets are present.
    missing = [t for t in TARGETS if t not in targets_found]
    if missing:
        sys.exit(f"ERROR: targets missing from UniProt panel: {missing}")

    rows.sort(key=lambda r: (r["grafs_class"], r["gene"]))
    out = os.path.join(DATA, "gpcr_panel.csv")
    with open(out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=[
            "gene", "uniprot", "grafs_class", "is_target", "length", "protein_name"])
        w.writeheader()
        w.writerows(rows)

    # Report.
    from collections import Counter
    by_class = Counter(r["grafs_class"] for r in rows)
    tgt_by_class = Counter(r["grafs_class"] for r in rows if r["is_target"])
    print(f"Panel written: {out}")
    print(f"Total non-olfactory GPCRs: {len(rows)}")
    print(f"Targets found: {len(targets_found)}/20")
    print("\nClass            total  targets")
    for c, n in by_class.most_common():
        print(f"  {c:<15} {n:>4}   {tgt_by_class.get(c,0):>4}")


if __name__ == "__main__":
    main()
