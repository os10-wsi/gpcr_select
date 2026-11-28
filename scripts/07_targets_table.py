#!/usr/bin/env python3
"""
07_targets_table.py
-------------------
Emit a tidy annotation table for the 20 selected receptors.
Output: data/targets_annotation.csv
"""
import csv
import os
import style as S

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
DATA = os.path.join(ROOT, "data")


def main():
    panel = {r["gene"]: r for r in csv.DictReader(open(os.path.join(DATA, "gpcr_panel.csv")))}
    out = os.path.join(DATA, "targets_annotation.csv")
    with open(out, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["gene", "uniprot", "grafs_class", "ligand_type",
                    "endogenous_ligand", "length", "protein_name"])
        for gene, (cls, lig, ligand) in S.TARGETS.items():
            p = panel[gene]
            w.writerow([gene, p["uniprot"], cls, lig, ligand, p["length"], p["protein_name"]])
    print(f"wrote {out} (20 receptors)")


if __name__ == "__main__":
    main()
