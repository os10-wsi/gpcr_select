#!/usr/bin/env python3
"""
10_selection_tiers.py
---------------------
Combine the two selection stages into one table:

  stage 1  receptors tested for experimental (Tango) assay compatibility
           (data/tango_tested.txt, '-Tango' suffix already removed)
  stage 2  the 20 receptors taken forward to DMS library screening
           (scripts/style.py TARGETS)

against the GPCRdb reference panel (data/gpcrdb_panel.csv).

Output: data/selection_tiers.csv
  gene, accession, class, ligand_type, family, slug, tested, selected, note
"""
import csv
import os
import style as S

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
DATA = os.path.join(ROOT, "data")

# common-name -> HGNC gene symbol for the Tango labels that are not gene symbols
ALIAS = {"GAL1": "GALR1", "KISSPEPTIN-R": "KISS1R", "FFA3": "FFAR3", "APJ": "APLNR"}


def main():
    panel = {r["gene"].upper(): r for r in csv.DictReader(open(os.path.join(DATA, "gpcrdb_panel.csv")))}
    tested_raw = [l.strip() for l in open(os.path.join(DATA, "tango_tested.txt")) if l.strip()]
    tested = {ALIAS.get(t, t).upper(): t for t in tested_raw}   # gene -> original label
    selected = {g.upper() for g in S.TARGETS}

    genes = sorted(set(tested) | selected)
    rows = []
    for g in genes:
        p = panel.get(g)
        note = []
        if g in tested and g not in panel:
            note.append("tested; not classified in GPCRdb")
        if g in selected and g not in tested:
            note.append("selected but not in tested (Tango) list")
        rows.append({
            "gene": g,
            "accession": p["accession"] if p else "",
            "class": p["class"] if p else "",
            "ligand_type": p["ligand_type"] if p else "",
            "family": p["family"] if p else "",
            "slug": p["slug"] if p else "",
            "tested": int(g in tested),
            "selected": int(g in selected),
            "note": "; ".join(note),
        })

    out = os.path.join(DATA, "selection_tiers.csv")
    with open(out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=["gene", "accession", "class", "ligand_type",
                                           "family", "slug", "tested", "selected", "note"])
        w.writeheader(); w.writerows(rows)

    n_tested = sum(r["tested"] for r in rows)
    n_sel = sum(r["selected"] for r in rows)
    n_tested_placed = sum(1 for r in rows if r["tested"] and r["slug"])
    print(f"wrote {out}")
    print(f"tested (Tango): {n_tested}  | placeable on GPCRdb tree: {n_tested_placed}")
    print(f"selected (DMS): {n_sel}")
    for r in rows:
        if r["note"]:
            print(f"  NOTE {r['gene']}: {r['note']}")


if __name__ == "__main__":
    main()
