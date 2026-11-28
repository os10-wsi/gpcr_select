#!/usr/bin/env python3
"""
09_build_gpcrdb_tree.py
-----------------------
Build the GPCRdb reference tree of the human non-olfactory GPCR superfamily from
the official curated classification (data/raw/gpcrdb_*.json), and a tidy table of
every human receptor with its class / ligand-type / receptor family and GPCRdb
slug. The 20 DMS targets are flagged.

Outputs:
  data/gpcrdb_tree.nwk     Newick (cladogram following the GPCRdb classification)
  data/gpcrdb_panel.csv    gene, accession, class, ligand_type, family, slug, is_target
"""
import csv
import json
import os
import re

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
DATA = os.path.join(ROOT, "data")
RAW = os.path.join(DATA, "raw")

import style as S  # for the 20 target gene symbols

CLASSES = ["001", "002", "003", "004", "006", "009"]
TAG = re.compile(r"<[^>]+>")


def norm(name):
    return TAG.sub("", name or "").replace("&alpha;", "a").replace("&beta;", "b") \
        .replace("&gamma;", "g").replace("&delta;", "d").strip().lower()


def main():
    fam = json.load(open(os.path.join(RAW, "gpcrdb_families.json")))
    node = {f["slug"]: {"name": f["name"],
                        "parent": f["parent"]["slug"] if f["parent"] else None}
            for f in fam}
    children = {}
    for slug, d in node.items():
        children.setdefault(d["parent"], []).append(slug)
    for k in children:
        children[k].sort()
    is_parent = set(children.keys())
    leaves = {s for s in node if s not in is_parent}

    # leaf name -> slug (within our classes only)
    leaf_by_name = {}
    for s in leaves:
        if s[:3] in CLASSES:
            leaf_by_name.setdefault(norm(node[s]["name"]), s)

    # human receptors from the class dumps -> match to a leaf by name
    human = {}          # slug -> {gene, accession, name}
    unmatched = []
    for cl in CLASSES:
        data = json.load(open(os.path.join(RAW, f"gpcrdb_proteins_{cl}.json")))
        for p in data:
            if p.get("species") != "Homo sapiens":
                continue
            genes = p.get("genes") or []
            gene = genes[0] if genes else p.get("entry_name", "").split("_")[0].upper()
            slug = leaf_by_name.get(norm(p["name"]))
            if not slug:
                unmatched.append((gene, p["name"]))
                continue
            human[slug] = {"gene": gene, "accession": p.get("accession", ""),
                           "name": p["name"]}

    print(f"human receptors matched to GPCRdb leaves: {len(human)}")
    if unmatched:
        print(f"unmatched human proteins: {len(unmatched)} (e.g. {unmatched[:5]})")

    targets = set(S.TARGETS)
    kept = set(human)

    # path names (class / ligand type / family) for each kept leaf
    def ancestor(slug, depth_groups):
        return "_".join(slug.split("_")[:depth_groups])

    rows = []
    gene_to_slug = {}
    for slug, info in human.items():
        rows.append({
            "gene": info["gene"],
            "accession": info["accession"],
            "class": node[ancestor(slug, 1)]["name"],
            "ligand_type": node.get(ancestor(slug, 2), {}).get("name", ""),
            "family": node.get(ancestor(slug, 3), {}).get("name", ""),
            "slug": slug,
            "is_target": int(info["gene"] in targets),
        })
        gene_to_slug[info["gene"]] = slug
    rows.sort(key=lambda r: r["slug"])

    out_csv = os.path.join(DATA, "gpcrdb_panel.csv")
    with open(out_csv, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=["gene", "accession", "class",
                                           "ligand_type", "family", "slug", "is_target"])
        w.writeheader(); w.writerows(rows)
    print(f"wrote {out_csv} ({len(rows)} receptors)")

    # report target coverage
    missing = [g for g in targets if g not in gene_to_slug]
    print(f"targets mapped: {len(targets) - len(missing)}/20"
          + (f"  MISSING: {missing}" if missing else ""))

    # Build Newick cladogram over kept leaves following the classification.
    def build(slug):
        if slug in leaves:
            if slug in kept:
                lab = human[slug]["gene"].replace("(", "").replace(")", "").replace(",", "")
                return lab
            return None
        parts = [build(c) for c in children.get(slug, [])]
        parts = [p for p in parts if p]
        if not parts:
            return None
        if len(parts) == 1:
            return parts[0]
        return "(" + ",".join(parts) + ")"

    roots = [build(c) for c in CLASSES]
    roots = [r for r in roots if r]
    newick = "(" + ",".join(roots) + ");"
    out_nwk = os.path.join(DATA, "gpcrdb_tree.nwk")
    open(out_nwk, "w").write(newick + "\n")
    print(f"wrote {out_nwk} ({newick.count(',')+1} tips)")


if __name__ == "__main__":
    main()
