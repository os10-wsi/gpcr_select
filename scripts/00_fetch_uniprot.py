#!/usr/bin/env python3
"""
00_fetch_uniprot.py
-------------------
Download the raw UniProtKB data the pipeline needs (reviewed human GPCRs,
keyword KW-0297), cached under data/raw/ so later steps are deterministic.

  data/raw/all_gpcr_annot.tsv   accession, gene, protein name, length, family
  data/raw/all_gpcr.fasta       sequences
  data/raw/all_gpcr_tm.tsv      accession, TRANSMEM features
"""
import os
import urllib.request

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
RAW = os.path.join(ROOT, "data", "raw")
os.makedirs(RAW, exist_ok=True)

Q = "keyword:KW-0297+AND+organism_id:9606+AND+reviewed:true"
JOBS = {
    "all_gpcr_annot.tsv": (
        f"https://rest.uniprot.org/uniprotkb/stream?query={Q}"
        "&fields=accession,gene_primary,protein_name,length,cc_similarity,protein_families"
        "&format=tsv"),
    "all_gpcr.fasta": (
        f"https://rest.uniprot.org/uniprotkb/stream?query={Q}&format=fasta"),
    "all_gpcr_tm.tsv": (
        f"https://rest.uniprot.org/uniprotkb/stream?query={Q}"
        "&fields=accession,ft_transmem&format=tsv"),
}


def fetch(url):
    req = urllib.request.Request(url, headers={"User-Agent": "gpcr-select-pipeline"})
    with urllib.request.urlopen(req, timeout=240) as r:
        return r.read()


def main():
    for fname, url in JOBS.items():
        out = os.path.join(RAW, fname)
        print(f"fetching {fname} ...")
        data = fetch(url)
        open(out, "wb").write(data)
        n = data.count(b">") if fname.endswith(".fasta") else data.count(b"\n")
        print(f"  wrote {out} ({len(data)} bytes, ~{n} records)")


if __name__ == "__main__":
    main()
