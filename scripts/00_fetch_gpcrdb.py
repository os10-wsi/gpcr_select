#!/usr/bin/env python3
"""
08_fetch_gpcrdb.py
------------------
Fetch the official GPCRdb curated classification (the field-standard reference
"tree" of the GPCR superfamily) via the GPCRdb REST API, and the human receptors
in each non-olfactory class.

GPCRdb: Pándy-Szekeres et al., Nucleic Acids Res (2023); https://gpcrdb.org

Caches under data/raw/:
  gpcrdb_families.json          full family hierarchy (class > ligand type >
                                receptor family > receptor)
  gpcrdb_proteins_<slug>.json   all proteins in each class (filtered later)
"""
import json
import os
import urllib.request

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
RAW = os.path.join(ROOT, "data", "raw")
os.makedirs(RAW, exist_ok=True)

BASE = "https://gpcrdb.org/services"
# Non-olfactory GPCR classes (exclude O1/O2 olfactory, V1 vomeronasal,
# D1 fungal pheromone, Unclassified, G-protein).
CLASSES = {
    "001": "Class A (Rhodopsin)",
    "002": "Class B1 (Secretin)",
    "003": "Class B2 (Adhesion)",
    "004": "Class C (Glutamate)",
    "006": "Class F (Frizzled)",
    "009": "Class T2 (Taste 2)",
}


def fetch(url, timeout=180):
    req = urllib.request.Request(url, headers={"User-Agent": "gpcr-select-pipeline"})
    with urllib.request.urlopen(req, timeout=timeout) as r:
        return r.read()


def cache(name, url, timeout=180):
    path = os.path.join(RAW, name)
    if os.path.exists(path) and os.path.getsize(path) > 0:
        print(f"  cached {name}")
        return path
    print(f"  fetching {name} ...")
    data = fetch(url, timeout)
    open(path, "wb").write(data)
    print(f"    wrote {len(data)} bytes")
    return path


def main():
    cache("gpcrdb_families.json", f"{BASE}/proteinfamily/")
    for slug in CLASSES:
        cache(f"gpcrdb_proteins_{slug}.json",
              f"{BASE}/proteinfamily/proteins/{slug}/", timeout=240)
    print("GPCRdb raw data ready in data/raw/")


if __name__ == "__main__":
    main()
