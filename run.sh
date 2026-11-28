#!/usr/bin/env bash
# Reproduce the GPCR selection analysis and figures end to end.
set -euo pipefail
cd "$(dirname "$0")"
python3 scripts/00_fetch_uniprot.py   # download raw UniProt data -> data/raw/
python3 scripts/01_build_panel.py     # classify repertoire       -> data/gpcr_panel.csv
python3 scripts/02_extract_7tm.py     # extract 7TM regions       -> data/panel_7tm.fasta
python3 scripts/03_align.py           # FAMSA alignment           -> data/panel_7tm_aln.fasta
python3 scripts/04_tree.py            # neighbour-joining tree     -> data/gpcr_tree.nwk
python3 scripts/05_fig_tree.py        # Figure 1 (circular tree)  -> figures/
python3 scripts/06_fig_selection.py   # Figure 2 (selection)      -> figures/
python3 scripts/07_targets_table.py   # target annotation table   -> data/targets_annotation.csv
echo "Done. See figures/ and data/."
