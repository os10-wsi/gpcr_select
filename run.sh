#!/usr/bin/env bash
# Reproduce the GPCR selection analysis and figures end to end.
set -euo pipefail
cd "$(dirname "$0")"
python3 scripts/00_fetch_gpcrdb.py     # GPCRdb classification + human receptors -> data/raw/
python3 scripts/01_build_tree.py       # reference tree + panel  -> data/gpcrdb_tree.nwk, gpcrdb_panel.csv
python3 scripts/02_selection_tiers.py  # tested + selected tiers -> data/selection_tiers.csv
python3 scripts/03_fig_tree.py         # Figure 1 (GPCRdb tree)  -> figures/
python3 scripts/04_fig_selection.py    # Figure 2 (selection)    -> figures/
echo "Done. See figures/ and data/."
