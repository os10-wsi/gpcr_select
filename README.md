# Selecting 20 GPCRs for deep mutational scanning of abundance

This repository documents and reproduces the selection of **20 G-protein-coupled
receptors (GPCRs)** for deep mutational scanning (DMS) of protein abundance, and
maps them — together with the wider set tested for assay compatibility — onto the
**official GPCRdb reference tree** of the human GPCR superfamily.

Figures follow the clean visual style of Beltran, Jiang, Shen & Lehner,
*"Site-saturation mutagenesis of 500 human protein domains"*, **Nature** 637,
885–894 (2025) — the abundance-PCA stability-DMS study this panel extends to GPCRs.

## Selection strategy (two stages)

| Stage | Set | n |
|---|---|---|
| Human non-olfactory GPCR superfamily | GPCRdb classes A, B1, B2, C, F, T2 | 393 |
| **Tested for experimental (Tango) assay compatibility** | candidate receptors | 59* |
| **Selected for DMS of abundance** | final panel | 20 |

Receptors were chosen on three criteria: **expression**, **experimental assay
compatibility** (a β-arrestin recruitment / Tango screen), and **representative
coverage** of the superfamily. The figures show the assay-compatibility and
coverage stages directly; expression was applied upstream (see Caveats).

\* 60 receptors were tested; `GPR157` is not classified in GPCRdb and so cannot be
placed on the tree, leaving 59 shown.

## Figures

**Figure 1 — the selection funnel on the GPCRdb reference tree**
A radial dendrogram of all 393 human non-olfactory GPCRs in the GPCRdb
classification (class → ligand type → receptor family → receptor), styled after
the GPCRdb / IUPHAR target-family tree. Receptors tested for assay compatibility
(Tango) are open circles; the 20 selected for DMS are filled and labelled in their
class colour (navy = class A, magenta = class C, crimson = class F), with a thick
coloured spoke and chip label. A thin outer band colours each receptor by its
class-A ligand type (or class, for B1/B2/C/F/T2).

![Figure 1](figures/fig1_gpcr_tree.png)

**Figure 2 — representativeness**
(b) the funnel 393 → 59 → 20; (c) receptors per GPCRdb family grouping at each
stage, showing breadth is retained; (d) the 20 by ligand-type family.

![Figure 2](figures/fig2_selection.png)

## The 20 selected receptors

| Ligand-type family | Receptors |
|---|---|
| Aminergic | ADRB3, ADRA2B, HRH1 |
| Nucleotide | ADORA2A, P2RY1, P2RY12 |
| Peptide | SSTR5, GALR1, CCKAR, MLNR, KISS1R |
| Chemokine (Protein) | CXCR1 |
| Lipid | S1PR4, GPR55, PTGER4 |
| Class A orphan | GPR141, GPR173, GPR50 |
| Glutamate (class C) | GPRC5D |
| Frizzled (class F) | FZD10 |

The 20 span five class-A ligand-type families plus class A orphans, class C and
class F, so the panel represents the breadth of the druggable superfamily.
Per-receptor annotation (GPCRdb class, ligand type, family, slug, UniProt) is in
[`data/selection_tiers.csv`](data/selection_tiers.csv).

## The reference tree

The tree topology is the **GPCRdb curated classification** (Class → ligand type →
receptor family → receptor), the field-standard reference, retrieved live from the
GPCRdb REST API. This is an authoritative classification tree rather than a
sequence tree inferred here, so receptor placement and grouping are exactly those
of GPCRdb, not a result of our own alignment.

- GPCRdb: Pándy-Szekeres et al., *Nucleic Acids Res* 51:D395–D402 (2023); https://gpcrdb.org
- Classes shown: A (Rhodopsin), B1 (Secretin), B2 (Adhesion), C (Glutamate),
  F (Frizzled), T2 (Taste 2). Olfactory, vomeronasal and other sensory classes are
  excluded by convention.

## Reproduce

```bash
pip install -r requirements.txt
./run.sh
```

`00_fetch_gpcrdb.py` needs network access to `gpcrdb.org`; raw downloads are cached
under `data/raw/` (git-ignored) so the rest of the pipeline is deterministic.

## Caveats

- **Expression data is not plotted.** Expression was a selection criterion but the
  per-receptor values are not included here; they can be added as a Figure 2 panel
  if provided.
- **FZD10** is in the final 20 but not in the supplied Tango-tested list (the list
  contains no class F receptor); it is shown as selected only. Confirm how its assay
  compatibility was assessed.
- **GPR157** was tested but is not in the GPCRdb classification, so it is listed in
  `data/selection_tiers.csv` but not drawn on the tree.
- The reference tree is GPCRdb's curated classification (a cladogram); it does not
  carry sequence branch lengths.

## Data provenance

- Tree and classification: **GPCRdb REST API** (`gpcrdb.org/services/`).
- Tested set: `data/tango_tested.txt` (user-provided; `-Tango` suffix removed,
  common names mapped to HGNC symbols in `scripts/02_selection_tiers.py`).
- The 20 selected receptors and ligand annotations: `scripts/style.py`.

## Repository layout

```
scripts/   00_fetch_gpcrdb  01_build_tree  02_selection_tiers
           03_fig_tree  04_fig_selection  style.py
data/      gpcrdb_tree.nwk, gpcrdb_panel.csv, selection_tiers.csv, tango_tested.txt
figures/   fig1_gpcr_tree.(png|pdf), fig2_selection.(png|pdf)
run.sh     reproduce everything
```
