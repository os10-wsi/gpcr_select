#!/usr/bin/env python3
"""
style.py
--------
Shared plotting style and palette for all figures, following the clean,
minimal visual language of Beltran, Jiang, Shen & Lehner, "Site-saturation
mutagenesis of 500 human protein domains", Nature 637:885-894 (2025):
Arial-metric sans serif, small type, thin spines, restrained colour.

Colours are colour-vision-deficiency aware and defined once here so every
figure stays consistent. Swap the hex values to match exact journal colours.
"""
import matplotlib as mpl

# Arial is not installed in most Linux environments; Liberation Sans is the
# metric-compatible, visually identical substitute used by many journals.
FONT = "Liberation Sans"

GREY = "#3b3b3b"       # near-black for text / axes
LIGHT = "#9aa0a6"      # light grey for de-emphasised elements
ACCENT = "#d81e5b"     # highlight accent for the selected receptors

# GRAFS classes of the human GPCR superfamily (GRAFS / UniProt labelling).
CLASS_COLORS = {
    "Rhodopsin (A)": "#4878b0",   # blue
    "Secretin (B)":  "#ee854a",   # orange
    "Adhesion":      "#6acc64",   # green
    "Glutamate (C)": "#956cb4",   # purple
    "Frizzled (F)":  "#17becf",   # teal
    "Taste 2 (T2R)": "#8c8c3a",   # olive
    "Other":         "#bbbbbb",
}
CLASS_ORDER = ["Rhodopsin (A)", "Secretin (B)", "Adhesion",
               "Glutamate (C)", "Frizzled (F)", "Taste 2 (T2R)"]

# GPCRdb class labelling (used for the GPCRdb reference tree). Muted palette.
GPCRDB_CLASS_COLORS = {
    "Class A (Rhodopsin)": "#3b6ea5",
    "Class B1 (Secretin)": "#cf7a30",
    "Class B2 (Adhesion)": "#3f9b78",
    "Class C (Glutamate)": "#8a63a8",
    "Class F (Frizzled)":  "#49a7c8",
    "Class T2 (Taste 2)":  "#9a9a46",
}
GPCRDB_CLASS_ORDER = ["Class A (Rhodopsin)", "Class B1 (Secretin)",
                      "Class B2 (Adhesion)", "Class C (Glutamate)",
                      "Class F (Frizzled)", "Class T2 (Taste 2)"]

# Marker colours for the selected receptors, by class (reference-figure palette).
CLASS_MARK = {
    "Class A (Rhodopsin)": "#1f2d7b",   # navy
    "Class B1 (Secretin)": "#1a7a3c",   # green
    "Class B2 (Adhesion)": "#1a7a3c",   # green
    "Class C (Glutamate)": "#9b1f9b",   # magenta
    "Class F (Frizzled)":  "#b11231",   # crimson
    "Class T2 (Taste 2)":  "#8a7a1a",   # olive
}

# Finer ligand-type grouping, used for the 20 selected receptors (Fig. 2).
LIGAND_COLORS = {
    "Aminergic":      "#4878b0",
    "Nucleotide":     "#5aa8c4",
    "Peptide":        "#e4733a",
    "Chemokine":      "#b83c3c",
    "Lipid":          "#6acc64",
    "Class A orphan": "#b0b0b0",
    "Glutamate (C)":  "#956cb4",
    "Frizzled (F)":   "#17becf",
}
LIGAND_ORDER = ["Aminergic", "Nucleotide", "Peptide", "Chemokine", "Lipid",
                "Class A orphan", "Glutamate (C)", "Frizzled (F)"]

# The 20 selected receptors: curated GRAFS class, ligand-type group, endogenous
# ligand (IUPHAR/GPCRdb classification).
TARGETS = {
    "ADRB3":   ("Rhodopsin (A)", "Aminergic",      "noradrenaline/adrenaline"),
    "ADRA2B":  ("Rhodopsin (A)", "Aminergic",      "noradrenaline/adrenaline"),
    "HRH1":    ("Rhodopsin (A)", "Aminergic",      "histamine"),
    "P2RY1":   ("Rhodopsin (A)", "Nucleotide",     "ADP"),
    "P2RY12":  ("Rhodopsin (A)", "Nucleotide",     "ADP"),
    "ADORA2A": ("Rhodopsin (A)", "Nucleotide",     "adenosine"),
    "CXCR1":   ("Rhodopsin (A)", "Chemokine",      "CXCL8/IL-8"),
    "SSTR5":   ("Rhodopsin (A)", "Peptide",        "somatostatin"),
    "GALR1":   ("Rhodopsin (A)", "Peptide",        "galanin"),
    "CCKAR":   ("Rhodopsin (A)", "Peptide",        "cholecystokinin"),
    "MLNR":    ("Rhodopsin (A)", "Peptide",        "motilin"),
    "KISS1R":  ("Rhodopsin (A)", "Peptide",        "kisspeptin"),
    "S1PR4":   ("Rhodopsin (A)", "Lipid",          "sphingosine 1-phosphate"),
    "GPR55":   ("Rhodopsin (A)", "Lipid",          "lysophosphatidylinositol"),
    "PTGER4":  ("Rhodopsin (A)", "Lipid",          "prostaglandin E2"),
    "GPR141":  ("Rhodopsin (A)", "Class A orphan", "orphan"),
    "GPR173":  ("Rhodopsin (A)", "Class A orphan", "orphan"),
    "GPR50":   ("Rhodopsin (A)", "Class A orphan", "orphan"),
    "GPRC5D":  ("Glutamate (C)", "Glutamate (C)",  "orphan (RAIG)"),
    "FZD10":   ("Frizzled (F)",  "Frizzled (F)",   "WNT"),
}


def apply_style():
    mpl.rcParams.update({
        "font.family": FONT,
        "font.size": 7,
        "axes.linewidth": 0.6,
        "axes.edgecolor": GREY,
        "axes.labelcolor": GREY,
        "text.color": GREY,
        "xtick.color": GREY,
        "ytick.color": GREY,
        "xtick.major.width": 0.6,
        "ytick.major.width": 0.6,
        "xtick.major.size": 2.5,
        "ytick.major.size": 2.5,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "legend.frameon": False,
        "figure.dpi": 150,
        "savefig.dpi": 400,
        "svg.fonttype": "none",
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
    })
