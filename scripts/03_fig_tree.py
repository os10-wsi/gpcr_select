#!/usr/bin/env python3
"""
11_fig_gpcrdb_tree.py
---------------------
Figure 1: the GPCRdb reference tree of the human non-olfactory GPCR superfamily
(393 receptors, official GPCRdb classification), showing the two-stage selection:

  - receptors tested for experimental (Tango) assay compatibility  -> open rings
  - receptors taken forward to DMS of abundance (n = 20)           -> filled dots + labels

Branches are neutral; class identity is the coloured outer ring with curved
class labels (GPCRdb classification, Pándy-Szekeres et al. 2023).

Outputs: figures/fig1_gpcr_tree.(png|pdf)
"""
import csv
import os
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Wedge
from Bio import Phylo

import style as S

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
DATA = os.path.join(ROOT, "data")
FIG = os.path.join(ROOT, "figures")
os.makedirs(FIG, exist_ok=True)

GAP_DEG = 8.0
R_TREE = 1.0
R_MARK = 1.045           # tier markers
R_RING0, R_RING1 = 1.075, 1.125
R_LABEL = 1.155
R_CLASSLAB = 1.30
BRANCH = "#9a9a9a"


def main():
    S.apply_style()
    panel = {r["gene"]: r for r in csv.DictReader(open(os.path.join(DATA, "gpcrdb_panel.csv")))}
    tiers = {r["gene"]: r for r in csv.DictReader(open(os.path.join(DATA, "selection_tiers.csv")))}

    tree = Phylo.read(os.path.join(DATA, "gpcrdb_tree.nwk"), "newick")
    terminals = tree.get_terminals()          # classification order (do NOT ladderize)
    n = len(terminals)

    total = 360.0 - GAP_DEG
    start = 90.0 + GAP_DEG / 2.0
    leaf_angle = {id(lf): np.deg2rad(start + i * total / (n - 1)) for i, lf in enumerate(terminals)}
    step = np.deg2rad(total / (n - 1))

    # tip-aligned cladogram radii
    height = {}
    def set_h(c):
        if not c.clades:
            height[id(c)] = 0; return 0
        h = 1 + max(set_h(k) for k in c.clades); height[id(c)] = h; return h
    set_h(tree.root)
    maxh = height[id(tree.root)]
    radius = {k: R_TREE * (1 - v / maxh) for k, v in height.items()}

    angle = {}
    def set_a(c):
        if not c.clades:
            angle[id(c)] = leaf_angle[id(c)]
        else:
            for k in c.clades: set_a(k)
            angle[id(c)] = np.mean([angle[id(k)] for k in c.clades])
    set_a(tree.root)

    def pol(r, th): return r * np.cos(th), r * np.sin(th)

    fig, ax = plt.subplots(figsize=(8.2, 8.2))
    ax.set_aspect("equal"); ax.axis("off")

    # branches (neutral grey)
    def draw(c):
        for k in c.clades:
            ak = angle[id(k)]
            x0, y0 = pol(radius[id(c)], ak); x1, y1 = pol(radius[id(k)], ak)
            ax.plot([x0, x1], [y0, y1], color=BRANCH, lw=0.4, solid_capstyle="round", zorder=2)
            draw(k)
        if c.clades:
            ca = [angle[id(k)] for k in c.clades]
            ths = np.linspace(min(ca), max(ca), max(2, int(np.rad2deg(max(ca) - min(ca)) * 1.5)))
            r = radius[id(c)]
            ax.plot(r * np.cos(ths), r * np.sin(ths), color=BRANCH, lw=0.4, zorder=2)
    draw(tree.root)

    # class colour ring + remember class blocks
    gene_order = [lf.name for lf in terminals]
    classes = [panel[g]["class"] for g in gene_order]
    for lf, cls in zip(terminals, classes):
        a = leaf_angle[id(lf)]
        ax.add_patch(Wedge((0, 0), R_RING1, np.rad2deg(a - step / 2), np.rad2deg(a + step / 2),
                           width=R_RING1 - R_RING0,
                           facecolor=S.GPCRDB_CLASS_COLORS.get(cls, "#cccccc"),
                           edgecolor="none", zorder=3))

    # curved class labels at the mid-angle of each contiguous class block
    i = 0
    while i < n:
        j = i
        while j < n and classes[j] == classes[i]:
            j += 1
        mid = (leaf_angle[id(terminals[i])] + leaf_angle[id(terminals[j - 1])]) / 2
        deg = np.rad2deg(mid) % 360
        rot = deg - 90
        if 90 < deg < 270:
            rot = deg + 90
        short = classes[i].split(" (")[0].replace("Class ", "Class ")
        lx, ly = pol(R_CLASSLAB, mid)
        ax.text(lx, ly, short, rotation=rot, rotation_mode="anchor",
                ha="center", va="center", fontsize=7.6, fontweight="bold",
                color=S.GPCRDB_CLASS_COLORS.get(classes[i], "#555"))
        i = j

    # tier markers: tested (open) and selected (filled) + labels
    for lf in terminals:
        g = lf.name
        a = leaf_angle[id(lf)]
        t = tiers.get(g, {})
        tested = t.get("tested") == "1"
        selected = t.get("selected") == "1"
        if tested and not selected:
            x, y = pol(R_MARK, a)
            ax.plot([x], [y], marker="o", ms=3.0, mfc="white", mec="#333333",
                    mew=0.7, zorder=5)
        if selected:
            x, y = pol(R_MARK, a)
            ax.plot([x], [y], marker="o", ms=4.2, mfc="#111111", mec="white",
                    mew=0.5, zorder=7)
            x0, y0 = pol(R_RING1 + 0.004, a); x1, y1 = pol(R_LABEL, a)
            ax.plot([x0, x1], [y0, y1], color="#111111", lw=0.5, zorder=6)
            deg = np.rad2deg(a) % 360
            rot, ha = deg, "left"
            if 90 < deg < 270:
                rot, ha = deg + 180, "right"
            lx, ly = pol(R_LABEL + 0.012, a)
            ax.text(lx, ly, g, rotation=rot, rotation_mode="anchor", ha=ha, va="center",
                    fontsize=6.3, fontweight="bold", zorder=7)

    # legend
    handles = [
        Line2D([0], [0], marker="o", ls="", ms=5.5, mfc="#111111", mec="white",
               mew=0.5, label="Selected for DMS of abundance (n = 20)"),
        Line2D([0], [0], marker="o", ls="", ms=5, mfc="white", mec="#333333",
               mew=0.8, label="Tested for assay compatibility (Tango)"),
    ]
    class_handles = [Line2D([0], [0], marker="s", ls="", ms=6,
                            mfc=S.GPCRDB_CLASS_COLORS[c], mec="none",
                            label=c) for c in S.GPCRDB_CLASS_ORDER]
    leg1 = ax.legend(handles=handles, loc="upper left", bbox_to_anchor=(0.01, 1.0),
                     fontsize=6.8, handletextpad=0.5, labelspacing=0.5, borderpad=0.8,
                     title="Selection stage")
    leg1.get_title().set_fontsize(7.2); leg1.get_title().set_fontweight("bold")
    ax.add_artist(leg1)
    leg2 = ax.legend(handles=class_handles, loc="upper left", bbox_to_anchor=(0.01, 0.86),
                     fontsize=6.4, handletextpad=0.5, labelspacing=0.45, borderpad=0.8,
                     title="GPCRdb class")
    leg2.get_title().set_fontsize(7.2); leg2.get_title().set_fontweight("bold")

    ax.set_xlim(-1.5, 1.5); ax.set_ylim(-1.5, 1.5)
    fig.subplots_adjust(left=0.02, right=0.98, top=0.98, bottom=0.02)
    for ext in ("png", "pdf"):
        fig.savefig(os.path.join(FIG, f"fig1_gpcr_tree.{ext}"), bbox_inches="tight")
    print("wrote figures/fig1_gpcr_tree.png / .pdf")


if __name__ == "__main__":
    main()
