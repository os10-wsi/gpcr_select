#!/usr/bin/env python3
"""
05_fig_tree.py
--------------
Figure 1: circular phylogram of the 408 human non-olfactory GPCRs, coloured by
GRAFS class, with the 20 receptors selected for DMS of abundance labelled.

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

GAP_DEG = 12.0          # blank wedge at top
R_TREE = 1.0            # outer radius of the tree tips (max depth)
R_RING0, R_RING1 = 1.05, 1.11   # class colour ring
R_LABEL = 1.145        # where target leader lines end / labels begin


def load_classes():
    g2c = {}
    for r in csv.DictReader(open(os.path.join(DATA, "gpcr_panel.csv"))):
        g2c[r["gene"]] = r["grafs_class"]
    return g2c


def main():
    S.apply_style()
    g2c = load_classes()

    tree = Phylo.read(os.path.join(DATA, "gpcr_tree.nwk"), "newick")
    tree.ladderize()
    terminals = tree.get_terminals()
    n = len(terminals)

    # --- angular positions for leaves (clockwise, gap at top) -------------
    total = 360.0 - GAP_DEG
    start = 90.0 + GAP_DEG / 2.0
    leaf_angle = {}
    for i, lf in enumerate(terminals):
        leaf_angle[id(lf)] = np.deg2rad(start + i * total / (n - 1))

    # --- tip-aligned cladogram radii & node angles ------------------------
    # Radius from topological height so all tips sit on the outer ring; this
    # keeps the 408-tip overview legible (deep branch lengths in a GPCR tree
    # are weakly supported and are not used for layout).
    depth, angle, height = {}, {}, {}

    def set_height(clade):
        if not clade.clades:
            height[id(clade)] = 0
            return 0
        h = 1 + max(set_height(c) for c in clade.clades)
        height[id(clade)] = h
        return h
    set_height(tree.root)
    maxh = height[id(tree.root)]
    depth = {k: R_TREE * (1.0 - v / maxh) for k, v in height.items()}

    def set_angle(clade):
        if not clade.clades:
            angle[id(clade)] = leaf_angle[id(clade)]
        else:
            for c in clade.clades:
                set_angle(c)
            angle[id(clade)] = np.mean([angle[id(c)] for c in clade.clades])
    set_angle(tree.root)

    # --- descendant class (for colouring branches of monophyletic blocks) -
    clade_class = {}

    def desc_class(clade):
        if not clade.clades:
            cl = g2c.get(clade.name.split("|")[0], "Other")
            clade_class[id(clade)] = cl
            return {cl}
        s = set()
        for c in clade.clades:
            s |= desc_class(c)
        clade_class[id(clade)] = next(iter(s)) if len(s) == 1 else None
        return s
    desc_class(tree.root)

    def pol(r, th):
        return r * np.cos(th), r * np.sin(th)

    fig, ax = plt.subplots(figsize=(7.6, 7.6))
    ax.set_aspect("equal"); ax.axis("off")

    # --- draw branches ----------------------------------------------------
    def draw(clade):
        a = angle[id(clade)]
        for c in clade.clades:
            cl = clade_class[id(c)]
            col = S.CLASS_COLORS.get(cl, S.LIGHT) if cl else "#cfcfcf"
            lw = 0.6 if cl else 0.5
            # radial segment from parent depth to child depth at child angle
            r0, r1 = depth[id(clade)], depth[id(c)]
            ac = angle[id(c)]
            x0, y0 = pol(r0, ac); x1, y1 = pol(r1, ac)
            ax.plot([x0, x1], [y0, y1], color=col, lw=lw, solid_capstyle="round", zorder=2)
            draw(c)
        # arc connecting children at this node's depth
        if clade.clades:
            childs = [angle[id(c)] for c in clade.clades]
            amin, amax = min(childs), max(childs)
            cl = clade_class[id(clade)]
            col = S.CLASS_COLORS.get(cl, "#cfcfcf") if cl else "#cfcfcf"
            lw = 0.6 if cl else 0.5
            ths = np.linspace(amin, amax, max(2, int(np.rad2deg(amax - amin) * 1.5)))
            r = depth[id(clade)]
            ax.plot(r * np.cos(ths), r * np.sin(ths), color=col, lw=lw, zorder=2)
    draw(tree.root)

    # --- outer class colour ring (per-leaf wedges -> continuous bands) -----
    step = np.deg2rad(total / (n - 1))
    for lf in terminals:
        a = leaf_angle[id(lf)]
        cl = g2c.get(lf.name.split("|")[0], "Other")
        w = Wedge((0, 0), R_RING1, np.rad2deg(a - step / 2), np.rad2deg(a + step / 2),
                  width=R_RING1 - R_RING0, facecolor=S.CLASS_COLORS.get(cl, S.LIGHT),
                  edgecolor="none", zorder=3)
        ax.add_patch(w)

    # --- selected receptors: tip dot + leader + bold label ----------------
    for lf in terminals:
        gene = lf.name.split("|")[0]
        if gene not in S.TARGETS:
            continue
        a = leaf_angle[id(lf)]
        cl = g2c.get(gene, "Other")
        col = S.CLASS_COLORS.get(cl, S.LIGHT)
        rt = depth[id(lf)]
        # dot at true tip
        xt, yt = pol(rt, a)
        ax.plot([xt], [yt], marker="o", ms=3.4, mfc=col, mec="black",
                mew=0.5, zorder=6)
        # leader line from ring to label radius
        x0, y0 = pol(R_RING1 + 0.005, a); x1, y1 = pol(R_LABEL, a)
        ax.plot([x0, x1], [y0, y1], color="black", lw=0.5, zorder=5)
        deg = np.rad2deg(a) % 360
        rot = deg
        ha = "left"
        if 90 < deg < 270:
            rot = deg + 180
            ha = "right"
        lx, ly = pol(R_LABEL + 0.01, a)
        ax.text(lx, ly, gene, rotation=rot, rotation_mode="anchor",
                ha=ha, va="center", fontsize=6.2, fontweight="bold", zorder=6)

    # --- legend -----------------------------------------------------------
    handles = [Line2D([0], [0], marker="s", ls="", ms=6,
                      mfc=S.CLASS_COLORS[c], mec="none",
                      label=f"{c}") for c in S.CLASS_ORDER]
    handles.append(Line2D([0], [0], marker="o", ls="", ms=5.5, mfc="white",
                          mec="black", mew=0.6, label="Selected for DMS (n = 20)"))
    leg = ax.legend(handles=handles, loc="upper left", bbox_to_anchor=(0.0, 1.0),
                    fontsize=6.6, handletextpad=0.5, labelspacing=0.5,
                    borderpad=0.8, title="GPCR class")
    leg.get_title().set_fontsize(7.2)
    leg.get_title().set_fontweight("bold")

    ax.text(-1.40, 1.40, "a", fontsize=13, fontweight="bold", ha="left", va="top")
    ax.set_xlim(-1.42, 1.42); ax.set_ylim(-1.42, 1.42)
    fig.subplots_adjust(left=0.02, right=0.98, top=0.98, bottom=0.02)

    for ext in ("png", "pdf"):
        fig.savefig(os.path.join(FIG, f"fig1_gpcr_tree.{ext}"), bbox_inches="tight")
    print("wrote figures/fig1_gpcr_tree.png / .pdf")


if __name__ == "__main__":
    main()
