#!/usr/bin/env python3
"""
12_fig_selection.py
-------------------
Figure 2: the two-stage selection and its representativeness.

  b  funnel: human non-olfactory superfamily -> tested for assay compatibility
     (Tango) -> selected for DMS of abundance
  c  breadth retained through selection: receptors per GPCRdb family grouping
     (class-A ligand types + other classes), superfamily / tested / selected
  d  the 20 selected receptors grouped by ligand-type family, with endogenous ligand

Outputs: figures/fig2_selection.(png|pdf)
"""
import csv
import os
from collections import Counter, defaultdict
import numpy as np
import matplotlib.pyplot as plt
from matplotlib import gridspec

import style as S

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
DATA = os.path.join(ROOT, "data")
FIG = os.path.join(ROOT, "figures")


def group_of(cls, ligand_type):
    if cls.startswith("Class A"):
        return ligand_type.replace(" receptors", "").replace(" receptor", "")
    return cls.split(" (")[0]            # "Class B1" etc.


def main():
    S.apply_style()
    panel = list(csv.DictReader(open(os.path.join(DATA, "gpcrdb_panel.csv"))))
    tiers = list(csv.DictReader(open(os.path.join(DATA, "selection_tiers.csv"))))

    total = Counter(group_of(r["class"], r["ligand_type"]) for r in panel)
    tested = Counter(group_of(r["class"], r["ligand_type"]) for r in tiers
                     if r["tested"] == "1" and r["slug"])
    selected = Counter(group_of(r["class"], r["ligand_type"]) for r in tiers
                       if r["selected"] == "1" and r["slug"])

    n_super = len(panel)
    n_tested = sum(1 for r in tiers if r["tested"] == "1" and r["slug"])
    n_sel = sum(1 for r in tiers if r["selected"] == "1")

    fig = plt.figure(figsize=(7.4, 6.2))
    gs = gridspec.GridSpec(2, 2, height_ratios=[1.0, 1.25], width_ratios=[1.0, 1.08],
                           hspace=0.5, wspace=0.5,
                           left=0.16, right=0.97, top=0.9, bottom=0.07)

    # ---- panel b: funnel -------------------------------------------------
    axb = fig.add_subplot(gs[0, 0])
    stages = [("Human non-olfactory\nGPCR superfamily", n_super, "#c9d4e0"),
              ("Tested for assay\ncompatibility (Tango)", n_tested, "#7fa6c9"),
              ("Selected for\nDMS of abundance", n_sel, "#111111")]
    ymax = n_super
    for i, (lab, val, col) in enumerate(stages):
        y = len(stages) - 1 - i
        half = val / ymax / 2
        axb.barh(y, val, height=0.62, color=col, edgecolor="none")
        axb.text(val + n_super * 0.02, y, f"{val}", va="center", ha="left",
                 fontsize=7.5, fontweight="bold")
        axb.text(-n_super * 0.03, y, lab, va="center", ha="right", fontsize=6.6)
    axb.set_xlim(0, n_super * 1.14)
    axb.set_ylim(-0.6, len(stages) - 0.4)
    axb.axis("off")
    axb.set_title("b   Selection funnel", loc="left", fontsize=8, fontweight="bold", x=-0.33)

    # ---- panel c: breadth per family grouping ----------------------------
    axc = fig.add_subplot(gs[0, 1])
    groups = [g for g, _ in total.most_common()]
    # keep meaningful rows; collapse tiny class-A ligand types with 0 tested
    groups = [g for g in groups if total[g] >= 3 or tested.get(g, 0) or selected.get(g, 0)]
    y = np.arange(len(groups))[::-1]
    for yi, g in zip(y, groups):
        axc.barh(yi, total[g], height=0.7, color="#e3e3e3", edgecolor="none", zorder=1)
        if tested.get(g):
            axc.barh(yi, tested[g], height=0.7, color="#7fa6c9", edgecolor="none", zorder=2)
        if selected.get(g):
            axc.barh(yi, selected[g], height=0.7, color="#111111", edgecolor="none", zorder=3)
        axc.text(total[g] + 1.5, yi, str(total[g]), va="center", ha="left",
                 fontsize=5.8, color="#999")
    axc.set_yticks(y); axc.set_yticklabels(groups, fontsize=6.4)
    axc.set_xlabel("receptors")
    axc.set_xlim(0, max(total.values()) * 1.18)
    axc.tick_params(axis="y", length=0)
    axc.spines["left"].set_visible(False)
    axc.set_title("c   Breadth retained through selection", loc="left",
                  fontsize=8, fontweight="bold")
    axc.legend(handles=[
        plt.Rectangle((0, 0), 1, 1, color="#e3e3e3"),
        plt.Rectangle((0, 0), 1, 1, color="#7fa6c9"),
        plt.Rectangle((0, 0), 1, 1, color="#111111")],
        labels=["superfamily", "tested", "selected"],
        fontsize=5.8, loc="lower right", handlelength=1.0, handleheight=1.0,
        labelspacing=0.3, borderpad=0.5)

    # ---- panel d: the 20 by ligand-type family ---------------------------
    axd = fig.add_subplot(gs[1, :]); axd.axis("off")
    axd.set_title("d   The 20 selected receptors by ligand-type family",
                  loc="left", fontsize=8, fontweight="bold", y=1.0)
    groups_d = defaultdict(list)
    for g, (cls, lig, ligand) in S.TARGETS.items():
        groups_d[lig].append((g, ligand))
    present = [g for g in S.LIGAND_ORDER if g in groups_d]
    ncol = 4; col_w = 1.0 / ncol
    for k, grp in enumerate(present):
        col = k % ncol; row = k // ncol
        x0 = 0.01 + col * col_w; y0 = 0.86 - row * 0.52
        color = S.LIGAND_COLORS[grp]
        axd.add_patch(plt.Rectangle((x0, y0 + 0.04), 0.02, 0.05, color=color,
                                    transform=axd.transAxes, clip_on=False))
        axd.text(x0 + 0.03, y0 + 0.065, grp, transform=axd.transAxes,
                 fontsize=7, fontweight="bold", va="center")
        for m, (gene, ligand) in enumerate(sorted(groups_d[grp])):
            yy = y0 - m * 0.082
            axd.text(x0 + 0.03, yy, gene, transform=axd.transAxes,
                     fontsize=6.6, fontweight="bold", va="center")
            axd.text(x0 + 0.03, yy - 0.038, ligand, transform=axd.transAxes,
                     fontsize=5.3, color="#6a6a6a", va="center", style="italic")

    for ext in ("png", "pdf"):
        fig.savefig(os.path.join(FIG, f"fig2_selection.{ext}"), bbox_inches="tight")
    print("wrote figures/fig2_selection.png / .pdf")


if __name__ == "__main__":
    main()
