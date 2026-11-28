#!/usr/bin/env python3
"""
06_fig_selection.py
-------------------
Figure 2: why these 20 receptors are a representative panel.

  b  coverage of the superfamily: receptors selected vs. total, per GRAFS class
  c  the 20 receptors grouped by ligand-type family (breadth of signalling)
  d  sequence-space coverage: 7TM identity of every receptor to its nearest
     selected target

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

AA = "ACDEFGHIKLMNPQRSTVWY"
CODE = {c: i + 1 for i, c in enumerate(AA)}


def read_aln(path):
    names, seqs, buf = [], [], []
    for line in open(path):
        if line.startswith(">"):
            if buf:
                seqs.append("".join(buf)); buf = []
            names.append(line[1:].strip().split("|")[0])
        else:
            buf.append(line.strip())
    if buf:
        seqs.append("".join(buf))
    arr = np.zeros((len(seqs), len(seqs[0])), dtype=np.uint8)
    for i, s in enumerate(seqs):
        arr[i] = [CODE.get(c, 0) for c in s]
    return names, arr


def main():
    S.apply_style()
    panel = list(csv.DictReader(open(os.path.join(DATA, "gpcr_panel.csv"))))
    cls_total = Counter(r["grafs_class"] for r in panel)
    cls_sel = Counter(r["grafs_class"] for r in panel if r["is_target"] == "1")

    names, arr = read_aln(os.path.join(DATA, "panel_7tm_aln.fasta"))
    idx = {g: i for i, g in enumerate(names)}
    tgt_idx = [idx[g] for g in S.TARGETS]
    nongap = arr != 0

    # nearest-target 7TM identity for every non-target receptor
    nearest = []
    for i, g in enumerate(names):
        if g in S.TARGETS:
            continue
        best = 0.0
        ai = arr[i]; ni = nongap[i]
        for j in tgt_idx:
            both = ni & nongap[j]
            comp = both.sum()
            if comp == 0:
                continue
            ident = ((ai == arr[j]) & both).sum() / comp
            if ident > best:
                best = ident
        nearest.append(best * 100)
    nearest = np.array(nearest)

    fig = plt.figure(figsize=(7.2, 5.6))
    gs = gridspec.GridSpec(2, 2, height_ratios=[1.0, 1.15], width_ratios=[1.05, 1.0],
                           hspace=0.55, wspace=0.42,
                           left=0.11, right=0.97, top=0.90, bottom=0.09)

    # ---- panel b: coverage per class (lollipop, log x) -------------------
    axb = fig.add_subplot(gs[0, 0])
    order = [c for c in S.CLASS_ORDER if cls_total.get(c)]
    y = np.arange(len(order))[::-1]
    for yi, c in zip(y, order):
        tot = cls_total[c]; sel = cls_sel.get(c, 0)
        axb.plot([1, tot], [yi, yi], color="#d7d7d7", lw=2.4, solid_capstyle="round", zorder=1)
        axb.scatter([tot], [yi], s=26, color="#b9b9b9", zorder=2, edgecolor="none")
        if sel:
            axb.scatter([sel], [yi], s=30, color=S.CLASS_COLORS[c], zorder=3,
                        edgecolor="black", linewidth=0.5)
        axb.text(tot * 1.18, yi, f"{sel}/{tot}", va="center", ha="left", fontsize=6.2)
    axb.set_xscale("log")
    axb.set_xlim(0.8, 900)
    axb.set_yticks(y); axb.set_yticklabels(order, fontsize=6.6)
    axb.set_xlabel("receptors (log scale)")
    axb.set_title("b   Coverage of the GPCR superfamily", loc="left",
                  fontsize=8, fontweight="bold")
    axb.spines["left"].set_visible(False)
    axb.tick_params(axis="y", length=0)

    # ---- panel d: sequence-space coverage --------------------------------
    axd = fig.add_subplot(gs[0, 1])
    axd.hist(nearest, bins=np.arange(10, 101, 5), color="#9db8d2",
             edgecolor="white", linewidth=0.5)
    med = np.median(nearest)
    axd.axvline(med, color=S.ACCENT, lw=1.2)
    axd.text(med + 1.5, axd.get_ylim()[1] * 0.92, f"median {med:.0f}%",
             color=S.ACCENT, fontsize=6.4, va="top")
    axd.set_xlabel("7TM identity to nearest selected receptor (%)")
    axd.set_ylabel("receptors")
    axd.set_title("d   Sequence-space coverage", loc="left",
                  fontsize=8, fontweight="bold")

    # ---- panel c: the 20 by ligand-type family ---------------------------
    axc = fig.add_subplot(gs[1, :])
    axc.axis("off")
    axc.set_title("c   The 20 selected receptors span GPCR ligand-type families",
                  loc="left", fontsize=8, fontweight="bold", y=1.0)

    groups = defaultdict(list)
    for g, (cls, lig, ligand) in S.TARGETS.items():
        groups[lig].append((g, ligand))
    present = [g for g in S.LIGAND_ORDER if g in groups]

    ncol = 4
    col_w = 1.0 / ncol
    rows_per = {}
    # place group blocks in a grid
    for k, grp in enumerate(present):
        col = k % ncol
        row = k // ncol
        x0 = 0.01 + col * col_w
        y0 = 0.86 - row * 0.5
        color = S.LIGAND_COLORS[grp]
        axc.add_patch(plt.Rectangle((x0, y0 + 0.04), 0.022, 0.05, color=color,
                                    transform=axc.transAxes, clip_on=False))
        axc.text(x0 + 0.032, y0 + 0.065, grp, transform=axc.transAxes,
                 fontsize=7, fontweight="bold", va="center")
        for m, (gene, ligand) in enumerate(sorted(groups[grp])):
            yy = y0 - m * 0.075
            axc.text(x0 + 0.032, yy, gene, transform=axc.transAxes,
                     fontsize=6.6, fontweight="bold", va="center")
            axc.text(x0 + 0.032, yy - 0.035, ligand, transform=axc.transAxes,
                     fontsize=5.4, color="#6a6a6a", va="center", style="italic")

    for ext in ("png", "pdf"):
        fig.savefig(os.path.join(FIG, f"fig2_selection.{ext}"), bbox_inches="tight")
    print("wrote figures/fig2_selection.png / .pdf")
    print(f"nearest-target identity: median {med:.1f}%, min {nearest.min():.1f}%, "
          f"max {nearest.max():.1f}%")


if __name__ == "__main__":
    main()
