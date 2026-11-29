#!/usr/bin/env python3
"""
03_fig_tree.py
--------------
Figure 1: radial dendrogram of the human non-olfactory GPCR superfamily in the
GPCRdb classification (Class -> ligand type -> receptor family -> receptor),
drawn in the style of the GPCRdb / IUPHAR target-family tree:

  * node-link layout with labelled ligand-type and family nodes,
  * every receptor labelled with its gene name,
  * receptors tested for assay compatibility (Tango) as open circles,
  * the 20 selected for DMS of abundance as filled, class-coloured, bold labels.

Outputs: figures/fig1_gpcr_tree.(png|pdf)
"""
import csv
import json
import os
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Wedge

import style as S

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
DATA = os.path.join(ROOT, "data")
RAW = os.path.join(DATA, "raw")
FIG = os.path.join(ROOT, "figures")

GAP_DEG = 6.0
R_LEAF = 0.80
R_BAND0, R_BAND1 = 0.806, 0.834   # thin ligand-type band just outside the leaves
R_GENE = 0.846                    # gene labels start here
TAGMAP = {"&alpha;": "a", "&beta;": "b", "&gamma;": "g", "&delta;": "d"}

# Ligand-type band colours (class A); other classes take their class colour.
BAND = {
    "Aminergic receptors": "#4e79a7", "Peptide receptors": "#f28e2b",
    "Lipid receptors": "#59a14f", "Nucleotide receptors": "#b07aa1",
    "Protein receptors": "#e15759", "Orphan receptors": "#bab0ac",
    "Sensory receptors": "#d4a6c8", "Alicarboxylic acid receptors": "#edc948",
    "Proton receptors": "#ff9da7", "Melatonin receptors": "#9c755f",
    "Steroid receptors": "#86bcb6", "Retinal receptors": "#76b7b2",
}


def clean(s):
    import re
    s = s or ""
    for k, v in TAGMAP.items():
        s = s.replace(k, v)
    return re.sub(r"<[^>]+>", "", s).strip()


def main():
    S.apply_style()
    fam = json.load(open(os.path.join(RAW, "gpcrdb_families.json")))
    node = {f["slug"]: {"name": clean(f["name"]),
                        "parent": f["parent"]["slug"] if f["parent"] else None}
            for f in fam}

    panel = {r["slug"]: r for r in csv.DictReader(open(os.path.join(DATA, "gpcrdb_panel.csv")))}
    tiers = {r["gene"]: r for r in csv.DictReader(open(os.path.join(DATA, "selection_tiers.csv")))}

    leaves = sorted(panel)                       # classification order
    # needed nodes = leaves + ancestors
    needed = set(leaves)
    for s in leaves:
        p = node[s]["parent"]
        while p:
            needed.add(p)
            p = node[p]["parent"]
    children = {}
    for s in needed:
        p = node[s]["parent"]
        if p in needed:
            children.setdefault(p, []).append(s)
    for k in children:
        children[k].sort()
    roots = [s for s in needed if node[s]["parent"] not in needed]  # expect ['000']

    # depth (edges from the top root)
    depth = {}
    def dep(s):
        p = node[s]["parent"]
        depth[s] = 0 if p not in needed else dep(p) + 1
        return depth[s]
    for s in needed:
        dep(s)
    maxleafdepth = max(depth[s] for s in leaves)

    # leaf angles, internal node = mean of descendant-leaf angles
    total = 360.0 - GAP_DEG
    start = 90.0 + GAP_DEG / 2.0
    ang = {s: np.deg2rad(start + i * total / (len(leaves) - 1)) for i, s in enumerate(leaves)}

    def set_ang(s):
        if s in panel:
            return [ang[s]]
        acc = []
        for c in children.get(s, []):
            acc += set_ang(c)
        ang[s] = float(np.mean(acc))
        return acc
    for r in roots:
        set_ang(r)

    def radius(s):
        if s in panel:
            return R_LEAF
        return R_LEAF * depth[s] / maxleafdepth
    def xy(s):
        r = radius(s); a = ang[s]
        return r * np.cos(a), r * np.sin(a)

    fig, axp = plt.subplots(figsize=(13.5, 13.5))
    axp.set_aspect("equal"); axp.axis("off")

    # edges (thick, dark grey) drawn first
    for s in needed:
        p = node[s]["parent"]
        if p not in needed:
            continue
        x0, y0 = xy(p); x1, y1 = xy(s)
        axp.plot([x0, x1], [y0, y1], color="#4a4a4a", lw=1.3,
                 solid_capstyle="round", zorder=2)

    # internal node circles + labels
    for s in needed:
        if s in panel or s in roots:
            continue
        d = depth[s]; x, y = xy(s)
        axp.plot([x], [y], marker="o", ms=3.2, mfc="white", mec="#4a4a4a",
                 mew=0.8, zorder=4)
        nm = node[s]["name"]
        n_leaf = sum(1 for c in children.get(s, []) for _ in [0]) if False else None
        # count descendant leaves
        def nleaf(t):
            if t in panel: return 1
            return sum(nleaf(c) for c in children.get(t, []))
        nl = nleaf(s)
        # label classes (d==1), ligand types (d==2), families (d==3) with >=2 leaves
        if d == 1:
            nm = nm.replace(" (Rhodopsin)", "").replace(" (Secretin)", "") \
                   .replace(" (Adhesion)", "").replace(" (Glutamate)", "") \
                   .replace(" (Frizzled)", "").replace(" (Taste 2)", "")
            fs, fw = 8.5, "bold"
        elif d == 2:
            fs, fw = 7.0, "bold"
        elif d == 3 and nl >= 2:
            fs, fw = 5.6, "normal"
        else:
            continue
        deg = np.rad2deg(ang[s]) % 360
        rot, ha = deg, "left"
        if 90 < deg < 270:
            rot, ha = deg + 180, "right"
        # place just outside the node along the radius
        rr = radius(s) + 0.012
        lx, ly = rr * np.cos(ang[s]), rr * np.sin(ang[s])
        axp.text(lx, ly, nm, rotation=rot, rotation_mode="anchor", ha=ha,
                 va="center", fontsize=fs, fontweight=fw, color="#1a1a1a", zorder=6,
                 bbox=dict(boxstyle="round,pad=0.12", fc="white", ec="none", alpha=0.92))

    step = np.deg2rad(total / (len(leaves) - 1))

    def band_color(s):
        r = panel[s]
        if r["class"].startswith("Class A"):
            return BAND.get(r["ligand_type"], "#cccccc")
        return S.GPCRDB_CLASS_COLORS.get(r["class"], "#cccccc")

    # thin ligand-type band just outside the leaves
    for s in leaves:
        a = ang[s]
        axp.add_patch(Wedge((0, 0), R_BAND1, np.rad2deg(a - step / 2), np.rad2deg(a + step / 2),
                            width=R_BAND1 - R_BAND0, facecolor=band_color(s),
                            edgecolor="none", zorder=3))

    # callout radius for the selected receptors: aligned outer ring, nudged
    # outward only where neighbours would collide
    R_CALL = 0.95
    import matplotlib.patheffects as pe
    sel = sorted((s for s in leaves if tiers.get(panel[s]["gene"], {}).get("selected") == "1"),
                 key=lambda s: ang[s])
    min_sep = np.deg2rad(2.4)
    label_r = {}
    prev_a, prev_r = -10.0, R_CALL
    for s in sel:
        a = ang[s]
        r = prev_r + 0.042 if (a - prev_a) < min_sep else R_CALL
        label_r[s] = r
        prev_a, prev_r = a, r

    # leaf markers + gene labels
    for s in leaves:
        g = panel[s]["gene"]; cls = panel[s]["class"]
        a = ang[s]; x, y = xy(s)
        ti = tiers.get(g, {})
        tested = ti.get("tested") == "1"
        selected = ti.get("selected") == "1"
        deg = np.rad2deg(a) % 360
        rot, ha = deg, "left"
        if 90 < deg < 270:
            rot, ha = deg + 180, "right"
        gx, gy = R_GENE * np.cos(a), R_GENE * np.sin(a)

        if selected:
            col = S.CLASS_MARK.get(cls, "#1f2d7b")
            rr = label_r[s]
            # simple filled marker (no halo, no box)
            axp.plot([x], [y], marker="o", ms=6.0, mfc=col, mec="white", mew=0.9, zorder=9)
            # long thin coloured leader from the receptor out to the aligned ring
            lx0, ly0 = R_LEAF * np.cos(a), R_LEAF * np.sin(a)
            lx1, ly1 = rr * np.cos(a), rr * np.sin(a)
            axp.plot([lx0, lx1], [ly0, ly1], color=col, lw=0.9, zorder=8)
            # bigger, regular-weight label at the ring
            tx, ty = (rr + 0.006) * np.cos(a), (rr + 0.006) * np.sin(a)
            t = axp.text(tx, ty, g, rotation=rot, rotation_mode="anchor", ha=ha, va="center",
                         fontsize=9.5, color=col, zorder=10)
            t.set_path_effects([pe.withStroke(linewidth=2.2, foreground="white")])
        else:
            if tested:
                axp.plot([x], [y], marker="o", ms=4.2, mfc="white", mec="#222", mew=0.9, zorder=7)
            else:
                axp.plot([x], [y], marker="o", ms=2.6, mfc="white", mec="#9a9a9a", mew=0.6, zorder=5)
            axp.text(gx, gy, g, rotation=rot, rotation_mode="anchor", ha=ha, va="center",
                     fontsize=4.3, color="#333", zorder=4)

    # --- legends ----------------------------------------------------------
    present = [c for c in S.GPCRDB_CLASS_ORDER
               if any(panel[s]["class"] == c and tiers.get(panel[s]["gene"], {}).get("selected") == "1"
                      for s in leaves)]
    handles = [Line2D([0], [0], marker="o", ls="", ms=9, mfc=S.CLASS_MARK[c], mec="white",
                      mew=0.8, label=f"Selected for DMS — {c.split(' (')[0]}") for c in present]
    handles.append(Line2D([0], [0], marker="o", ls="", ms=6, mfc="white", mec="#222",
                          mew=1.0, label="Tested for assay compatibility (Tango)"))
    leg = axp.legend(handles=handles, loc="upper left", bbox_to_anchor=(0.0, 1.0),
                     fontsize=9.5, handletextpad=0.6, labelspacing=0.6, borderpad=0.9,
                     edgecolor="#bbbbbb")
    leg.get_frame().set_linewidth(0.8)
    axp.add_artist(leg)

    # ligand-type band legend (class A) + other classes
    lt_present = []
    for s in leaves:
        if panel[s]["class"].startswith("Class A"):
            lt = panel[s]["ligand_type"]
            if lt not in lt_present:
                lt_present.append(lt)
    lt_present = [lt for lt in BAND if lt in lt_present]
    band_handles = [plt.Rectangle((0, 0), 1, 1, fc=BAND[lt], ec="none",
                                  label=lt.replace(" receptors", "")) for lt in lt_present]
    leg2 = axp.legend(handles=band_handles, loc="lower left", bbox_to_anchor=(0.0, 0.0),
                      fontsize=8, handlelength=1.1, handleheight=1.1, labelspacing=0.3,
                      borderpad=0.8, ncol=2, title="Class A ligand type (band)",
                      edgecolor="#bbbbbb")
    leg2.get_title().set_fontsize(8.5); leg2.get_title().set_fontweight("bold")
    leg2.get_frame().set_linewidth(0.8)

    lim = 1.24
    axp.set_xlim(-lim, lim); axp.set_ylim(-lim, lim)
    fig.subplots_adjust(left=0.01, right=0.99, top=0.99, bottom=0.01)
    for ext in ("png", "pdf"):
        fig.savefig(os.path.join(FIG, f"fig1_gpcr_tree.{ext}"), bbox_inches="tight")
    print("wrote figures/fig1_gpcr_tree.png / .pdf")


def _halo():
    import matplotlib.patheffects as pe
    return pe.withStroke(linewidth=1.6, foreground="white")


if __name__ == "__main__":
    main()
