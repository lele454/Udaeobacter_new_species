#!/usr/bin/env python3
"""19_fig_cazy_heatmap.py - Figure 3: CAZy family x genome heatmap of the 40 types.

Usage:
    python3 scripts/19_fig_cazy_heatmap.py [DATA_DIR] [OUTPUT_DIR]

DATA_DIR must hold cazy_hits.tsv and TableS3_species_details.tsv
(default: tabelas/ at the repository root).
OUTPUT_DIR receives cazy_heatmap.pdf (default: figuras_principais/ at the root;
created if absent).
"""
import csv, re, sys, collections
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap, BoundaryNorm
from matplotlib.lines import Line2D

BASE = Path(__file__).resolve().parent.parent
D = Path(sys.argv[1]).expanduser() if len(sys.argv) > 1 else BASE / "tabelas"
SAIDA = Path(sys.argv[2]).expanduser() if len(sys.argv) > 2 else BASE / "figuras_principais"
HITS, META = D / "cazy_hits.tsv", D / "TableS3_species_details.tsv"
for f in (HITS, META):
    if not f.exists():
        sys.exit("arquivo nao encontrado: %s" % f)
SAIDA.mkdir(parents=True, exist_ok=True)

# Methods:
# 1. dbCAN HMM hits for the 40 type genomes, collapsed from subfamily to parent family.
# 2. A protein is counted once per parent family, so subfamily hits do not multiply it.
# 3. Rows are the families bearing on polymer degradation, in four functional groups;
#    glycosyltransferases (biosynthetic) are left out. All-zero rows are kept, as the
#    absence is the result. GH26, the one widely exported family, is marked in red.
# 4. Columns are the 40 type genomes, ordered by clade then species name.

def parent(f):
    return re.sub(r"_\d+$", "", f)

prot_fam = collections.defaultdict(set)
with open(HITS, newline="") as fh:
    for r in csv.DictReader(fh, delimiter="\t"):
        prot_fam[(r["assembly"], parent(r["cazy_family"]))].add(r["protein"])

meta = {}
with open(META, newline="") as fh:
    for r in csv.DictReader(fh, delimiter="\t"):
        meta[r["Type genome"]] = (r["Clade"], r["Species"].replace("Udaeobacter ", "U. "))

cols = sorted(meta, key=lambda a: (meta[a][0], meta[a][1]))
clades = [meta[a][0] for a in cols]
names = [meta[a][1] for a in cols]

GRUPOS = [
    ("Starch and\nglycogen", ["GH13", "GH57", "GH77", "GH15", "CBM48"]),
    ("Oligosaccharides\nand cell envelope",
     ["GH3", "GH2", "GH94", "GH130", "GH109", "GH188", "GH23", "GH25", "GH26",
      "CE1", "CE3", "CE4", "CE9", "CE11"]),
    ("Auxiliary\nredox", ["AA1", "AA3", "AA4", "AA7", "AA18"]),
    ("Polymer\nbackbone",
     ["GH18", "GH5", "GH28", "GH6", "GH9", "GH10", "GH11", "GH12", "GH48", "AA2"]),
]
rows, blocos, k = [], [], 0
for g, fams in GRUPOS:
    blocos.append((g, k, k + len(fams) - 1))
    rows += fams
    k += len(fams)
M = np.array([[len(prot_fam.get((a, f), ())) for a in cols] for f in rows], float)

plt.rcParams.update({
    "font.size": 9, "axes.labelsize": 9, "axes.titlesize": 9,
    "legend.fontsize": 8, "xtick.labelsize": 8, "ytick.labelsize": 8,
    "xtick.direction": "out", "ytick.direction": "out",
    "savefig.dpi": 400, "savefig.bbox": "tight", "pdf.fonttype": 42, "ps.fonttype": 42,
})

fig = plt.figure(figsize=(7.0, 6.2))
gs = fig.add_gridspec(2, 2, width_ratios=[1.0, 0.022], height_ratios=[0.032, 1.0],
                      wspace=0.03, hspace=0.015,
                      left=0.215, right=0.935, top=0.985, bottom=0.205)
axs = fig.add_subplot(gs[0, 0])
axh = fig.add_subplot(gs[1, 0])
cax = fig.add_subplot(gs[1, 1])

bnd = [0, 1, 2, 4, 8, 16, 32, 64]
cores8 = ["#FFFFFF", "#DCE6F2", "#B4CBE4", "#86A9D1",
          "#5B85BB", "#36609E", "#1A3A6B", "#0C1F3D"]
cmap = ListedColormap(cores8)
im = axh.imshow(M, aspect="auto", cmap=cmap, norm=BoundaryNorm(bnd, len(cores8), extend="max"))

axh.set_xticks(range(len(cols)))
axh.set_xticklabels(names, rotation=90, style="italic", fontsize=8)
axh.set_yticks(range(len(rows)))
axh.set_yticklabels(rows, fontsize=8)
for t, f in zip(axh.get_yticklabels(), rows):
    t.set_color("#C0392B" if f == "GH26" else "#333333")
    if f == "GH26":
        t.set_fontweight("bold")
axh.tick_params(axis="y", length=0, pad=2)
axh.tick_params(axis="x", length=2)
for s in axh.spines.values():
    s.set_linewidth(0.5)
    s.set_color("#999999")
axh.set_xticks(np.arange(-.5, len(cols), 1), minor=True)
axh.set_yticks(np.arange(-.5, len(rows), 1), minor=True)
axh.grid(which="minor", color="#E8E8E8", linewidth=0.3)
axh.tick_params(which="minor", length=0)
axh.set_ylim(len(rows) - .5, -.5)

cl_u = sorted(set(clades))
cl_col = plt.get_cmap("Greys")(np.linspace(0.16, 0.60, len(cl_u)))
axs.set_xlim(-.5, len(cols) - .5)
axs.set_ylim(0, 1)
axs.axis("off")
for j, c in enumerate(clades):
    axs.add_patch(plt.Rectangle((j - .5, 0), 1, 1, color=cl_col[cl_u.index(c)], lw=0))
for c in cl_u:
    idx = [j for j, x in enumerate(clades) if x == c]
    if len(idx) >= 3:
        axs.text(np.mean(idx), 0.5, c, ha="center", va="center", fontsize=8,
                 color="white" if cl_u.index(c) > 2 else "black")
axs.text(len(cols) - 0.3, 0.5, "clade", ha="left", va="center", fontsize=8, color="#6B6B6B")

cb = fig.colorbar(im, cax=cax)
cb.set_label("proteins per genome", fontsize=8)
cb.ax.tick_params(labelsize=8)
cb.set_ticks([0, 2, 8, 32])
cb.outline.set_linewidth(0.5)
cb.outline.set_edgecolor("#999999")

fig.canvas.draw()
for g, i0, i1 in blocos:
    y0 = fig.transFigure.inverted().transform(axh.transData.transform((0, i0 - 0.35)))[1]
    y1 = fig.transFigure.inverted().transform(axh.transData.transform((0, i1 + 0.35)))[1]
    fig.add_artist(Line2D([0.148, 0.148], [y0, y1], color="#999999", lw=0.8,
                          solid_capstyle="butt"))
    fig.text(0.118, (y0 + y1) / 2, g, rotation=90, ha="center", va="center",
             fontsize=8, fontweight="bold", linespacing=0.95)

out = SAIDA / "cazy_heatmap.pdf"
fig.savefig(out)
plt.close(fig)
print("figura escrita em %s" % out)
print("--- CONCLUIDO ---")
