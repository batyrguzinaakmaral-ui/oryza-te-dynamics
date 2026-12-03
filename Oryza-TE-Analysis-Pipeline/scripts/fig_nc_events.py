#!/usr/bin/env python3
"""Figures for the ncomms2024 (phased, 9 species) analysis. One PNG per event / figure.
usage: fig_nc_events.py DATA_DIR OUT_DIR"""
import sys, os, re, csv, textwrap
from collections import defaultdict, Counter
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch

D, OUT = sys.argv[1], sys.argv[2]
os.makedirs(OUT, exist_ok=True)
COL = {"B": "#C44E52", "C": "#4C72B0", "D": "#55A868"}
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 10})

def rd(p):
    with open(p) as f:
        return list(csv.DictReader(f, delimiter="\t"))

segs = defaultdict(list)
for r in rd(f"{D}/te_atlas_step9_nc/subgenome_segments.tsv"):
    segs[(r["species"], r["seq"])].append((int(r["start"]), int(r["end"]), r["label"], int(r["n_genes"])))
lens = {}
for r in rd(f"{D}/te_atlas_step4_nc/genome_seq_lengths.tsv"):
    m = re.match(r"ncomms2024_Oryza_([a-z]+)_", r["genome"])
    lens[(m.group(1), r["seqid"])] = int(r["length"])

orth = {}
def orth_for(sp):
    if sp in orth:
        return orth[sp]
    g = defaultdict(list)
    p = f"{D}/te_atlas_step4_nc/busco_orthologs_{sp}_vs_officinalis.tsv"
    if os.path.exists(p):
        for r in rd(p):
            if r["q_seq"]:
                g[r["q_seq"]].append((int(r["q_start"]), r["ref_seq"], int(r["ref_start"]) / 1e6))
    orth[sp] = g
    return g

def origin(sp, ch, s, e):
    """dominant reference chromosome (+ range) of the genes inside a segment"""
    rows = [x for x in orth_for(sp).get(ch, []) if s <= x[0] <= e and x[1].startswith("chr")]
    if len(rows) < 5:
        return ""
    c = Counter(x[1] for x in rows)
    top, n = c.most_common(1)[0]
    pos = sorted(x[2] for x in rows if x[1] == top)
    lo, hi = pos[int(0.03 * (len(pos) - 1))], pos[int(0.97 * (len(pos) - 1))]
    txt = f"ref {top}  {lo:.0f}-{hi:.0f} Mb"
    if n / len(rows) < 0.85:
        c2 = c.most_common(2)[1][0]
        txt += f" (+{c2})"
    return txt

def event_fig(fname, sp, chroms, title, sub, note, xmax=None):
    S = 1.7
    n = len(chroms)
    fig, ax = plt.subplots(figsize=(11, 2.9 + 1.0 * n))
    mx = 0
    for i, ch in enumerate(chroms):
        y = (n - 1 - i) * S
        L = lens.get((sp, ch), 0) / 1e6
        mx = max(mx, L)
        ax.barh(y, L, height=0.55, color="#ececec", edgecolor="#bbbbbb", lw=0.6, zorder=1)
        ss = sorted(segs.get((sp, ch), []))
        for k, (s_, e_, lab, ng) in enumerate(ss):
            ax.barh(y, (e_ - s_) / 1e6, left=s_ / 1e6, height=0.55, color=COL[lab], edgecolor="white", lw=0.8, zorder=2)
            org = origin(sp, ch, s_, e_)
            w = (e_ - s_) / 1e6
            xc = s_ / 1e6 + w / 2
            if w > 11:
                ax.text(xc, y, f"{lab}  {ng} genes\n{org}", ha="center", va="center", color="white",
                        fontsize=8.8, fontweight="bold", zorder=3, linespacing=1.25)
            else:
                ax.text(xc, y + 0.36, f"{lab}  {ng} genes\n{org}", ha="center", va="bottom", color=COL[lab],
                        fontsize=8.4, fontweight="bold", zorder=3, linespacing=1.2)
            if k > 0:
                xj = s_ / 1e6
                ax.plot([xj, xj], [y - 0.38, y + 0.38], color="black", lw=2, ls=(0, (2, 1.2)), zorder=4)
        ax.text(-0.015 * (xmax or 70), y, ch, ha="right", va="center", fontsize=11, fontweight="bold")
    ax.set_xlim(-0.05 * (xmax or mx * 1.05), (xmax or mx * 1.05))
    ax.set_ylim(-0.7, (n - 1) * S + 1.15)
    ax.set_yticks([])
    for s_ in ("left", "right", "top"):
        ax.spines[s_].set_visible(False)
    ax.set_xlabel("Position on the chromosome, Mb")
    fig.text(0.015, 0.975, title, fontsize=15, fontweight="bold", va="top")
    fig.text(0.015, 0.905, textwrap.fill(sub, 135), fontsize=10.5, va="top", color="#333333")
    handles = [Patch(color=COL[k], label=f"{k} subgenome") for k in "BCD" if any(
        lab == k for ch in chroms for (_, _, lab, _) in segs.get((sp, ch), []))]
    fig.legend(handles=handles, loc="lower center", bbox_to_anchor=(0.5, 0.115), ncol=3, frameon=False)
    fig.text(0.015, 0.012, textwrap.fill(note, 190), fontsize=7.8, color="#555555", va="bottom")
    fig.subplots_adjust(left=0.07, right=0.98, top=0.83, bottom=0.27)
    fig.savefig(os.path.join(OUT, fname), dpi=200)
    plt.close(fig)

NOTE = ("Blocks: subgenome label by gene similarity (step9). 'ref' = where the genes of the block lie in O. officinalis "
        "(ncomms2024), middle 94% of genes. Dashed line = subgenome junction. Grey = whole chromosome. ncomms2024 phased assemblies.")

# 1. BBCC chr1
for sp, cap in [("minuta", "O. minuta"), ("malampuzhaensis", "O. malampuzhaensis")]:
    event_fig(f"event1_BBCC_chr1_{sp}.png", sp, ["B1", "C1"], f"{cap}: B/C exchange on chromosome 1",
              "Reciprocal exchange of the distal end (reference chr1, ~57-68 Mb); ~214-216 genes move B->C and C->B",
              NOTE, xmax=68)
event_fig("event1_BBCC_chr1_punctata_control.png", "punctata", ["B1", "C1"], "O. punctata (BBCC): no exchange on chromosome 1",
          "Control: both homeologs keep a single subgenome along their whole length", NOTE, xmax=68)
# 2. CCDD chr2
for sp, cap in [("alta", "O. alta"), ("grandiglumis", "O. grandiglumis")]:
    event_fig(f"event2_CCDD_chr2_{sp}.png", sp, ["C2", "D2"], f"{cap}: C/D exchange on chromosome 2",
              "Homeologous C2 and D2 swap their ends (reference chr2 ~41 Mb onward); 303 genes each way", NOTE, xmax=68)
event_fig("event2_CCDD_chr2_latifolia_control.png", "latifolia", ["C2", "D2"], "O. latifolia: no exchange on chromosome 2",
          "Control: the third CCDD species keeps C2 and D2 intact", NOTE, xmax=68)
# 3. C7 / D4
for sp, cap in [("alta", "O. alta"), ("grandiglumis", "O. grandiglumis")]:
    event_fig(f"event3_CCDD_C7_D4_{sp}.png", sp, ["C7", "D4"], f"{cap}: terminal exchange between C7 and D4",
              "Ends of two non-homeologous chromosomes (reference chr7 and chr4) are swapped; unequal size (158 vs ~30 genes)",
              NOTE, xmax=68)
# 4. ring chr1 / chr3 / chr6
for sp, cap in [("alta", "O. alta"), ("grandiglumis", "O. grandiglumis")]:
    event_fig(f"event4_CCDD_ring_chr1_chr3_chr6_{sp}.png", sp, ["C1", "C6", "D3"],
              f"{cap}: chromosome arms moved between chr1, chr3 and chr6",
              "C1 starts with a D block from chr3; the chr1 short arm sits on C6; D3 starts with a C block from chr6",
              NOTE + " Reading of the ring is inferred from collinearity breaks; confirm with a dot plot or Hi-C.", xmax=68)
event_fig("event4_CCDD_ring_latifolia_control.png", "latifolia", ["C1", "C6", "D3"], "O. latifolia: chr1, chr3 and chr6 intact",
          "Control", NOTE, xmax=68)

# 5. tree
def parse(nw):
    pos = 0
    def node():
        nonlocal pos
        if nw[pos] == "(":
            pos += 1
            kids = [node()]
            while nw[pos] == ",":
                pos += 1
                kids.append(node())
            pos += 1
            lab = ""
            while nw[pos] not in ":,);":
                lab += nw[pos]; pos += 1
        else:
            lab = ""
            while nw[pos] not in ":,);":
                lab += nw[pos]; pos += 1
            kids = []
        bl = 0.0
        if nw[pos] == ":":
            pos += 1
            s = ""
            while nw[pos] not in ",);":
                s += nw[pos]; pos += 1
            bl = float(s)
        return {"kids": kids, "lab": lab, "bl": bl}
    return node()

tree = parse(open(f"{D}/te_atlas_step8_nc/tree.nwk").read().strip())
leaves = []
def order(n):
    if not n["kids"]:
        leaves.append(n); return
    for k in n["kids"]:
        order(k)
order(tree)
for i, l in enumerate(leaves):
    l["y"] = i
def place(n, x):
    n["x"] = x + n["bl"]
    for k in n["kids"]:
        place(k, n["x"])
    if n["kids"]:
        n["y"] = sum(k["y"] for k in n["kids"]) / len(n["kids"])
place(tree, 0)
fig, ax = plt.subplots(figsize=(9, 7))
def draw(n):
    for k in n["kids"]:
        ax.plot([n["x"], n["x"]], [n["y"], k["y"]], color="#555", lw=1.2)
        ax.plot([n["x"], k["x"]], [k["y"], k["y"]], color="#555", lw=1.2)
        draw(k)
draw(tree)
NAMES = {"minuta": "O. minuta", "malampuzhaensis": "O. malampuzhaensis", "punctata": "O. punctata (BBCC)",
         "punctataBB": "O. punctata (BB, diploid)", "alta": "O. alta", "latifolia": "O. latifolia",
         "grandiglumis": "O. grandiglumis", "officinalis": "O. officinalis", "rhizomatis": "O. rhizomatis",
         "eichingeri": "O. eichingeri"}
for l in leaves:
    sp, sg = l["lab"].rsplit("_", 1)
    ax.plot(l["x"], l["y"], "o", color=COL[sg], ms=9, zorder=3)
    ax.text(l["x"] + 0.0012, l["y"], f"{NAMES.get(sp, sp)}  [{sg}]", va="center", fontsize=10, color=COL[sg])
ax.set_xlim(-0.001, 0.056); ax.set_yticks([]); ax.set_xlabel("amino-acid k-mer distance (BUSCO proteins, 6140 genes)")
for s_ in ("left", "right", "top"):
    ax.spines[s_].set_visible(False)
ax.set_title("Subgenome tree of the CC-clade polyploids (9 species)", loc="left", fontweight="bold", fontsize=14)
ax.legend(handles=[Patch(color=COL[k], label=f"{k} subgenome") for k in "BCD"], loc="lower right", frameon=False)
fig.text(0.01, 0.01, "Each polyploid contributes one leaf per subgenome. Unrooted; the root shown is arbitrary.\n"
         "Diploid references: punctata BB (B); officinalis, rhizomatis, eichingeri (C).", fontsize=8, color="#555")
fig.tight_layout(rect=(0, 0.05, 1, 1))
fig.savefig(os.path.join(OUT, "fig_tree_subgenomes.png"), dpi=200); plt.close(fig)

# 6. TE per subgenome leaf
rows = rd(f"{D}/te_atlas_step12_nc/leaf_te_table.tsv")
orderL = ["officinalis_C", "rhizomatis_C", "eichingeri_C", "minuta_B", "minuta_C", "malampuzhaensis_B", "malampuzhaensis_C",
          "punctata_B", "punctata_C", "alta_C", "alta_D", "latifolia_C", "latifolia_D", "grandiglumis_C", "grandiglumis_D"]
tab = {r["leaf"]: r for r in rows}
fig, ax = plt.subplots(figsize=(11, 5.2))
for i, lf in enumerate(orderL):
    r = tab[lf]
    ltr, dna, allp = float(r["pct_LTR"]), float(r["pct_DNA"]), float(r["pct_all"])
    oth = max(allp - ltr - dna, 0)
    ax.bar(i, ltr, color="#7a6c9c", width=0.7)
    ax.bar(i, dna, bottom=ltr, color="#e0a64f", width=0.7)
    ax.bar(i, oth, bottom=ltr + dna, color="#c7c7c7", width=0.7)
    ax.text(i, allp + 0.8, f"{allp:.0f}", ha="center", fontsize=9)
    ax.text(i, 2.0, lf.split("_")[1], ha="center", va="center", color="white", fontsize=10, fontweight="bold",
            bbox=dict(boxstyle="round,pad=0.25", fc=COL[lf.split("_")[1]], ec="white", lw=1))
ax.set_xticks(range(len(orderL)))
ax.set_xticklabels([NAMES[l.split("_")[0]].replace("O. ", "") for l in orderL], fontsize=9, rotation=40, ha="right")
ax.set_ylim(0, 72); ax.set_ylabel("% of the subgenome")
for s_ in ("right", "top"):
    ax.spines[s_].set_visible(False)
for x0, x1, t in [(-0.4, 2.4, "CC"), (2.6, 8.4, "BBCC"), (8.6, 14.4, "CCDD")]:
    ax.text((x0 + x1) / 2, 69, t, ha="center", fontweight="bold")
    ax.plot([x0, x1], [67.5, 67.5], color="#888")
ax.legend(handles=[Patch(color="#7a6c9c", label="LTR"), Patch(color="#e0a64f", label="DNA (TIR + Helitron)"),
                   Patch(color="#c7c7c7", label="other / unclassified")], loc="upper center", bbox_to_anchor=(0.5, -0.30), ncol=3, frameon=False)
ax.set_title("TE content per subgenome (ncomms2024)", loc="left", fontweight="bold", fontsize=14)
fig.text(0.01, 0.01, "Letter in the bar = subgenome (red B, blue C, green D). Number above bar = total TE %. EDTA TEanno, 250 kb windows assigned to subgenomes by step9.",
         fontsize=8, color="#555")
fig.tight_layout(rect=(0, 0.03, 1, 1))
fig.savefig(os.path.join(OUT, "fig_te_per_subgenome.png"), dpi=200); plt.close(fig)

# 7. name vs label heatmap
nv = rd(f"{D}/te_atlas_step15_nc/name_vs_label.tsv")
rowsH = []
for sp in ["minuta", "malampuzhaensis", "punctata", "alta", "latifolia", "grandiglumis"]:
    for sg in ("B", "C", "D"):
        c = [r for r in nv if r["species"] == sp and r["name_letter"] == sg]
        if c:
            rowsH.append((sp, sg, c))
import numpy as np
M = np.full((len(rowsH), 12), np.nan)
for i, (sp, sg, c) in enumerate(rowsH):
    for r in c:
        k = int(re.sub(r"\D", "", r["chrom"])) - 1
        M[i, k] = float(r["pct_minor"])
fig, ax = plt.subplots(figsize=(10, 5.3))
im = ax.imshow(M, cmap="YlOrRd", vmin=0, vmax=50, aspect="auto")
ax.set_xticks(range(12)); ax.set_xticklabels(range(1, 13)); ax.set_xlabel("chromosome number")
ax.set_yticks(range(len(rowsH))); ax.set_yticklabels([f"{NAMES[s].replace('O. ','')}  {g}" for s, g, _ in rowsH])
for i in range(M.shape[0]):
    for j in range(12):
        if not np.isnan(M[i, j]) and M[i, j] > 5:
            ax.text(j, i, f"{M[i, j]:.0f}", ha="center", va="center", fontsize=8.5, color="black")
cb = fig.colorbar(im, ax=ax, fraction=0.03); cb.set_label("% genes from the other subgenome")
ax.set_title("Which chromosomes carry genes of the other subgenome?", loc="left", fontweight="bold", fontsize=14)
fig.text(0.01, 0.01, "Chromosome names from the ncomms2024 assemblies (B/C/D); colour = share of genes whose similarity points to another subgenome. Numbers shown when >5%.",
         fontsize=8, color="#555")
fig.tight_layout(rect=(0, 0.03, 1, 1))
fig.savefig(os.path.join(OUT, "fig_name_vs_label_heatmap.png"), dpi=200); plt.close(fig)
print("ok", os.listdir(OUT))
