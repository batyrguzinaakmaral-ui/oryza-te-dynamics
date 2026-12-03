#!/usr/bin/env python3
"""
plot13_chr1_schematic.py  -- one PNG per species: how chromosome 1 is built from B/C/D blocks.
Input : chr1_segments.tsv (step13) [columns: species,q_chr,label,start,end,n_genes,ref_lo_mb,ref_hi_mb,pct_all]
Output: <outdir>/chr1_<species>.png  (one file per species)
Needs matplotlib. Usage: python3 plot13_chr1_schematic.py --segments chr1_segments.tsv --outdir figs [--species minuta]
"""
import argparse, csv, math, os
from collections import defaultdict
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, Polygon
from matplotlib.lines import Line2D

COL = {"B": "#C44E52", "C": "#4C72B0", "D": "#55A868"}
TITLES = {
    "minuta": "Reciprocal B/C exchange at O. officinalis chr1 position 58.6 Mb",
    "malampuzhaensis": "Reciprocal B/C exchange at O. officinalis chr1 position 58.6 Mb (same place as in minuta)",
    "alta": "D copy intact; C copy split in two, one piece starts with a D segment from another chromosome",
    "grandiglumis": "Same picture as in alta (shared event)",
    "latifolia": "No exchange: one C chromosome and one D chromosome",
}


def fnum(x):
    try:
        v = float(x)
        return None if math.isnan(v) else v
    except ValueError:
        return None


def draw(sp, segs, outdir):
    lanes = defaultdict(list)
    for s in segs:
        lanes[s["q_chr"]].append(s)
    order = sorted(lanes, key=lambda c: sum(((x["lo"] + x["hi"]) / 2) for x in lanes[c] if x["lo"] is not None) /
                   max(1, sum(1 for x in lanes[c] if x["lo"] is not None)))
    n = len(order)
    xmax = max(s["end"] for s in segs) / 1e6
    H, gap = 0.9, 0.9
    fig, ax = plt.subplots(figsize=(11, 1.9 + 1.5 * n))
    y_of = {c: -(i * (H + gap)) for i, c in enumerate(order)}
    for c in order:
        y = y_of[c]
        ax.text(-1.0, y + H / 2, c, ha="right", va="center", fontsize=9, color="#333333")
        for s in sorted(lanes[c], key=lambda z: z["start"]):
            x0, x1 = s["start"] / 1e6, s["end"] / 1e6
            if s["lo"] is None:
                ax.add_patch(Rectangle((x0, y), x1 - x0, H, facecolor="white", edgecolor=COL[s["label"]], hatch="///", lw=1.6))
                txt = f'{s["label"]}  {s["n_genes"]} genes\nno chr1 genes\nTE {s["te"]:.0f}%'
                tc = "#1A1A1A"
            else:
                ax.add_patch(Rectangle((x0, y), x1 - x0, H, facecolor=COL[s["label"]], edgecolor="white", lw=1))
                txt = f'{s["label"]}\nref {s["lo"]:.1f}-{s["hi"]:.1f} Mb\nTE {s["te"]:.0f}%'
                tc = "white"
            ax.text((x0 + x1) / 2, y + H / 2, txt, ha="center", va="center", fontsize=8, color=tc, fontweight="bold", linespacing=1.15,
                    bbox=dict(facecolor="white", edgecolor="none", pad=2.5) if s["lo"] is None else None)
    # ribbons between adjacent lanes for blocks covering the same part of the reference
    for a, b in zip(order, order[1:]):
        for s in lanes[a]:
            for t in lanes[b]:
                if s["lo"] is None or t["lo"] is None:
                    continue
                ov = min(s["hi"], t["hi"]) - max(s["lo"], t["lo"])
                if ov >= 0.5 * min(s["hi"] - s["lo"], t["hi"] - t["lo"]):
                    ya, yb = y_of[a], y_of[b]
                    ax.add_patch(Polygon([(s["start"] / 1e6, ya), (s["end"] / 1e6, ya),
                                          (t["end"] / 1e6, yb + H), (t["start"] / 1e6, yb + H)],
                                         closed=True, facecolor="#999999", alpha=0.22, edgecolor="none"))
    # junction marks
    for c in order:
        ss = sorted(lanes[c], key=lambda z: z["start"])
        for p, q in zip(ss, ss[1:]):
            xj = (p["end"] + q["start"]) / 2e6
            ax.plot([xj, xj], [y_of[c] - 0.08, y_of[c] + H + 0.08], color="black", lw=1.6, ls=(0, (3, 2)))
    ax.set_xlim(-1, xmax + 2)
    ax.set_ylim(-(n - 1) * (H + gap) - 0.5, H + 0.6)
    ax.set_yticks([])
    for sp_ in ("left", "right", "top"):
        ax.spines[sp_].set_visible(False)
    ax.set_xlabel("Position on the chromosome, Mb (gene-bearing region)", fontsize=10)
    fig.suptitle(f"Oryza {sp}: chromosome 1 homeologs", x=0.01, ha="left", fontsize=15, fontweight="bold")
    ax.set_title(TITLES.get(sp, ""), loc="left", fontsize=10.5, color="#333333", pad=8)
    h = [Rectangle((0, 0), 1, 1, facecolor=COL[k]) for k in "BCD"]
    leg = ax.legend(h, ["B subgenome", "C subgenome", "D subgenome"], loc="upper center", bbox_to_anchor=(0.5, -0.22 if n < 3 else -0.14),
                    ncol=3, frameon=False, fontsize=9)
    fig.text(0.01, 0.005, "Blocks: subgenome label from gene similarity (step9). 'ref' = part of O. officinalis chr1 covered by the block. "
             "Grey bands join blocks covering the same reference part. Dashed line = subgenome junction. TE = % of the block.",
             fontsize=7.5, color="#555555", ha="left", va="bottom", wrap=True)
    fig.tight_layout(rect=(0, 0.04, 1, 0.96))
    out = os.path.join(outdir, f"chr1_{sp}.png")
    fig.savefig(out, dpi=200)
    plt.close(fig)
    print("saved", out)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--segments", required=True)
    ap.add_argument("--outdir", default="figs")
    ap.add_argument("--species", default="")
    a = ap.parse_args()
    os.makedirs(a.outdir, exist_ok=True)
    by = defaultdict(list)
    with open(a.segments) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            if a.species and r["species"] != a.species:
                continue
            by[r["species"]].append({"q_chr": r["q_chr"], "label": r["label"], "start": int(r["start"]), "end": int(r["end"]),
                                     "n_genes": int(r["n_genes"]), "lo": fnum(r["ref_lo_mb"]), "hi": fnum(r["ref_hi_mb"]),
                                     "te": float(r.get("pct_all") or 0)})
    for sp, segs in by.items():
        draw(sp, segs, a.outdir)


if __name__ == "__main__":
    main()
