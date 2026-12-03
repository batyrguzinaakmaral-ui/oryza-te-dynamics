#!/usr/bin/env python3
"""
plot14_chromosome_portrait.py -- one PNG per chromosome, head to toe, from step14 output.
Tracks (top to bottom): subgenome | TE families (stacked) | intact TE | BUSCO genes | reference position of orthologs (collinearity)
Usage: python3 plot14_chromosome_portrait.py --table portrait_minuta_CM106827.1.tsv [--title "O. minuta chr CM106827.1"] [--outdir figs]
Needs matplotlib (run on your PC, not on HPC).
"""
import argparse, csv, os
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

SUB = {"B": "#C44E52", "C": "#4C72B0", "D": "#55A868", "": "#DDDDDD"}
FAM = [("Gypsy", "#7B3294"), ("Copia", "#C2A5CF"), ("LTR_other", "#E7D4E8"), ("CACTA", "#1B7837"), ("Mutator", "#5AAE61"),
       ("hAT", "#A6DBA0"), ("PIF", "#D9F0D3"), ("Tc1", "#9970AB"), ("Helitron", "#E08214"), ("MITE", "#FDB863"),
       ("nonLTR", "#8C8C8C"), ("other", "#CCCCCC")]


def f(x):
    try:
        return float(x)
    except ValueError:
        return float("nan")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--table", required=True)
    ap.add_argument("--title", default="")
    ap.add_argument("--outdir", default="figs")
    a = ap.parse_args()
    os.makedirs(a.outdir, exist_ok=True)
    rows = list(csv.DictReader(open(a.table), delimiter="\t"))
    x = [(int(r["win_start"]) + int(r["win_end"])) / 2e6 for r in rows]
    w = (int(rows[0]["win_end"]) - int(rows[0]["win_start"])) / 1e6
    labs = [r["subgenome"] for r in rows]
    fig, ax = plt.subplots(5, 1, figsize=(11, 8.5), sharex=True, gridspec_kw={"height_ratios": [0.5, 2.4, 1.1, 1.1, 1.8], "hspace": 0.12})
    # 1 subgenome strip
    ax[0].bar(x, [1] * len(x), width=w, color=[SUB.get(l, "#DDDDDD") for l in labs], edgecolor="none")
    ax[0].set_yticks([]); ax[0].set_ylabel("Subgenome", rotation=0, ha="right", va="center", fontsize=9)
    # 2 TE families stacked
    bottom = [0] * len(x)
    for g, c in FAM:
        v = [100 * f(r["frac_" + g]) for r in rows]
        ax[1].bar(x, v, width=w, bottom=bottom, color=c, edgecolor="none", label=g)
        bottom = [b + vv for b, vv in zip(bottom, v)]
    ax[1].set_ylabel("TE, % of window", fontsize=9); ax[1].set_ylim(0, 100)
    ax[1].legend(ncol=1, fontsize=8, frameon=False, loc="upper left", bbox_to_anchor=(1.01, 1.0))
    # 3 intact
    ax[2].bar(x, [100 * f(r["frac_intact"]) for r in rows], width=w, color="#17607F", edgecolor="none")
    ax[2].set_ylabel("Intact TE, %", fontsize=9)
    # 4 genes
    ax[3].bar(x, [f(r["busco_genes"]) for r in rows], width=w, color="#555555", edgecolor="none")
    ax[3].set_ylabel("BUSCO genes\nper window", fontsize=9)
    # 5 collinearity
    xs = [xx for xx, r in zip(x, rows) if r["ref_median_mb"] != ""]
    ys = [f(r["ref_median_mb"]) for r in rows if r["ref_median_mb"] != ""]
    inv = [int(r["n_minus"]) > int(r["n_plus"]) for r in rows if r["ref_median_mb"] != ""]
    ax[4].scatter([p for p, i in zip(xs, inv) if not i], [q for q, i in zip(ys, inv) if not i], s=10, color="#17607F", label="same orientation")
    ax[4].scatter([p for p, i in zip(xs, inv) if i], [q for q, i in zip(ys, inv) if i], s=16, color="#C44E52", marker="v", label="inverted")
    ax[4].set_ylabel("Position on\nreference chr, Mb", fontsize=9); ax[4].legend(fontsize=8, frameon=False, loc="upper left")
    ax[4].set_xlabel("Position on this chromosome, Mb", fontsize=10)
    # junction lines across all tracks
    for i in range(1, len(rows)):
        if labs[i] != labs[i - 1] and labs[i] and labs[i - 1]:
            for k in ax:
                k.axvline((x[i] + x[i - 1]) / 2, color="black", lw=1.2, ls=(0, (3, 2)))
    for k in ax:
        for s in ("top", "right"):
            k.spines[s].set_visible(False)
    fig.suptitle(a.title or os.path.basename(a.table), x=0.01, ha="left", fontsize=14, fontweight="bold")
    out = os.path.join(a.outdir, os.path.basename(a.table).replace(".tsv", ".png"))
    fig.savefig(out, dpi=200, bbox_inches="tight")
    print("saved", out)


if __name__ == "__main__":
    main()
