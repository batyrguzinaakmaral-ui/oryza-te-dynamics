"""F11: TE clustering along chromosomes (output of step18 module q1).
Usage: python3 fig_F11_te_clustering.py <step18 results folder> <out folder>   (reads distribution_*.tsv)"""
import sys, pandas as pd, numpy as np
res = sys.argv[1] if len(sys.argv) > 1 else "te_atlas_step18_nc"
sys.argv = [sys.argv[0], "x", sys.argv[2] if len(sys.argv) > 2 else "figures"]
from common import *
ac = pd.read_csv(os.path.join(res, "distribution_autocorr.tsv"), sep="\t")
sm = pd.read_csv(os.path.join(res, "distribution_windows_summary.tsv"), sep="\t")
ds = pd.read_csv(os.path.join(res, "distribution_dense_vs_sparse.tsv"), sep="\t")
col = {"all": "#440154", "LTR": "#21908d", "DNA": "#fde725"}
fig, axes = plt.subplots(1, 3, figsize=(9.2, 2.9), gridspec_kw={"width_ratios": [1.15, 1.1, 1.0], "wspace": 0.38})
a = axes[0]
for c in col:
    d = ac[ac["class"] == c]
    for key, ls, lab in (("r_raw", "-", "raw"), ("r_after_gene_density", "--", "after gene density")):
        m = d.groupby("lag")[key].mean(); lo = d.groupby("lag")[key].min(); hi = d.groupby("lag")[key].max()
        a.plot(m.index, m.values, ls, color=col[c] if c != "DNA" else "#b8a400", lw=1.6, label=f"{c} {lab}" if c == "all" or True else None)
        if ls == "-": a.fill_between(m.index, lo, hi, color=col[c], alpha=0.12, lw=0)
a.axhline(0, color="0.5", lw=0.6); a.set_xlabel("lag (Mb)"); a.set_ylabel("autocorrelation of TE fraction")
a.set_title("a  decay along chromosomes (mean of 9 species,\n    band = range; dashed = gene density removed)", loc="left", fontsize=7.5)
a.legend(fontsize=5.5, frameon=False, ncol=1, loc="upper right")
b = axes[1]
for i, c in enumerate(["all", "LTR", "DNA", "intact"]):
    d = sm[sm["class"] == c]
    b.scatter([i - 0.12] * len(d), d.cluster_index_raw, s=14, color="#31688e", label="raw" if i == 0 else None)
    b.scatter([i + 0.12] * len(d), d.cluster_index_after_gene_density, s=14, color="#35b779", label="after gene density" if i == 0 else None)
b.axhline(1, color="0.4", lw=0.8, ls=":"); b.set_xticks(range(4)); b.set_xticklabels(["all TE", "LTR", "DNA", "intact"])
b.set_ylabel("clustering index (1 = random)"); b.set_title("b  clustering index, 9 species", loc="left", fontsize=7.5); b.legend(frameon=False, fontsize=6)
c3 = axes[2]; w = 0.27
grp = ["sparse (bottom quartile)", "middle", "dense (top quartile)"]
g = ds.groupby("window_group").mean(numeric_only=True).loc[grp]
c3.bar(np.arange(3), g["LTR_over_DNA"], 0.6, color=["#fde725", "#35b779", "#440154"])
c3.set_xticks(range(3)); c3.set_xticklabels(["sparse", "middle", "dense"]); c3.set_ylabel("LTR / DNA fraction ratio")
for i, v in enumerate(g["LTR_over_DNA"]): c3.text(i, v + 0.05, f"{v:.1f}", ha="center", fontsize=6.5)
c3.set_title("c  window groups by total TE\n    (mean of 9 species)", loc="left", fontsize=7.5)
save(fig, "F11_te_clustering")
