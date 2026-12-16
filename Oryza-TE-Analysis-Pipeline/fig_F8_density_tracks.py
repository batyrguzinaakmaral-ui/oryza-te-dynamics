"""F8: TE density along chromosomes (1 Mb windows) for every species: total, LTR, DNA.
Peaks of LTR-rich, gene-poor windows are 'candidate pericentromeric' only (centromeres not confirmed)."""
import pandas as pd, numpy as np, re
from common import *
w = pd.read_csv(path("te_atlas_step11_nc", "te_density_windows.tsv"), sep="\t")
def key(c): return (re.sub(r"\d+", "", c).lower(), int(re.sub(r"\D", "", c) or 0))
for sp, d in w.groupby("species"):
    chs = sorted(d.chrom.unique(), key=key); n = len(chs); ncol = 4 if n == 12 else 6
    fig, axes = plt.subplots(int(np.ceil(n / ncol)), ncol, figsize=(1.7 * ncol, 1.2 * np.ceil(n / ncol) + .5), sharey=True,
                             gridspec_kw={"hspace": .6, "wspace": .08}); axes = np.atleast_1d(axes).ravel()
    for ax, c in zip(axes, chs):
        x = d[d.chrom == c]; mid = (x.win_start + x.win_end) / 2e6
        ax.plot(mid, x.frac_all, color="#440154", lw=.9); ax.plot(mid, x.frac_LTR, color="#21908d", lw=.8); ax.plot(mid, x.frac_DNA, color="#b8a400", lw=.8)
        ax.set_title(c, fontsize=6.5); ax.tick_params(labelsize=5.5); ax.set_ylim(0, 1)
    for ax in axes[n:]: ax.axis("off")
    axes[0].set_ylabel("fraction"); fig.text(0.5, -0.02, f"O. {sp}: position (Mb); purple = all TE, teal = LTR, gold = DNA", ha="center", fontsize=7)
    save(fig, f"F8_density_tracks_{sp}")
