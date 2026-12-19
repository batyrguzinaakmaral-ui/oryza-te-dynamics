"""F4: per tetraploid species, % of genes on each chromosome that come from the OTHER subgenome.
Source: te_atlas_step15_nc/name_vs_label.tsv; exchange events: exchange_breakpoints in atlas_snapshot.sqlite.
Rows = subgenome letter of the chromosome name, columns = chromosome number 1-12. Red frame = chromosome with a called exchange breakpoint.
The three CC diploids (officinalis, rhizomatis, eichingeri) have one subgenome and are not shown.
Two versions: F4 (scale 0-50%, shows the exchanges) and F4b (scale 0-10%, shows the low background mixing)."""
import sqlite3, numpy as np, pandas as pd
from common import *

n = pd.read_csv(path("te_atlas_step15_nc", "name_vs_label.tsv"), sep="\t")
ev = pd.read_sql("select query, q_chr, event_id from exchange_breakpoints", sqlite3.connect(path("atlas_snapshot.sqlite")))
evset = {(r.query, r.q_chr) for r in ev.itertuples()}
order = [("minuta", "BBCC"), ("malampuzhaensis", "BBCC"), ("punctata", "BBCC"),
         ("alta", "CCDD"), ("grandiglumis", "CCDD"), ("latifolia", "CCDD")]

def draw(vmax, thr, fmt, name, note):
    fig, axes = plt.subplots(3, 2, figsize=(7.4, 5.2), gridspec_kw={"hspace": 0.55}); axes = axes.T.ravel()
    for ax, (sp, grp) in zip(axes, order):
        d = n[n.species == sp]; letters = [grp[0], grp[2]]
        M = np.full((2, 12), np.nan)
        for r in d.itertuples():
            letter, num = r.chrom[0], int(r.chrom[1:])
            if letter in letters: M[letters.index(letter), num-1] = r.pct_minor
        im = ax.imshow(M, cmap="viridis", vmin=0, vmax=vmax, aspect="auto")
        for i in range(2):
            for j in range(12):
                if not np.isnan(M[i, j]) and M[i, j] >= thr:
                    ax.text(j, i, fmt.format(M[i, j]), ha="center", va="center", fontsize=5.5, color="white" if M[i, j] < vmax * .6 else "black")
                if (sp, f"{letters[i]}{j+1}") in evset:
                    ax.add_patch(plt.Rectangle((j-.5, i-.5), 1, 1, fill=False, ec="red", lw=1.6))
        ax.set_xticks(range(12)); ax.set_xticklabels(range(1, 13)); ax.tick_params(axis="x", length=2)
        ax.set_yticks([0, 1]); ax.set_yticklabels(letters)
        ax.set_title(f"O. {sp} ({grp})", style="italic", fontsize=8)
        for s in ax.spines.values(): s.set_visible(False)
    fig.colorbar(im, ax=axes.tolist(), label="% genes from the other subgenome", shrink=0.6)
    fig.text(0.5, 0.01, note, ha="center", fontsize=6.5)
    fig.text(0.5, -0.03, "CC diploids (O. officinalis, rhizomatis, eichingeri) are not shown: one subgenome, nothing to exchange. Chromosome number on the x axis.",
             ha="center", fontsize=6.5)
    save(fig, name)

draw(50, 3, "{:.0f}", "F4_exchange_matrix", "red frame = chromosome with a called exchange breakpoint; numbers = % where >= 3")
draw(10, 1, "{:.1f}", "F4b_background_mixing", "same data, scale 0-10%: low background mixing (numbers = % where >= 1); values above 10% saturate")
n[n.species.isin([o[0] for o in order])].to_csv(os.path.join(OUT, "F4_exchange_matrix_values.tsv"), sep="\t", index=False)
