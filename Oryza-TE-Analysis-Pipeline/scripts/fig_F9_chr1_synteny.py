"""F9: BUSCO synteny of O. officinalis chr1 against the query species (dot plot), coloured by query chromosome.
Reciprocal B/C exchange (minuta, malampuzhaensis) vs control (punctata); CCDD for comparison."""
import pandas as pd
from common import *
sp = ["minuta", "malampuzhaensis", "punctata", "alta", "grandiglumis", "latifolia"]
fig, axes = plt.subplots(2, 3, figsize=(8.4, 5.2), gridspec_kw={"hspace": .35, "wspace": .3}); axes = axes.ravel()
pal = ["#0072B2", "#D55E00", "#009E73", "#CC79A7", "#E69F00", "#56B4E9"]
for ax, s in zip(axes, sp):
    d = pd.read_csv(path("te_atlas_step4_nc", f"busco_orthologs_{s}_vs_officinalis.tsv"), sep="\t"); d = d[d.ref_seq == "chr1"]
    top = d.q_seq.value_counts().index[:2]
    for i, q in enumerate(top):
        z = d[d.q_seq == q]; ax.scatter(z.ref_start / 1e6, z.q_start / 1e6, s=2.5, color=pal[i], label=q)
    ax.set_title(f"O. {s}", style="italic", fontsize=8); ax.set_xlabel("officinalis chr1 (Mb)"); ax.set_ylabel("query (Mb)")
    ax.legend(frameon=False, fontsize=6, markerscale=3)
fig.text(0.5, 0.0, "the two query chromosomes with most hits to chr1 are shown; a change of the colour along the reference axis marks a subgenome exchange", ha="center", fontsize=6.5)
save(fig, "F9_chr1_synteny")
