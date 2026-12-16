"""F2: clustered heatmap, 12 superfamily groups x 15 subgenome leaves.
Source: te_atlas_step16_nc/superfamily_matrix.tsv (% of leaf length).
Cell text = real % of subgenome length; fill = row z-score (exaggerates small differences)."""
import numpy as np, pandas as pd
from scipy.cluster.hierarchy import linkage, dendrogram
from common import *

m = pd.read_csv(path("te_atlas_step16_nc", "superfamily_matrix.tsv"), sep="\t").set_index("leaf")
fam = [c for c in m.columns if c != "total"]
X = m[fam]                                   # leaves x families (%)
Z = (X - X.mean()) / X.std(ddof=0)           # z-score per family (across leaves)
lr = linkage(Z.values, "average", metric="euclidean")       # cluster leaves
lf = linkage(Z.T.values, "average", metric="euclidean")     # cluster families
dl = dendrogram(lr, no_plot=True); df = dendrogram(lf, no_plot=True)
lo, fo = dl["leaves"], df["leaves"]
Zp = Z.iloc[lo, fo].T; Xp = X.iloc[lo, fo].T  # families x leaves

fig = plt.figure(figsize=(7.6, 5.4))
gs = fig.add_gridspec(3, 4, width_ratios=[1.0, 0.9, 8, 0.25], height_ratios=[1.2, 0.25, 6.2],
                      wspace=0.03, hspace=0.03)
ax = fig.add_subplot(gs[2, 2])
im = ax.imshow(Zp.values, aspect="auto", cmap="viridis", vmin=-2.5, vmax=2.5)
ax.set_xticks(range(Zp.shape[1])); ax.set_xticklabels(Zp.columns, rotation=60, ha="right")
ax.set_yticks(range(Zp.shape[0])); ax.set_yticklabels(Zp.index)
for i in range(Xp.shape[0]):
    for j in range(Xp.shape[1]):
        v = Xp.values[i, j]; z = Zp.values[i, j]
        ax.text(j, i, f"{v:.1f}", ha="center", va="center", fontsize=5.5,
                color="white" if z < 0.8 else "black")
for s in ax.spines.values(): s.set_visible(False)
# dendrograms
at = fig.add_subplot(gs[0, 2]); dendrogram(lr, ax=at, no_labels=True, color_threshold=0, above_threshold_color="0.35")
at.axis("off")
al = fig.add_subplot(gs[2, 0]); dendrogram(lf, ax=al, orientation="left", no_labels=True,
                                           color_threshold=0, above_threshold_color="0.35")
al.invert_yaxis(); al.axis("off")
# subgenome strip
asub = fig.add_subplot(gs[1, 2])
asub.imshow([[0]*Zp.shape[1]], aspect="auto", alpha=0)
for j, leaf in enumerate(Zp.columns):
    asub.add_patch(plt.Rectangle((j-0.5, -0.5), 1, 1, color=SUB_COL[leaf.split("_")[1]]))
asub.set_xlim(-0.5, Zp.shape[1]-0.5); asub.set_ylim(-0.5, 0.5); asub.axis("off")
cax = fig.add_subplot(gs[2, 3]); fig.colorbar(im, cax=cax, label="row z-score")
handles = [plt.Rectangle((0,0),1,1,color=c) for c in SUB_COL.values()]
fig.legend(handles, [f"subgenome {k}" for k in SUB_COL], loc="upper right", frameon=False, ncol=3,
           bbox_to_anchor=(0.9, 0.99))
save(fig, "F2_superfamily_heatmap")
# the table behind the figure
Xp.round(3).to_csv(os.path.join(OUT, "F2_superfamily_heatmap_values.tsv"), sep="\t")
