"""F1: difference in superfamily content between subgenomes (D-C in CCDD species, B-C in BBCC species), percentage points.
Source: te_atlas_step16_nc/superfamily_matrix.tsv"""
import pandas as pd, numpy as np
from common import *
m = pd.read_csv(path("te_atlas_step16_nc", "superfamily_matrix.tsv"), sep="\t").set_index("leaf")
fam = [c for c in m.columns if c != "total"]
pairs = [("minuta", "B", "C"), ("malampuzhaensis", "B", "C"), ("punctata", "B", "C"),
         ("alta", "D", "C"), ("grandiglumis", "D", "C"), ("latifolia", "D", "C")]
D = pd.DataFrame({f"{s} ({a}−{b})": m.loc[f"{s}_{a}", fam] - m.loc[f"{s}_{b}", fam] for s, a, b in pairs})
order = D.mean(axis=1).sort_values().index
fig, axes = plt.subplots(1, 6, figsize=(9.4, 3.4), sharey=True, gridspec_kw={"wspace": 0.12})
for ax, c in zip(axes, D.columns):
    v = D.loc[order, c]; ax.barh(range(len(order)), v.values, color=[SUB_COL["D"] if x > 0 else SUB_COL["C"] for x in v] if "D−C" in c else [SUB_COL["B"] if x > 0 else SUB_COL["C"] for x in v])
    ax.axvline(0, color="0.3", lw=.7); ax.set_title(c.replace(" (", "\n("), fontsize=7.5, style="italic"); ax.set_xlim(-4.5, 4.5)
axes[0].set_yticks(range(len(order))); axes[0].set_yticklabels(order)
fig.supxlabel("difference in percentage points of subgenome length", y=-0.04, fontsize=8)
fig.text(0.5, -0.11, "positive = more in the first subgenome (B or D) than in C; superfamily order = mean difference over the six species", ha="center", fontsize=7)
save(fig, "F1_superfamily_delta"); D.round(3).to_csv(os.path.join(OUT, "F1_superfamily_delta_values.tsv"), sep="\t")
