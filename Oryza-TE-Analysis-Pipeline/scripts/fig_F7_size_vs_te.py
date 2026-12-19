"""F7: TE, LTR, DNA and non-TE content against subgenome size (15 leaves). Descriptive: size and TE content are not independent."""
import pandas as pd, numpy as np
from common import *
lt = pd.read_csv(path("te_atlas_step12_nc", "leaf_te_table.tsv"), sep="\t")
lt["size"] = lt.bp / 1e6
for c, col in (("TE", "pct_all"), ("LTR", "pct_LTR"), ("DNA", "pct_DNA")): lt[c] = lt["size"] * lt[col] / 100
lt["non-TE"] = lt["size"] - lt.TE
fig, axes = plt.subplots(1, 4, figsize=(9.4, 2.6), gridspec_kw={"wspace": 0.38}); out = []
for ax, c in zip(axes, ["TE", "LTR", "DNA", "non-TE"]):
    x, y = lt["size"].values, lt[c].values; b, a = np.polyfit(x, y, 1); r2 = np.corrcoef(x, y)[0, 1] ** 2
    xs = np.linspace(x.min(), x.max(), 50); ax.plot(xs, a + b * xs, color="0.35", lw=1)
    for sg in "BCD": s = lt.subgenome == sg; ax.scatter(x[s], y[s], s=20, color=SUB_COL[sg], label=sg, zorder=3)
    ax.set_title(f"{c}   r²={r2:.2f}, slope {b:.2f}", fontsize=8); ax.set_xlabel("subgenome size (Mb)"); ax.set_ylabel(f"{c} (Mb)")
    out.append((c, round(r2, 3), round(b, 3)))
axes[0].legend(frameon=False, fontsize=6)
fig.text(0.5, -0.16, "15 subgenome leaves; descriptive only (size and TE content are not independent, species are not independent)", ha="center", fontsize=7)
save(fig, "F7_size_vs_te"); pd.DataFrame(out, columns=["class", "r2", "slope"]).to_csv(os.path.join(OUT, "F7_size_vs_te_values.tsv"), sep="\t", index=False)
