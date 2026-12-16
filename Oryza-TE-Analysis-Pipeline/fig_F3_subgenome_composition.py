"""F3: TE composition of subgenomes (C vs D in CCDD, B vs C in BBCC) with permutation tests.
Sources: te_atlas_step12_nc/leaf_te_table.tsv, subgenome_te_tests.tsv"""
import pandas as pd, numpy as np
from common import *
lt = pd.read_csv(path("te_atlas_step12_nc", "leaf_te_table.tsv"), sep="\t")
ts = pd.read_csv(path("te_atlas_step12_nc", "subgenome_te_tests.tsv"), sep="\t")
sp = [("minuta", "BBCC"), ("malampuzhaensis", "BBCC"), ("punctata", "BBCC"), ("alta", "CCDD"), ("grandiglumis", "CCDD"), ("latifolia", "CCDD")]
cl = [("all", "pct_all", "all TE"), ("LTR", "pct_LTR", "LTR"), ("DNA", "pct_DNA", "DNA")]
fig, axes = plt.subplots(2, 3, figsize=(8.2, 4.6), sharey=True, gridspec_kw={"hspace": 0.5, "wspace": 0.08}); axes = axes.ravel()
for ax, (s, g) in zip(axes, sp):
    subs = [g[0], g[2]]; d = lt[lt.species == s].set_index("subgenome")
    for j, sg in enumerate(subs):
        ax.bar(np.arange(3) + (j - .5) * .38, [d.loc[sg, c[1]] for c in cl], .36, color=SUB_COL[sg], label=sg)
    for k, (key, col, lab) in enumerate(cl):
        t = ts[(ts.species == s) & (ts.category == key)].iloc[0]
        top = max(d.loc[x, col] for x in subs) + 1.5
        ptxt = f"p={t.p_perm:.4f}" if t.p_perm >= 0.0001 else "p<0.0001"
        ax.text(k, top, f"{t.diff_pp:+.1f} pp\n{ptxt}", ha="center", fontsize=5.8, color="black" if t.p_perm < .05 else "0.45",
                fontweight="bold" if t.p_perm < .05 else "normal")
    ax.set_xticks(range(3)); ax.set_xticklabels([c[2] for c in cl]); ax.set_ylim(0, 80)
    ax.set_title(f"O. {s} ({g})", style="italic", fontsize=8); ax.legend(frameon=False, fontsize=6, loc="upper right", ncol=2)
axes[0].set_ylabel("% of subgenome length"); axes[3].set_ylabel("% of subgenome length")
fig.text(0.5, 0.0, "difference = first minus second subgenome of the pair shown in the legend order (B−C or C−D), percentage points; permutation p; bold = p<0.05", ha="center", fontsize=6.5)
save(fig, "F3_subgenome_composition")
