"""F5: TE enrichment at breakpoints (ratio observed / local control) with 95% CI and minimum detectable effect.
Needs power_breakpoints_nc.tsv in OUT (run power_breakpoints.py first)."""
import pandas as pd, numpy as np
from common import *
r = pd.read_csv(os.path.join(OUT, "power_breakpoints_nc.tsv"), sep="\t")
sets = ["Exchange (subgenome swaps)", "Inversions, min-genes 40", "Inversions, min-genes 20"]
pal = {"Exchange (subgenome swaps)": "#D55E00", "Inversions, min-genes 40": "#0072B2", "Inversions, min-genes 20": "#009E73"}
classes = ["All TE", "LTR", "DNA", "Intact"]
fig, axes = plt.subplots(1, 4, figsize=(9.2, 2.6), sharey=True, gridspec_kw={"wspace": 0.08})
for ax, c in zip(axes, classes):
    for i, s in enumerate(sets):
        d = r[(r.set == s) & (r["class"] == c)].iloc[0]; y = len(sets) - 1 - i
        ax.axvspan(d.mde_dn, d.mde_up, ymin=(y + .1) / 3, ymax=(y + .9) / 3, color=pal[s], alpha=.15, lw=0)
        ax.plot([d.lo, d.hi], [y, y], color=pal[s], lw=2); ax.plot(d.ratio, y, "o", color=pal[s], ms=5)
    ax.axvline(1, color="0.3", ls="--", lw=.8); ax.set_xlim(0.2, 2.1); ax.set_title(c); ax.set_xlabel("observed / local control")
axes[0].set_yticks(range(3)); axes[0].set_yticklabels([f"{s}\n(n={int(r[r.set==s].n_events.iloc[0])})" for s in reversed(sets)])
fig.text(0.5, -0.16, "point = ratio of means over independent events; line = 95% bootstrap CI; shaded = effect detectable with 80% power", ha="center", fontsize=7)
save(fig, "F5_breakpoint_forest")
