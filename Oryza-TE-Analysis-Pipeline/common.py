"""Shared settings for the figure scripts. Usage: python3 fig_XX.py [FROZEN_DIR] [OUT_DIR]"""
import sys, os
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

FROZEN = sys.argv[1] if len(sys.argv) > 1 else "frozen_tables_nc"
OUT = sys.argv[2] if len(sys.argv) > 2 else "figures"
os.makedirs(OUT, exist_ok=True)

# colour-blind safe (Okabe-Ito) for categories; viridis for continuous values
SUB_COL = {"B": "#E69F00", "C": "#0072B2", "D": "#009E73"}
plt.rcParams.update({
    "font.size": 8, "axes.titlesize": 9, "axes.labelsize": 8,
    "xtick.labelsize": 7, "ytick.labelsize": 7, "legend.fontsize": 7,
    "axes.spines.top": False, "axes.spines.right": False,
    "pdf.fonttype": 42, "savefig.dpi": 300, "figure.dpi": 110,
})

def path(*p):
    return os.path.join(FROZEN, *p)

def save(fig, name):
    for ext in ("png", "pdf"):
        fig.savefig(os.path.join(OUT, f"{name}.{ext}"), bbox_inches="tight")
    print("wrote", os.path.join(OUT, name + ".png/.pdf"))
