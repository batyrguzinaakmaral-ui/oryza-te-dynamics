#!/usr/bin/env python3
"""
step15_name_vs_label.py -- independent check of the subgenome labels.
The ncomms2024 assemblies are phased: chromosomes are named by subgenome (B1, C1, D1 ...).
Step8 labels every gene copy by sequence similarity (B/C/D). This script compares the two:
for each chromosome: name letter, number of labelled genes, % B / % C / % D, and whether the name agrees with the majority label.
A chromosome whose name says C but which carries e.g. 15% B genes is a candidate exchange (like chr1 in minuta).
Usage: python3 step15_name_vs_label.py --assign te_atlas_step8_nc/homeolog_assignment.tsv --outdir te_atlas_step15_nc
Output: name_vs_label.tsv, name_vs_label.txt   Stdlib only.
"""
import argparse, csv, os, re
from collections import defaultdict, Counter

ap = argparse.ArgumentParser()
ap.add_argument("--assign", required=True)
ap.add_argument("--outdir", required=True)
ap.add_argument("--min-genes", type=int, default=50)
a = ap.parse_args()
os.makedirs(a.outdir, exist_ok=True)
cnt = defaultdict(Counter)
with open(a.assign) as fh:
    for r in csv.DictReader(fh, delimiter="\t"):
        if r["species"] in ("officinalis", "punctataBB"):
            continue
        cnt[(r["species"], r["seq"])][r["subgenome"]] += 1
rows, lines = [], []
for (sp, seq), c in sorted(cnt.items()):
    n = sum(c.values())
    if n < a.min_genes:
        continue
    m = re.match(r"^([BCD])\d+", seq)
    name = m.group(1) if m else "-"
    maj = c.most_common(1)[0][0]
    pct = {k: 100 * c.get(k, 0) / n for k in "BCD"}
    agree = "yes" if name == maj else ("no" if name != "-" else "n/a")
    minor = 100 - pct[maj]
    rows.append([sp, seq, name, n, round(pct["B"], 1), round(pct["C"], 1), round(pct["D"], 1), maj, agree, round(minor, 1)])
with open(os.path.join(a.outdir, "name_vs_label.tsv"), "w", newline="") as fh:
    w = csv.writer(fh, delimiter="\t")
    w.writerow(["species", "chrom", "name_letter", "n_genes", "pct_B", "pct_C", "pct_D", "majority_label", "name_agrees", "pct_minor"])
    w.writerows(rows)
lines.append(f"{'species':16s} {'chrom':8s} name genes   %B   %C   %D  majority agree  minor%")
for r in rows:
    flag = "  <-- name and gene labels disagree" if r[8] == "no" else ("  <-- mixed (>5% of the other subgenome)" if r[9] > 5 else "")
    lines.append(f"{r[0]:16s} {r[1]:8s} {r[2]:>4s} {r[3]:5d} {r[4]:4.0f} {r[5]:4.0f} {r[6]:4.0f}  {r[7]:>8s} {r[8]:>5s} {r[9]:6.1f}{flag}")
rep = "\n".join(lines)
open(os.path.join(a.outdir, "name_vs_label.txt"), "w").write(rep + "\n")
print(rep)
