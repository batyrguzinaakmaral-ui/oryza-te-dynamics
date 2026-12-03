#!/usr/bin/env python3
"""
step9_subgenome_mosaic.py

Uses homeolog_assignment.tsv from step8 to look for exchanges between subgenomes
(the positive control: reciprocal Chr1BB/Chr1CC translocation in O. minuta and
O. malampuzhaensis, Nature Genetics 2025).

Idea: every BUSCO in a tetraploid has two copies, labelled B/C (BBCC) or C/D (CCDD) in step8.
A chromosome that belongs to one subgenome should carry (almost) only one label along its whole
length. A stretch of the OTHER label inside it is a candidate segment exchanged between
subgenomes (translocation / homeologous exchange) or a mis-assembly.

Method per tetraploid chromosome (genes sorted by position):
  1. sliding majority vote over --window genes (default 15);
  2. runs shorter than --min-run genes (default 25) are absorbed by the larger neighbour;
  3. report chromosomes that still have >= 2 runs ("mosaic") with run boundaries in Mb.
Raw purity (fraction of genes carrying the majority label) is reported too.

Outputs in --outdir:
  subgenome_segments.tsv   species, seq, start, end, label, n_genes   (all chromosomes >= --min-genes)
  chromosome_summary.tsv   species, seq, n_genes, majority_label, raw_purity, n_runs, mosaic(yes/no)
  mosaic_report.txt        human-readable list of mosaic chromosomes with boundaries

Usage (from /xdisk/dcopetti/mdalam/rte):
    python3 step9_subgenome_mosaic.py \
        --assign dual_students_te_oryza_nku/data/te_atlas_step8/homeolog_assignment.tsv \
        --outdir dual_students_te_oryza_nku/data/te_atlas_step9
Stdlib only.
"""

import argparse
import csv
import os
from collections import defaultdict

TETRA = ["minuta", "malampuzhaensis", "punctata", "alta", "latifolia", "grandiglumis"]


def smooth(labels, w):
    labs = sorted(set(labels))
    if len(labs) == 1:
        return list(labels)
    a = labs[0]
    pref = [0]
    for l in labels:
        pref.append(pref[-1] + (l == a))
    half, n, out = w // 2, len(labels), []
    for i in range(n):
        lo, hi = max(0, i - half), min(n, i + half + 1)
        ca, tot = pref[hi] - pref[lo], hi - lo
        if ca * 2 > tot:
            out.append(a)
        elif ca * 2 < tot:
            out.append(labs[1])
        else:
            out.append(labels[i])
    return out


def runs_of(labels):
    runs = []
    for i, l in enumerate(labels):
        if runs and runs[-1][0] == l:
            runs[-1][2] = i
        else:
            runs.append([l, i, i])
    return runs


def absorb(runs, min_run):
    while len(runs) > 1:
        lens = [r[2] - r[1] + 1 for r in runs]
        k = min(range(len(runs)), key=lambda i: lens[i])
        if lens[k] >= min_run:
            break
        if k == 0:
            nb = 1
        elif k == len(runs) - 1:
            nb = k - 1
        else:
            nb = k - 1 if lens[k - 1] >= lens[k + 1] else k + 1
        runs[nb][1] = min(runs[nb][1], runs[k][1])
        runs[nb][2] = max(runs[nb][2], runs[k][2])
        del runs[k]
        merged = [runs[0]]
        for r in runs[1:]:
            if r[0] == merged[-1][0]:
                merged[-1][2] = r[2]
            else:
                merged.append(r)
        runs = merged
    return runs


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--assign", required=True)
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--window", type=int, default=15)
    ap.add_argument("--min-run", type=int, default=25)
    ap.add_argument("--min-genes", type=int, default=200, help="ignore sequences with fewer assigned genes")
    args = ap.parse_args()
    os.makedirs(args.outdir, exist_ok=True)

    by = defaultdict(lambda: defaultdict(list))
    with open(args.assign) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            if r["species"] in TETRA:
                by[r["species"]][r["seq"]].append((int(r["start"]), int(r["end"]), r["subgenome"]))

    seg_rows, sum_rows, lines = [], [], []
    for sp in TETRA:
        if sp not in by:
            continue
        lines.append(f"=== {sp} ===")
        n_mosaic = 0
        for seq, g in sorted(by[sp].items()):
            if len(g) < args.min_genes:
                continue
            g.sort()
            raw = [x[2] for x in g]
            runs = absorb(runs_of(smooth(raw, args.window)), args.min_run)
            maj = max(set(raw), key=raw.count)
            purity = raw.count(maj) / len(raw)
            mosaic = len(runs) > 1
            sum_rows.append([sp, seq, len(g), maj, round(purity, 3), len(runs), "yes" if mosaic else "no"])
            for lab, i0, i1 in runs:
                seg_rows.append([sp, seq, g[i0][0], g[i1][1], lab, i1 - i0 + 1])
            if mosaic:
                n_mosaic += 1
                desc = "; ".join(f"{lab} {g[i0][0] / 1e6:.1f}-{g[i1][1] / 1e6:.1f} Mb ({i1 - i0 + 1} genes)"
                                 for lab, i0, i1 in runs)
                lines.append(f"  MOSAIC {seq}: genes={len(g)} purity={purity:.2f}  {desc}")
        lines.append(f"  chromosomes with >=2 runs: {n_mosaic}")
    lines.append("\nRead: a long run of the other label inside a chromosome = candidate exchange between subgenomes. "
                 "Confirm by hand (dot plot / TE density) before calling it a translocation; "
                 "short runs (< min-run genes) are absorbed on purpose.")

    with open(os.path.join(args.outdir, "subgenome_segments.tsv"), "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["species", "seq", "start", "end", "label", "n_genes"])
        w.writerows(seg_rows)
    with open(os.path.join(args.outdir, "chromosome_summary.tsv"), "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["species", "seq", "n_genes", "majority_label", "raw_purity", "n_runs", "mosaic"])
        w.writerows(sum_rows)
    rep = "\n".join(lines)
    open(os.path.join(args.outdir, "mosaic_report.txt"), "w").write(rep + "\n")
    print(rep)
    print(f"\nFiles in {args.outdir}: subgenome_segments.tsv, chromosome_summary.tsv, mosaic_report.txt")


if __name__ == "__main__":
    main()
