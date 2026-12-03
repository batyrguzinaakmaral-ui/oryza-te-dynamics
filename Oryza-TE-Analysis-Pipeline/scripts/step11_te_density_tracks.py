#!/usr/bin/env python3
"""
step11_te_density_tracks.py

Input for the karyotype / density / "how old" figures and the total-%TE figure.

For each genome that has an EDTA annotation and sequence lengths in genome_seq_lengths.tsv:
  * te_density_windows.tsv : TE density in fixed windows along every chromosome
        columns: species, chrom, win_start, win_end, frac_all, frac_LTR, frac_DNA, frac_intact, frac_old
        frac_*  = union-covered bp / window bp (overlapping calls are NOT double counted)
        frac_old = frac_all - frac_intact  (decayed copies; intact = structurally complete, recent)
        old_share = how much of the TE signal is old is frac_old / frac_all (computed in R)
  * genome_te_totals.tsv   : genome-wide % TE (one number per genome, plus LTR / DNA / intact)
        pct_* = union-covered bp / total assembly bp of the sequences in genome_seq_lengths.tsv

Windows are --win bp (default 1,000,000). Chromosomes shorter than --min-chr-mb are skipped in the windows
file (scaffold noise) but all sequences count towards the genome totals.

Usage (from /xdisk/dcopetti/mdalam/rte):
    python3 step11_te_density_tracks.py \
        --lens dual_students_te_oryza_nku/data/te_atlas_step4/genome_seq_lengths.tsv \
        --edta-dir edta --outdir dual_students_te_oryza_nku/data/te_atlas_step11
Stdlib only.
"""

import argparse
import csv
import glob
import os
import re
from collections import defaultdict

CLS = re.compile(r"classification=([^;\s]+)")


def load(path, intact):
    out = defaultdict(lambda: defaultdict(list))
    with open(path) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            c = line.split("\t")
            if len(c) < 9:
                continue
            m = CLS.search(c[8])
            if not m:
                continue
            try:
                s, e = int(c[3]), int(c[4])
            except ValueError:
                continue
            if e < s:
                s, e = e, s
            if intact:
                out["intact"][c[0]].append((s, e))
            else:
                out["all"][c[0]].append((s, e))
                cl = m.group(1)
                if cl.startswith("LTR"):
                    out["LTR"][c[0]].append((s, e))
                elif cl.startswith(("DNA", "MITE")):
                    out["DNA"][c[0]].append((s, e))
    return out


def merge(iv):
    merged = []
    for s, e in sorted(iv):
        if merged and s <= merged[-1][1] + 1:
            if e > merged[-1][1]:
                merged[-1][1] = e
        else:
            merged.append([s, e])
    return merged


def add_windows(merged, length, win):
    n = (length + win - 1) // win
    cov = [0] * n
    for s, e in merged:
        s0 = s - 1
        if s0 >= length:
            continue
        e = min(e, length)
        for b in range(s0 // win, (e - 1) // win + 1):
            lo, hi = max(s0, b * win), min(e, (b + 1) * win)
            if hi > lo:
                cov[b] += hi - lo
    return cov


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--lens", required=True)
    ap.add_argument("--edta-dir", default="edta")
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--win", type=int, default=1_000_000)
    ap.add_argument("--min-chr-mb", type=float, default=10.0)
    args = ap.parse_args()
    os.makedirs(args.outdir, exist_ok=True)

    lens = defaultdict(dict)
    with open(args.lens) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            lens[r["genome"]][r["seqid"]] = int(r["length"])

    cats = ["all", "LTR", "DNA", "intact"]
    win_rows, tot_rows = [], []
    for genome in sorted(lens):
        sp = genome.split("_Oryza_")[1].rsplit("_", 1)[0] if "_Oryza_" in genome else genome
        base = os.path.join(args.edta_dir, genome, f"{genome}.fa.mod.EDTA.")
        gff, intact = base + "TEanno.gff3", base + "intact.gff3"
        if not os.path.isfile(gff):
            hits = glob.glob(os.path.join(args.edta_dir, "**", f"*{genome}*.TEanno.gff3"), recursive=True)
            if not hits:
                print(f"[SKIP] {sp}: no TEanno.gff3 for {genome}")
                continue
            gff = hits[0]
            intact = gff.replace(".TEanno.gff3", ".intact.gff3")
        print(f"[{sp}] reading {gff}")
        ivs = load(gff, False)
        if os.path.isfile(intact):
            ivs.update(load(intact, True))
        total_bp = sum(lens[genome].values())
        tot = {c: 0 for c in cats}
        for ch, length in lens[genome].items():
            cov = {}
            for c in cats:
                m = merge(ivs[c].get(ch, []))
                tot[c] += sum(e - s + 1 for s, e in m)
                if length >= args.min_chr_mb * 1e6:
                    cov[c] = add_windows(m, length, args.win)
            if cov:
                for b in range(len(cov["all"])):
                    ws, we = b * args.win, min((b + 1) * args.win, length)
                    w = we - ws
                    f = {c: cov[c][b] / w for c in cats}
                    win_rows.append([sp, ch, ws, we] + [round(f[c], 4) for c in cats]
                                    + [round(max(f["all"] - f["intact"], 0), 4)])
        tot_rows.append([sp, genome, total_bp] + [tot[c] for c in cats]
                        + [round(100 * tot[c] / total_bp, 2) for c in cats])
        del ivs

    with open(os.path.join(args.outdir, "te_density_windows.tsv"), "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["species", "chrom", "win_start", "win_end", "frac_all", "frac_LTR", "frac_DNA",
                    "frac_intact", "frac_old"])
        w.writerows(win_rows)
    with open(os.path.join(args.outdir, "genome_te_totals.tsv"), "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["species", "genome", "assembly_bp", "bp_all", "bp_LTR", "bp_DNA", "bp_intact",
                    "pct_all", "pct_LTR", "pct_DNA", "pct_intact"])
        w.writerows(tot_rows)
    print("\n%TE per genome (all / LTR / DNA / intact):")
    for r in tot_rows:
        print(f"  {r[0]:16s} {r[7]:6.2f} {r[8]:6.2f} {r[9]:6.2f} {r[10]:6.2f}")
    print(f"\nFiles in {args.outdir}: te_density_windows.tsv, genome_te_totals.tsv")


if __name__ == "__main__":
    main()
