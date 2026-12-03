#!/usr/bin/env python3
"""
step13_chr1_focus.py

Focus on the chromosome that carries the known B/C exchange (O. officinalis chromosome 1).

For every species with a busco_orthologs_<sp>_vs_officinalis.tsv (step4):
  * finds the query chromosomes that carry >= --min-genes orthologs of the reference chromosome
    (--ref-chr, default BDMV01000001.1 = O. officinalis chr1)
  * lists their subgenome segments (step9) and the reference coordinates (Mb) each segment covers
  * puts every subgenome junction on the REFERENCE axis (exchange_ref_mb), so the exchange points of
    different species can be compared on one scale (same ref position = probably one old event)
  * TE content (step11 windows) per segment: total, LTR, DNA, intact

Outputs in --outdir: chr1_chromosomes.tsv, chr1_segments.tsv, chr1_junctions.tsv, chr1_report.txt

Usage (from /xdisk/dcopetti/mdalam/rte):
    D=dual_students_te_oryza_nku/data
    python3 step13_chr1_focus.py --orthologs-dir $D/te_atlas_step4 \
        --segments $D/te_atlas_step9/subgenome_segments.tsv \
        --windows  $D/te_atlas_step11/te_density_windows.tsv \
        --outdir   $D/te_atlas_step13
Stdlib only.
"""
import argparse, csv, glob, os, re, sys
from collections import defaultdict, Counter

csv.field_size_limit(sys.maxsize)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--orthologs-dir", required=True)
    ap.add_argument("--segments", required=True)
    ap.add_argument("--windows", required=True)
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--ref-chr", default="BDMV01000001.1")
    ap.add_argument("--min-genes", type=int, default=30)
    ap.add_argument("--same-mb", type=float, default=1.0, help="junctions within this distance on the ref axis = same exchange")
    args = ap.parse_args()
    os.makedirs(args.outdir, exist_ok=True)

    segs = defaultdict(list)
    with open(args.segments) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            segs[(r["species"], r["seq"])].append((int(r["start"]), int(r["end"]), r["label"], int(r["n_genes"])))
    wins = defaultdict(list)
    with open(args.windows) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            wins[(r["species"], r["chrom"])].append((int(r["win_start"]), int(r["win_end"]), float(r["frac_all"]),
                                                      float(r["frac_LTR"]), float(r["frac_DNA"]), float(r["frac_intact"])))

    def te(sp, ch, s, e):
        ws = [w for w in wins.get((sp, ch), []) if s <= (w[0] + w[1]) / 2 <= e]
        tw = sum(w[1] - w[0] for w in ws)
        if not tw:
            return [float("nan")] * 4 + [0]
        return [100 * sum((w[1] - w[0]) * w[k] for w in ws) / tw for k in (2, 3, 4, 5)] + [len(ws)]

    chr_rows, seg_rows, junc_rows, lines = [], [], [], []
    paths = sorted(glob.glob(os.path.join(args.orthologs_dir, "busco_orthologs_*_vs_officinalis.tsv")))
    if not paths:
        sys.exit("[ERROR] no busco_orthologs_*_vs_officinalis.tsv in " + args.orthologs_dir)
    for path in paths:
        sp = re.search(r"busco_orthologs_(.+)_vs_officinalis", os.path.basename(path)).group(1)
        genes = defaultdict(list)      # q_seq -> [(q_start, q_end, ref_mb, orient)]
        with open(path) as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                if r["ref_seq"] != args.ref_chr or not r["q_seq"]:
                    continue
                genes[r["q_seq"]].append((int(r["q_start"]), int(r["q_end"]), int(r["ref_start"]) / 1e6, r.get("rel_orientation", "")))
        lines.append(f"\n[{sp}] chromosomes with >= {args.min_genes} orthologs of {args.ref_chr}:")
        found = False
        for ch, g in sorted(genes.items(), key=lambda x: -len(x[1])):
            if len(g) < args.min_genes:
                continue
            found = True
            g.sort()
            ori = Counter(x[3] for x in g)
            refs = [x[2] for x in g]
            ts = te(sp, ch, 0, 10**12)
            chr_rows.append([sp, ch, len(g), round(min(refs), 2), round(max(refs), 2), dict(ori), len(segs.get((sp, ch), [])), round(ts[0], 2)])
            ss = sorted(segs.get((sp, ch), []))
            lines.append(f"  {ch}: {len(g)} genes, ref {min(refs):.1f}-{max(refs):.1f} Mb, segments={len(ss)}, TE={ts[0]:.1f}%")
            prev = None
            for s, e, lab, n in ss:
                inside = [x for x in g if s <= x[0] <= e]
                if inside:
                    rlo, rhi = min(x[2] for x in inside), max(x[2] for x in inside)
                else:
                    rlo = rhi = float("nan")
                t = te(sp, ch, s, e)
                seg_rows.append([sp, ch, lab, s, e, n, len(inside), round(rlo, 2), round(rhi, 2)] + [round(v, 2) for v in t[:4]] + [t[4]])
                lines.append(f"     {lab} {s/1e6:6.1f}-{e/1e6:6.1f} Mb  genes={n:4d}  ref {rlo:6.1f}-{rhi:6.1f}  "
                             f"TE {t[0]:5.1f}  LTR {t[1]:5.1f}  DNA {t[2]:5.1f}  intact {t[3]:4.1f}")
                if prev is not None and inside:
                    pl = prev[0]
                    ref_x = (max(x[2] for x in pl) + min(x[2] for x in inside)) / 2 if pl else float("nan")
                    junc_rows.append([sp, ch, prev[1], lab, round(ref_x, 2)])
                    lines.append(f"     junction {prev[1]}>{lab} at ref ~{ref_x:.1f} Mb")
                prev = (inside, lab)
        if not found:
            lines.append("  none")

    # same exchange on the ref axis?
    lines.append(f"\nJunctions on the reference axis (same exchange if within {args.same_mb} Mb and same direction):")
    for j in sorted(junc_rows, key=lambda x: x[4]):
        lines.append(f"  ref {j[4]:6.2f} Mb  {j[0]:16s} {j[1]:16s} {j[2]}>{j[3]}")

    def wr(name, hdr, rows):
        with open(os.path.join(args.outdir, name), "w", newline="") as fh:
            w = csv.writer(fh, delimiter="\t"); w.writerow(hdr); w.writerows(rows)
    wr("chr1_chromosomes.tsv", ["species", "q_chr", "n_genes_on_ref_chr", "ref_min_mb", "ref_max_mb", "orientation", "n_segments", "te_pct_all"], chr_rows)
    wr("chr1_segments.tsv", ["species", "q_chr", "label", "start", "end", "n_genes", "n_genes_ref_chr", "ref_lo_mb", "ref_hi_mb",
                             "pct_all", "pct_LTR", "pct_DNA", "pct_intact", "n_windows"], seg_rows)
    wr("chr1_junctions.tsv", ["species", "q_chr", "left_label", "right_label", "exchange_ref_mb"], junc_rows)
    rep = "\n".join(lines)
    open(os.path.join(args.outdir, "chr1_report.txt"), "w").write(rep + "\n")
    print(rep)
    print(f"\nFiles in {args.outdir}: chr1_chromosomes.tsv, chr1_segments.tsv, chr1_junctions.tsv, chr1_report.txt")


if __name__ == "__main__":
    main()
