#!/usr/bin/env python3
"""
step14_chromosome_portrait.py  --  "head to toe" look at ONE chromosome.

Per window along the chromosome (default 250 kb) it collects:
  * TE cover by family group: Gypsy, Copia, LTR_other, CACTA, Mutator, hAT, PIF, Tc1, Helitron, MITE, nonLTR, other
    (from EDTA TEanno.gff3; share of window bp, overlaps merged inside a group), total TE, intact TE (intact.gff3)
  * BUSCO gene count (from step4 orthologs: a gene-density proxy; NOT a full gene annotation)
  * subgenome label (step9 segment), strand of the ortholog relative to the reference (+/-),
    reference chromosome and reference position of the orthologs (collinearity)
It also writes:
  * junction_context: every TE call within +---ctx bp of each subgenome junction (family, start, end, intact)
  * report: chromosome length, subgenome blocks, centromere candidate (gene-poor + TE-rich stretch),
    chromosome ends, reference-axis jumps (translocation candidates), inverted runs (inversion candidates),
    TE family composition near the junction vs chromosome average.

Usage (from /xdisk/dcopetti/mdalam/rte), example minuta chromosome 1 (C-arm + B-end):
    D=dual_students_te_oryza_nku/data
    python3 step14_chromosome_portrait.py --species minuta --chrom CM106827.1 \
        --orthologs-dir $D/te_atlas_step4 --segments $D/te_atlas_step9/subgenome_segments.tsv \
        --lens $D/te_atlas_step4/genome_seq_lengths.tsv --edta-dir edta --outdir $D/te_atlas_step14
Repeat with --chrom CM106815.1 for the homeolog, and with --species officinalis (no segments needed) as baseline.
Stdlib only.
"""
import argparse, csv, glob, os, re, sys
from collections import defaultdict, Counter

csv.field_size_limit(sys.maxsize)
CLS = re.compile(r"classification=([^;\s]+)")
GROUPS = ["Gypsy", "Copia", "LTR_other", "CACTA", "Mutator", "hAT", "PIF", "Tc1", "Helitron", "MITE", "nonLTR", "other"]


def group_of(cl):
    c = cl.lower()
    if c.startswith("ltr"):
        return "Gypsy" if "gypsy" in c else "Copia" if "copia" in c else "LTR_other"
    if "mite" in c:
        return "MITE"
    if "dtc" in c or "cacta" in c:
        return "CACTA"
    if "dtm" in c or "mutator" in c:
        return "Mutator"
    if "dta" in c or "hat" in c:
        return "hAT"
    if "dth" in c or "pif" in c or "harbinger" in c:
        return "PIF"
    if "dtt" in c or "tc1" in c or "mariner" in c:
        return "Tc1"
    if "helitron" in c or "dhh" in c:
        return "Helitron"
    if "line" in c or "sine" in c or "nonltr" in c:
        return "nonLTR"
    return "other"


def merge(iv):
    out = []
    for s, e in sorted(iv):
        if out and s <= out[-1][1] + 1:
            if e > out[-1][1]:
                out[-1][1] = e
        else:
            out.append([s, e])
    return out


def cover(merged, length, win):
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


def read_gff(path, chrom):
    feats = []
    with open(path) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            c = line.split("\t")
            if len(c) < 9 or c[0] != chrom:
                continue
            m = CLS.search(c[8])
            if not m:
                continue
            s, e = int(c[3]), int(c[4])
            if e < s:
                s, e = e, s
            feats.append((s, e, m.group(1), c[6]))
    return feats


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--species", required=True)
    ap.add_argument("--chrom", required=True)
    ap.add_argument("--orthologs-dir", required=True)
    ap.add_argument("--segments", default="")
    ap.add_argument("--lens", required=True)
    ap.add_argument("--edta-dir", default="edta")
    ap.add_argument("--genome", default="", help="full genome id; default: first in --lens containing _Oryza_<species>_")
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--win", type=int, default=250000)
    ap.add_argument("--ctx", type=int, default=200000, help="TE calls listed within +- this distance of a junction")
    ap.add_argument("--near", type=int, default=1000000, help="window for junction vs chromosome TE composition")
    ap.add_argument("--jump-mb", type=float, default=3.0)
    ap.add_argument("--min-run", type=int, default=8, help="min consecutive orthologs for a block to count in collinearity breaks")
    args = ap.parse_args()
    os.makedirs(args.outdir, exist_ok=True)
    tag = f"{args.species}_{args.chrom}"

    genome, length = args.genome, None
    with open(args.lens) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            if not genome and f"_Oryza_{args.species}_" in r["genome"]:
                genome = r["genome"]
            if r["genome"] == genome and r["seqid"] == args.chrom:
                length = int(r["length"])
    if not genome or not length:
        sys.exit(f"[ERROR] genome/chromosome not found in {args.lens} (species={args.species}, chrom={args.chrom})")
    gff = os.path.join(args.edta_dir, genome, f"{genome}.fa.mod.EDTA.TEanno.gff3")
    if not os.path.isfile(gff):
        hits = glob.glob(os.path.join(args.edta_dir, "**", f"*{genome}*.TEanno.gff3"), recursive=True)
        if not hits:
            sys.exit(f"[ERROR] no TEanno.gff3 for {genome} under {args.edta_dir}")
        gff = hits[0]
    intact_p = gff.replace(".TEanno.gff3", ".intact.gff3")
    feats = read_gff(gff, args.chrom)
    ifeats = read_gff(intact_p, args.chrom) if os.path.isfile(intact_p) else []
    print(f"[{tag}] length {length/1e6:.1f} Mb, {len(feats)} TE calls, {len(ifeats)} intact")
    cls_count = Counter(f[2] for f in feats)
    print("  classification strings seen (top 12):", cls_count.most_common(12))

    n = (length + args.win - 1) // args.win
    gcov = {}
    by = defaultdict(list)
    for s, e, cl, st in feats:
        by[group_of(cl)].append((s, e))
    allm = merge([(s, e) for s, e, _, _ in feats])
    gcov["all"] = cover(allm, length, args.win)
    for g in GROUPS:
        gcov[g] = cover(merge(by.get(g, [])), length, args.win)
    gcov["intact"] = cover(merge([(s, e) for s, e, _, _ in ifeats]), length, args.win)

    # orthologs on this chromosome
    genes = []   # (q_start, q_end, ref_seq, ref_mb, orient)
    op = os.path.join(args.orthologs_dir, f"busco_orthologs_{args.species}_vs_officinalis.tsv")
    if os.path.isfile(op):
        with open(op) as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                if r["q_seq"] == args.chrom:
                    genes.append((int(r["q_start"]), int(r["q_end"]), r["ref_seq"], int(r["ref_start"]) / 1e6, r.get("rel_orientation", "")))
        genes.sort()
    else:
        print(f"[WARN] {op} not found: no gene/collinearity tracks")
    segs = []
    if args.segments and os.path.isfile(args.segments):
        with open(args.segments) as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                if r["species"] == args.species and r["seq"] == args.chrom:
                    segs.append((int(r["start"]), int(r["end"]), r["label"]))
        segs.sort()

    # window table
    main_ref = Counter(g[2] for g in genes).most_common(1)[0][0] if genes else ""
    rows = []
    for b in range(n):
        ws, we = b * args.win, min((b + 1) * args.win, length)
        w = we - ws
        gi = [g for g in genes if ws <= (g[0] + g[1]) / 2 < we]
        refs = sorted(g[3] for g in gi if g[2] == main_ref)
        refmed = refs[len(refs) // 2] if refs else float("nan")
        plus = sum(1 for g in gi if g[4] == "+")
        minus = sum(1 for g in gi if g[4] == "-")
        mid = (ws + we) / 2
        lab = next((l for s, e, l in segs if s <= mid <= e), "")
        rows.append([ws, we, lab, len(gi), round(refmed, 2) if refs else "", plus, minus] +
                    [round(gcov[k][b] / w, 4) for k in ["all", "intact"] + GROUPS])
    hdr = ["win_start", "win_end", "subgenome", "busco_genes", "ref_median_mb", "n_plus", "n_minus", "frac_all", "frac_intact"] + ["frac_" + g for g in GROUPS]
    with open(os.path.join(args.outdir, f"portrait_{tag}.tsv"), "w", newline="") as fh:
        w_ = csv.writer(fh, delimiter="\t"); w_.writerow(hdr); w_.writerows(rows)

    # report
    L = [f"{tag}  genome {genome}", f"length {length/1e6:.1f} Mb; windows {args.win/1e3:.0f} kb; main reference chromosome of orthologs: {main_ref}"]
    for s, e, lab in segs:
        L.append(f"  subgenome block {lab}: {s/1e6:.1f}-{e/1e6:.1f} Mb")
    # centromere candidate: 5 Mb running window, lowest BUSCO genes / TE-richest
    if genes:
        k = max(1, int(5e6 // args.win))
        best = None
        for i in range(0, n - k + 1):
            gn = sum(r[3] for r in rows[i:i + k])
            te = sum(r[7] for r in rows[i:i + k]) / k
            sc = gn - 20 * te          # few genes + much TE
            if best is None or sc < best[0]:
                best = (sc, i, gn, te)
        L.append(f"centromere CANDIDATE (5 Mb stretch with fewest BUSCO genes and much TE): {rows[best[1]][0]/1e6:.1f}-{rows[min(best[1]+k, n)-1][1]/1e6:.1f} Mb "
                 f"(genes {best[2]}, TE {100*best[3]:.0f}%). Confirm with centromeric satellite (CentO) before claiming.")
    e1 = sum(r[7] for r in rows[:4]) / max(1, len(rows[:4]))
    e2 = sum(r[7] for r in rows[-4:]) / max(1, len(rows[-4:]))
    mid_te = sum(r[7] for r in rows) / len(rows)
    L.append(f"TE cover: whole chromosome {100*mid_te:.0f}%, first 1 Mb {100*e1:.0f}%, last 1 Mb {100*e2:.0f}%")
    # jumps and inversions along the chromosome
    L.append("\nCollinearity breaks between blocks of >= %d consecutive orthologs (isolated single genes on other reference chromosomes are ignored as noise):" % args.min_run)
    cur, runs_ = [], []
    for g in genes:
        if cur and (g[2] != cur[-1][2] or abs(g[3] - cur[-1][3]) > args.jump_mb):
            runs_.append(cur)
            cur = []
        cur.append(g)
    if cur:
        runs_.append(cur)
    big = [r for r in runs_ if len(r) >= args.min_run]
    nb = 0
    for p, q in zip(big, big[1:]):
        if p[-1][2] != q[0][2] or abs(p[-1][3] - q[0][3]) > args.jump_mb:
            L.append(f"  at query {p[-1][1]/1e6:.2f}-{q[0][0]/1e6:.2f} Mb: {p[-1][2]}:{p[-1][3]:.1f} Mb ({len(p)} genes) -> {q[0][2]}:{q[0][3]:.1f} Mb ({len(q)} genes)")
            nb += 1
    if not nb:
        L.append("  none")
    L.append(f"(isolated short runs ignored: {sum(1 for r in runs_ if len(r) < args.min_run)})")
    L.append("Inverted runs (>= 10 consecutive orthologs with the opposite orientation to the chromosome majority):")
    ori = [g[4] for g in genes if g[4] in "+-"]
    maj = Counter(ori).most_common(1)[0][0] if ori else "+"
    run, runs = [], []
    for g in genes:
        if g[4] and g[4] != maj:
            run.append(g)
        else:
            if len(run) >= 10:
                runs.append(run)
            run = []
    if len(run) >= 10:
        runs.append(run)
    for r in runs:
        L.append(f"  {r[0][0]/1e6:.2f}-{r[-1][1]/1e6:.2f} Mb, {len(r)} genes, ref {r[0][3]:.1f}-{r[-1][3]:.1f} Mb")
    if not runs:
        L.append("  none")
    # junctions
    jlist = [((a[1] + b[0]) // 2, a[2], b[2]) for a, b in zip(segs, segs[1:])]
    comp_all = {g: sum(e - s + 1 for s, e in merge(by.get(g, []))) / length for g in GROUPS}
    ctx_rows = []
    for jx, l1, l2 in jlist:
        L.append(f"\nJUNCTION {l1}>{l2} at {jx/1e6:.2f} Mb: TE family cover within +-{args.near/1e6:.1f} Mb vs whole chromosome")
        lo, hi = jx - args.near, jx + args.near
        for g in GROUPS:
            iv = [(max(s, lo), min(e, hi)) for s, e, cl, _ in feats if group_of(cl) == g and e >= lo and s <= hi]
            near = sum(e - s + 1 for s, e in merge(iv)) / (hi - lo)
            if comp_all[g] > 0.002 or near > 0.002:
                L.append(f"   {g:10s} near {100*near:5.1f}%  chromosome {100*comp_all[g]:5.1f}%  ratio {near/comp_all[g] if comp_all[g] else float('nan'):4.2f}")
        for s, e, cl, st in feats:
            if e >= jx - args.ctx and s <= jx + args.ctx:
                ctx_rows.append([f"{jx}", l1 + ">" + l2, s, e, cl, st, "yes" if any(abs(s - a) < 50 and abs(e - b_) < 50 for a, b_, _, _ in ifeats) else "no"])
        gn = [g for g in genes if jx - args.ctx <= g[0] <= jx + args.ctx]
        L.append(f"   BUSCO genes within +-{args.ctx/1e3:.0f} kb of the junction: {len(gn)}")
    with open(os.path.join(args.outdir, f"junction_context_{tag}.tsv"), "w", newline="") as fh:
        w_ = csv.writer(fh, delimiter="\t"); w_.writerow(["junction_bp", "junction", "te_start", "te_end", "classification", "strand", "intact"]); w_.writerows(ctx_rows)
    rep = "\n".join(L)
    open(os.path.join(args.outdir, f"portrait_report_{tag}.txt"), "w").write(rep + "\n")
    print(rep)
    print(f"\nFiles in {args.outdir}: portrait_{tag}.tsv, junction_context_{tag}.tsv, portrait_report_{tag}.txt")


if __name__ == "__main__":
    main()
