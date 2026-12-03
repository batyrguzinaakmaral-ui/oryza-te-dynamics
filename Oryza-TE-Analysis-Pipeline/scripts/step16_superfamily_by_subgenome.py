#!/usr/bin/env python3
"""
step16_superfamily_by_subgenome.py

TE superfamily composition per subgenome leaf (e.g. minuta_B, minuta_C, alta_D, officinalis_C ...).

Input
  step9 subgenome_segments.tsv   species  seq  start  end  label  n_genes   (subgenome of each gene-bearing segment)
  step4 genome_seq_lengths.tsv   genome  seqid  length
  edta/<genome>/<genome>.fa.mod.EDTA.TEanno.gff3

Rules
  * Polyploid chromosomes are cut into subgenome regions from the step9 segments: the border between two
    neighbouring segments is the midpoint of the gap, first/last region run to the chromosome ends.
  * Chromosomes missing from step9 (pure chromosomes below the gene cut-off) take the letter of their name
    (B1 -> B, C7 -> C, D3 -> D).
  * Diploid species (officinalis, rhizomatis, eichingeri) are one C leaf; only chr/Chr<number> sequences count.
  * Unplaced scaffolds are ignored.
  * Coverage is the union of TE calls per family group (overlaps are not double counted), as in step14.
Output
  superfamily_by_leaf.tsv      leaf, species, subgenome, region_bp, group, bp, pct_of_subgenome, pct_of_TE
  superfamily_matrix.tsv       leaf x group, % of the subgenome
Usage (run from /xdisk/dcopetti/mdalam/rte)
  python3 step16_superfamily_by_subgenome.py \
      --segments $D/te_atlas_step9_nc/subgenome_segments.tsv \
      --lens $D/te_atlas_step4_nc/genome_seq_lengths.tsv \
      --edta-dir edta --outdir $D/te_atlas_step16_nc
Stdlib only.
"""
import argparse, csv, os, re, sys
from collections import defaultdict

csv.field_size_limit(sys.maxsize)
CLS = re.compile(r"classification=([^;\s]+)")
GROUPS = ["Gypsy", "Copia", "LTR_other", "CACTA", "Mutator", "hAT", "PIF", "Tc1", "Helitron", "MITE", "nonLTR", "other"]
DIPLOID = {"officinalis", "rhizomatis", "eichingeri"}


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


def regions_for(chrom, length, segs, diploid):
    """list of (start0, end0, subgenome) covering the chromosome, 0-based half-open"""
    if diploid:
        return [(0, length, "C")]
    if segs:
        segs = sorted(segs)
        out = []
        for i, (s, e, lab) in enumerate(segs):
            lo = 0 if i == 0 else (segs[i - 1][1] + s) // 2
            hi = length if i == len(segs) - 1 else (e + segs[i + 1][0]) // 2
            out.append((lo, hi, lab))
        return out
    m = re.match(r"^([BCD])\d+$", chrom)
    return [(0, length, m.group(1))] if m else []


def overlap_len(merged, lo, hi):
    tot = 0
    for s, e in merged:           # 1-based inclusive
        a, b = max(s - 1, lo), min(e, hi)
        if b > a:
            tot += b - a
    return tot


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--segments", required=True)
    ap.add_argument("--lens", required=True)
    ap.add_argument("--edta-dir", default="edta")
    ap.add_argument("--outdir", required=True)
    a = ap.parse_args()
    os.makedirs(a.outdir, exist_ok=True)

    segs = defaultdict(list)
    with open(a.segments) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            segs[(r["species"], r["seq"])].append((int(r["start"]), int(r["end"]), r["label"]))
    lens = defaultdict(dict)
    gid = {}
    with open(a.lens) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            m = re.match(r"ncomms2024_Oryza_([a-z]+)_", r["genome"])
            if m:
                lens[m.group(1)][r["seqid"]] = int(r["length"])
                gid[m.group(1)] = r["genome"]

    rows, matrix = [], {}
    for sp in sorted(lens):
        diploid = sp in DIPLOID
        gff = os.path.join(a.edta_dir, gid[sp], gid[sp] + ".fa.mod.EDTA.TEanno.gff3")
        if not os.path.exists(gff):
            print(f"[{sp}] MISSING {gff}")
            continue
        chroms = {}
        for ch, L in lens[sp].items():
            ok = re.match(r"^(chr|Chr)\d+$", ch) if diploid else re.match(r"^[BCD]\d+$", ch)
            if ok:
                chroms[ch] = L
        iv = defaultdict(lambda: defaultdict(list))        # chrom -> group -> [(s,e)]
        n = 0
        with open(gff) as fh:
            for line in fh:
                if line.startswith("#"):
                    continue
                c = line.split("\t")
                if len(c) < 9 or c[0] not in chroms:
                    continue
                m = CLS.search(c[8])
                if not m:
                    continue
                s, e = int(c[3]), int(c[4])
                if e < s:
                    s, e = e, s
                iv[c[0]][group_of(m.group(1))].append((s, e))
                n += 1
        bp = defaultdict(lambda: defaultdict(int))         # subgenome -> group -> bp
        reg_bp = defaultdict(int)
        for ch, L in chroms.items():
            merged = {g: merge(v) for g, v in iv[ch].items()}
            for lo, hi, lab in regions_for(ch, L, segs.get((sp, ch), []), diploid):
                reg_bp[lab] += hi - lo
                for g in GROUPS:
                    if g in merged:
                        bp[lab][g] += overlap_len(merged[g], lo, hi)
        print(f"[{sp}] {n} TE calls on {len(chroms)} chromosomes; regions: " +
              ", ".join(f"{k}={v/1e6:.0f} Mb" for k, v in sorted(reg_bp.items())))
        for lab in sorted(reg_bp):
            tot = sum(bp[lab].values())
            leaf = f"{sp}_{lab}"
            matrix[leaf] = {}
            for g in GROUPS:
                v = bp[lab].get(g, 0)
                pct_sub = 100.0 * v / reg_bp[lab]
                pct_te = 100.0 * v / tot if tot else 0.0
                matrix[leaf][g] = pct_sub
                rows.append([leaf, sp, lab, reg_bp[lab], g, v, round(pct_sub, 3), round(pct_te, 2)])

    with open(os.path.join(a.outdir, "superfamily_by_leaf.tsv"), "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["leaf", "species", "subgenome", "region_bp", "group", "bp", "pct_of_subgenome", "pct_of_TE"])
        w.writerows(rows)
    with open(os.path.join(a.outdir, "superfamily_matrix.tsv"), "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["leaf"] + GROUPS + ["total"])
        for leaf, d in matrix.items():
            w.writerow([leaf] + [round(d[g], 3) for g in GROUPS] + [round(sum(d.values()), 3)])
    print("\n% of subgenome covered by each family group:")
    print("%-20s" % "leaf" + "".join("%9s" % g[:8] for g in GROUPS))
    for leaf, d in matrix.items():
        print("%-20s" % leaf + "".join("%9.2f" % d[g] for g in GROUPS))
    print(f"\nFiles in {a.outdir}: superfamily_by_leaf.tsv, superfamily_matrix.tsv")


if __name__ == "__main__":
    main()
