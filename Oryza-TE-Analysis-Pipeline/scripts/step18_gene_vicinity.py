#!/usr/bin/env python3
"""step18_gene_vicinity.py (stdlib only) -- module q3: TE neighbourhood of genes (supervisor question 3).
Also writes the per-gene table that questions 4 and 5 will read.

For every BUSCO gene: fraction of bases covered by TEs in four flank rings on each side
(0-2 kb, 2-5 kb, 5-10 kb, 10-50 kb from the gene boundary; up/downstream by gene strand), for classes
all / LTR / DNA / MITE / Helitron. Null: random positions on the same chromosome with the same gene lengths
(NULL_PER_GENE random draws per gene), same ring definition. Ratio = mean observed / mean null; 95% CI by bootstrap over genes.

Inputs : EDTA annotation per species (GFF3, TEanno), BUSCO gene table (step8 homeolog_assignment.tsv, columns
         busco_id species subgenome seq start end strand).
Usage  : python3 step18_gene_vicinity.py --gff alta=/path/alta.TEanno.gff3 --gff minuta=/path/minuta.TEanno.gff3 ...
             --genes te_atlas_step8_nc/homeolog_assignment.tsv --out te_atlas_step18_nc [--null-per-gene 5 --boot 1000 --seed 1]
         python3 step18_gene_vicinity.py --selftest
Class rules (from GFF column 3, case-insensitive): LTR = contains 'ltr_retrotransposon'; MITE = contains 'mite';
Helitron = contains 'helitron'; TIR = contains 'tir_transposon'; DNA = TIR + MITE + Helitron; all = union of every feature except
target_site_duplication. CHECK the printed genome-wide fractions against step11 genome_te_totals before trusting the result.
Limits: assembly gaps (N) are not excluded; BUSCO genes only (conserved, probably gene-dense/euchromatic); gene models not used.
"""
import argparse, bisect, csv, os, random, sys
from collections import defaultdict

RINGS = [(0, 2000), (2000, 5000), (5000, 10000), (10000, 50000)]
CLASSES = ["all", "LTR", "DNA", "MITE", "Helitron"]

def te_classes(ftype):
    t = ftype.lower()
    if t == "target_site_duplication": return []
    out = ["all"]
    if "ltr_retrotransposon" in t: out.append("LTR")
    if "mite" in t: out += ["MITE", "DNA"]
    elif "helitron" in t: out += ["Helitron", "DNA"]
    elif "tir_transposon" in t: out.append("DNA")
    return out

class Cover:
    """merged intervals with prefix sums: covered(a,b) in O(log n)"""
    def __init__(self, ivs):
        ivs.sort(); m = []
        for s, e in ivs:
            if m and s <= m[-1][1]: m[-1][1] = max(m[-1][1], e)
            else: m.append([s, e])
        self.s = [x[0] for x in m]; self.e = [x[1] for x in m]
        self.cum = [0]
        for s, e in m: self.cum.append(self.cum[-1] + e - s)
    def below(self, x):
        i = bisect.bisect_right(self.s, x)           # intervals starting at or before x
        if i == 0: return 0
        return self.cum[i - 1] + min(x, self.e[i - 1]) - self.s[i - 1]
    def covered(self, a, b):
        return max(0, self.below(b) - self.below(a)) if b > a else 0

def load_gff(path):
    raw = defaultdict(lambda: defaultdict(list)); chrlen = defaultdict(int)
    opener = open
    with opener(path) as f:
        for line in f:
            if line.startswith("#") or not line.strip(): continue
            p = line.rstrip("\n").split("\t")
            if len(p) < 5: continue
            try: s, e = int(p[3]) - 1, int(p[4])
            except ValueError: continue
            chrlen[p[0]] = max(chrlen[p[0]], e)
            for c in te_classes(p[2]): raw[c][p[0]].append([s, e])
    cov = {c: {ch: Cover(iv) for ch, iv in d.items()} for c, d in raw.items()}
    return cov, chrlen

def flank_values(cov, chrom, start, end, clen, strand):
    """returns {(class, side, ring_idx): fraction}; side = 'up'/'down' relative to gene strand; flank clipped to chromosome"""
    res = {}
    for side in ("up", "down"):
        left = (side == "up") == (strand != "-")      # left of gene = upstream for + strand genes
        for ri, (r0, r1) in enumerate(RINGS):
            if left: a, b = start - r1, start - r0
            else: a, b = end + r0, end + r1
            a, b = max(0, a), min(clen, b)
            L = b - a
            for c in CLASSES:
                cv = cov.get(c, {}).get(chrom)
                res[(c, side, ri)] = (cv.covered(a, b) / L) if (cv and L > 0) else (0.0 if L > 0 else None)
    return res

def mean_ok(v):
    v = [x for x in v if x is not None]; return sum(v) / len(v) if v else float("nan")

def run(species_gff, genes_path, outdir, null_per_gene, boot, seed):
    rng = random.Random(seed); os.makedirs(outdir, exist_ok=True)
    genes = defaultdict(list)
    with open(genes_path, newline="") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            genes[r["species"]].append(r)
    wide_head = ["species", "busco_id", "subgenome", "chrom", "gene_start", "gene_end", "gene_len"] + \
        [f"{c}_{side}_{ri}" for c in CLASSES for side in ("up", "down") for ri in range(len(RINGS))]
    fw = open(os.path.join(outdir, "gene_vicinity_flanks.tsv"), "w"); fw.write("\t".join(wide_head) + "\n")
    summ = []
    for sp, gff in species_gff.items():
        cov, chrlen = load_gff(gff)
        tot = {c: sum(cv.cum[-1] for cv in cov.get(c, {}).values()) for c in CLASSES}
        genome = sum(chrlen.values())
        print(sp, "genome-wide covered fraction (of annotated chromosome extent):",
              {c: round(tot[c] / genome, 3) for c in CLASSES if genome})
        gl = [g for g in genes.get(sp, []) if g["seq"] in chrlen]
        if not gl: print("  no genes matched chromosome names for", sp); continue
        obs = defaultdict(lambda: defaultdict(list))       # (sub) -> key -> list over genes
        nul = defaultdict(lambda: defaultdict(list))
        for g in gl:
            ch, s, e, st = g["seq"], int(g["start"]), int(g["end"]), g["strand"]
            fv = flank_values(cov, ch, s, e, chrlen[ch], st)
            fw.write("\t".join([sp, g["busco_id"], g["subgenome"], ch, str(s), str(e), str(e - s)] +
                               [("" if fv[(c, sd, ri)] is None else f"{fv[(c, sd, ri)]:.4f}")
                                for c in CLASSES for sd in ("up", "down") for ri in range(len(RINGS))]) + "\n")
            for k, v in fv.items():
                obs[g["subgenome"]][k].append(v); obs["ALL"][k].append(v)
            for _ in range(null_per_gene):
                glen = e - s; ps = rng.randint(60000, max(60001, chrlen[ch] - glen - 60000))
                nv = flank_values(cov, ch, ps, ps + glen, chrlen[ch], rng.choice("+-"))
                for k, v in nv.items():
                    nul[g["subgenome"]][k].append(v); nul["ALL"][k].append(v)
        for sub in sorted(obs):
            for (c, side, ri), vals in sorted(obs[sub].items()):
                v = [x for x in vals if x is not None]; nm = mean_ok(nul[sub][(c, side, ri)])
                if not v or nm != nm or nm == 0: continue
                om = sum(v) / len(v)
                bs = sorted((sum(rng.choice(v) for _ in v) / len(v)) / nm for _ in range(boot))
                summ.append([sp, sub, c, side, f"{RINGS[ri][0]//1000}-{RINGS[ri][1]//1000}kb", len(v),
                             f"{om:.4f}", f"{nm:.4f}", f"{om/nm:.3f}", f"{bs[int(.025*boot)]:.3f}", f"{bs[int(.975*boot)-1]:.3f}"])
    fw.close()
    with open(os.path.join(outdir, "gene_vicinity_vs_null.tsv"), "w") as f:
        f.write("\t".join(["species", "subgenome", "class", "side", "ring", "n_genes", "mean_observed",
                           "mean_null", "ratio_obs_null", "ci_lo", "ci_hi"]) + "\n")
        for r in summ: f.write("\t".join(map(str, r)) + "\n")
    print("wrote gene_vicinity_flanks.tsv and gene_vicinity_vs_null.tsv in", outdir, "(", len(summ), "summary rows )")

def selftest():
    import tempfile
    rng = random.Random(3); d = tempfile.mkdtemp(); L = 6_000_000
    genes = [(1_000_000 + 400_000 * i, 1_003_000 + 400_000 * i) for i in range(12)]
    gff = []; 
    def near_gene(a, b): return any(a < ge + 6000 and b > gs - 6000 for gs, ge in genes)
    for _ in range(4000):                                   # TE-free zone of +-6 kb around every gene, otherwise 50% covered
        a = rng.randint(0, L - 3000)
        if near_gene(a, a + 2000): continue
        t = rng.choice(["Gypsy_LTR_retrotransposon", "TIR_transposon", "helitron", "MITE", "target_site_duplication"])
        gff.append(f"chr1\tEDTA\t{t}\t{a+1}\t{a+2000}\t.\t+\t.\tName=x")
    gp = os.path.join(d, "t.gff3"); open(gp, "w").write("\n".join(gff) + "\n")
    gt = os.path.join(d, "genes.tsv")
    with open(gt, "w") as f:
        f.write("busco_id\tspecies\tsubgenome\tseq\tstart\tend\tstrand\n")
        for i, (a, b) in enumerate(genes): f.write(f"g{i}\tsp\tC\tchr1\t{a}\t{b}\t{'+-'[i%2]}\n")
    run({"sp": gp}, gt, os.path.join(d, "out"), 40, 300, 1)
    rows = [r for r in csv.DictReader(open(os.path.join(d, "out", "gene_vicinity_vs_null.tsv")), delimiter="\t")
            if r["subgenome"] == "ALL" and r["class"] == "all" and r["side"] == "up"]
    got = {r["ring"]: float(r["ratio_obs_null"]) for r in rows}; print(got)
    assert got["0-2kb"] < 0.3 and got["2-5kb"] < 0.4, "ring next to the gene must be strongly depleted"
    assert 0.7 < got["10-50kb"] < 1.3, "far ring must be near 1"
    wide = open(os.path.join(d, "out", "gene_vicinity_flanks.tsv")).read().splitlines()
    assert len(wide) == 13 and len(wide[1].split("\t")) == len(wide[0].split("\t"))
    print("SELFTEST OK")

if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--gff", action="append", default=[], help="species=path (repeatable)")
    ap.add_argument("--genes"); ap.add_argument("--out", default="te_atlas_step18_nc")
    ap.add_argument("--null-per-gene", type=int, default=5); ap.add_argument("--boot", type=int, default=1000)
    ap.add_argument("--seed", type=int, default=1); ap.add_argument("--selftest", action="store_true")
    a = ap.parse_args()
    if a.selftest: selftest(); sys.exit(0)
    if not a.gff or not a.genes: sys.exit("need --gff species=path (one or more) and --genes")
    run(dict(x.split("=", 1) for x in a.gff), a.genes, a.out, a.null_per_gene, a.boot, a.seed)
