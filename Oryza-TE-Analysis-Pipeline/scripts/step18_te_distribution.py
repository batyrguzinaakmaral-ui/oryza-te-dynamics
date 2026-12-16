#!/usr/bin/env python3
"""step18_te_distribution.py  (stdlib only)  -- module q1: are TEs spread evenly or in clusters?

Answers supervisor question 1 on the 1 Mb window table (step11) with BUSCO gene positions (step8).

Per species, for the classes all / LTR / DNA / intact:
  1. distribution_autocorr.tsv        lag 1..10 autocorrelation of the TE fraction along each chromosome
                                      (raw, and after removing the part explained by BUSCO gene density in the same window)
  2. distribution_windows_summary.tsv clustering index = variance of 5-window block means / the same under shuffling of
                                      windows inside each chromosome (1 = even/random, >1 = clustered), one-sided permutation p;
                                      also computed on gene-density-adjusted residuals; Spearman rho of TE fraction with gene density
  3. distribution_dense_vs_sparse.tsv top vs bottom quartile of total-TE windows: gene density, distance to chromosome end (% of
                                      chromosome), LTR/DNA ratio, intact share

Notes on method (also put these in the report):
  * Within-chromosome shuffling leaves the plain variance of windows unchanged, so clustering is measured with the variance
    of block means, which is larger than expected when similar windows sit next to each other.
  * "after gene density" = residual of an OLS fit of the TE fraction on BUSCO genes per window (each chromosome centred).
    This is a residual autocorrelation, not a formal partial autocorrelation function.
  * BUSCO genes (~6,000 per subgenome) are a coarse proxy for gene density; no full annotation is used.
  * Windows are strongly autocorrelated, so no p-values are given for the Spearman correlations.
Usage:
  python3 step18_te_distribution.py --module q1 --windows te_atlas_step11_nc/te_density_windows.tsv \
      --genes te_atlas_step8_nc/homeolog_assignment.tsv --out te_atlas_step18_nc [--perms 1000] [--seed 1]
  python3 step18_te_distribution.py --selftest
"""
import argparse, csv, os, random, sys, math
from collections import defaultdict

WIN = 1_000_000
CLASSES = [("all", "frac_all"), ("LTR", "frac_LTR"), ("DNA", "frac_DNA"), ("intact", "frac_intact")]
BLOCK = 5
MAXLAG = 10

def mean(x): return sum(x) / len(x) if x else float("nan")

def read_tsv(p):
    with open(p, newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))

def load(windows_path, genes_path):
    """returns {species: {chrom: dict(start=[..], frac_*=[..], genes=[..], length=int)}} (full 1 Mb windows only)"""
    data = defaultdict(lambda: defaultdict(lambda: defaultdict(list)))
    for r in read_tsv(windows_path):
        s, c = r["species"], r["chrom"]
        st, en = int(r["win_start"]), int(r["win_end"])
        d = data[s][c]
        d["_len"] = [max(en, d["_len"][0] if d["_len"] else 0)]
        if en - st != WIN:           # drop the short last window of each chromosome
            continue
        d["start"].append(st)
        for _, col in CLASSES:
            d[col].append(float(r[col]))
    genecount = defaultdict(lambda: defaultdict(lambda: defaultdict(int)))
    for r in read_tsv(genes_path):
        s, c = r["species"], r["seq"]
        if s in data and c in data[s]:
            mid = (int(r["start"]) + int(r["end"])) // 2
            genecount[s][c][mid // WIN] += 1
    for s in data:
        for c in data[s]:
            d = data[s][c]
            d["genes"] = [genecount[s][c].get(st // WIN, 0) for st in d["start"]]
    return data

def centred(x):
    m = mean(x); return [v - m for v in x]

def residuals(chroms, col):
    """OLS of TE fraction on gene count pooled over chromosomes (each centred) -> residual lists per chromosome"""
    num = den = 0.0
    for d in chroms:
        xc, gc = centred(d[col]), centred(d["genes"])
        num += sum(a * b for a, b in zip(xc, gc)); den += sum(b * b for b in gc)
    beta = num / den if den > 0 else 0.0
    return [[a - beta * b for a, b in zip(centred(d[col]), centred(d["genes"]))] for d in chroms]

def autocorr(series_list, k):
    """pooled lag-k autocorrelation of centred series (list of lists)"""
    prod = npair = ss = nn = 0
    for x in series_list:
        x = centred(x) if False else x
        for i in range(len(x) - k):
            prod += x[i] * x[i + k]; npair += 1
        ss += sum(v * v for v in x); nn += len(x)
    if npair == 0 or ss == 0: return float("nan")
    return (prod / npair) / (ss / nn)

def block_var(series_list):
    vals = []
    for x in series_list:
        nb = len(x) // BLOCK
        vals += [mean(x[b * BLOCK:(b + 1) * BLOCK]) for b in range(nb)]
    return mean([(v - mean(vals)) ** 2 for v in vals]) if len(vals) > 1 else float("nan")

def cluster_index(series_list, perms, rng):
    """observed block-variance / mean block-variance after shuffling windows within each chromosome; one-sided p"""
    obs = block_var(series_list)
    null = []
    for _ in range(perms):
        sh = []
        for x in series_list:
            y = list(x); rng.shuffle(y); sh.append(y)
        null.append(block_var(sh))
    ge = sum(1 for v in null if v >= obs)
    return obs / mean(null), (ge + 1) / (perms + 1)

def ranks(x):
    order = sorted(range(len(x)), key=lambda i: x[i]); r = [0.0] * len(x); i = 0
    while i < len(x):
        j = i
        while j + 1 < len(x) and x[order[j + 1]] == x[order[i]]: j += 1
        for k in range(i, j + 1): r[order[k]] = (i + j) / 2 + 1
        i = j + 1
    return r

def spearman(a, b):
    ra, rb = ranks(a), ranks(b); ma, mb = mean(ra), mean(rb)
    num = sum((x - ma) * (y - mb) for x, y in zip(ra, rb))
    den = math.sqrt(sum((x - ma) ** 2 for x in ra) * sum((y - mb) ** 2 for y in rb))
    return num / den if den else float("nan")

def run_q1(data, outdir, perms, seed):
    rng = random.Random(seed)
    os.makedirs(outdir, exist_ok=True)
    ac_rows, sum_rows, ds_rows = [], [], []
    for sp in sorted(data):
        chroms = [d for c, d in sorted(data[sp].items()) if len(d["start"]) >= 2 * BLOCK]
        nwin = sum(len(d["start"]) for d in chroms)
        allg = [g for d in chroms for g in d["genes"]]
        for cname, col in CLASSES:
            raw = [centred(d[col]) for d in chroms]
            res = residuals(chroms, col)
            for k in range(1, MAXLAG + 1):
                ac_rows.append([sp, cname, k, f"{autocorr(raw, k):.4f}", f"{autocorr(res, k):.4f}"])
            ci_raw, p_raw = cluster_index([d[col] for d in chroms], perms, rng)
            ci_res, p_res = cluster_index(res, perms, rng)
            allx = [v for d in chroms for v in d[col]]
            rho = spearman(allx, allg)
            sum_rows.append([sp, cname, len(chroms), nwin, f"{mean(allx):.4f}", f"{ci_raw:.3f}", f"{p_raw:.4f}",
                             f"{ci_res:.3f}", f"{p_res:.4f}", f"{rho:.3f}"])
        # dense vs sparse windows (total TE fraction quartiles, species-wide)
        rows = []
        for d in chroms:
            L = d["_len"][0]
            for i, st in enumerate(d["start"]):
                mid = st + WIN / 2
                rows.append(dict(all=d["frac_all"][i], ltr=d["frac_LTR"][i], dna=d["frac_DNA"][i], intact=d["frac_intact"][i],
                                 genes=d["genes"][i], dist=100 * min(mid, L - mid) / L))
        srt = sorted(r["all"] for r in rows)
        q1, q3 = srt[len(srt) // 4], srt[(3 * len(srt)) // 4]
        for label, sel in (("sparse (bottom quartile)", [r for r in rows if r["all"] <= q1]),
                           ("middle", [r for r in rows if q1 < r["all"] < q3]),
                           ("dense (top quartile)", [r for r in rows if r["all"] >= q3])):
            ma = mean([r["all"] for r in sel])
            ds_rows.append([sp, label, len(sel), f"{ma:.3f}", f"{mean([r['genes'] for r in sel]):.2f}",
                            f"{mean([r['dist'] for r in sel]):.1f}",
                            f"{mean([r['ltr'] for r in sel]) / mean([r['dna'] for r in sel]):.2f}",
                            f"{mean([r['intact'] for r in sel]) / ma:.3f}"])
    def w(name, head, rows):
        with open(os.path.join(outdir, name), "w") as f:
            f.write("\t".join(head) + "\n")
            for r in rows: f.write("\t".join(map(str, r)) + "\n")
        print("wrote", os.path.join(outdir, name), len(rows), "rows")
    w("distribution_autocorr.tsv", ["species", "class", "lag", "r_raw", "r_after_gene_density"], ac_rows)
    w("distribution_windows_summary.tsv",
      ["species", "class", "n_chrom", "n_windows", "mean_fraction", "cluster_index_raw", "p_raw",
       "cluster_index_after_gene_density", "p_after_gene_density", "spearman_with_gene_density"], sum_rows)
    w("distribution_dense_vs_sparse.tsv",
      ["species", "window_group", "n_windows", "mean_TE_fraction", "mean_busco_genes_per_Mb",
       "mean_distance_to_chrom_end_pct", "LTR_over_DNA", "intact_share_of_TE"], ds_rows)

def selftest():
    rng = random.Random(7)
    def make(kind):
        chroms = []
        for _ in range(3):
            n = 80; genes = []; te = []
            # a gene-poor block in the middle (pericentromere-like)
            for i in range(n):
                g = 1 if 30 <= i < 50 else 6
                genes.append(max(0, int(rng.gauss(g, 1))))
            for i in range(n):
                if kind == "cluster_from_genes": v = 0.8 - 0.08 * genes[i] + rng.gauss(0, 0.02)
                elif kind == "cluster_independent": v = 0.5 + (0.25 if (i // 12) % 2 else -0.25) + rng.gauss(0, 0.03)
                else: v = 0.5 + rng.gauss(0, 0.1)
                te.append(min(1, max(0, v)))
            chroms.append(dict(start=[i * WIN for i in range(n)], genes=genes, frac_all=te, frac_LTR=te, frac_DNA=te,
                               frac_intact=te, _len=[n * WIN]))
        return chroms
    out = {}
    for kind in ("random", "cluster_from_genes", "cluster_independent"):
        ch = make(kind)
        ci_raw, p_raw = cluster_index([d["frac_all"] for d in ch], 300, rng)
        res = residuals(ch, "frac_all")
        ci_res, p_res = cluster_index(res, 300, rng)
        out[kind] = (ci_raw, p_raw, ci_res, p_res, autocorr([centred(d["frac_all"]) for d in ch], 1), autocorr(res, 1))
        print(kind, "idx_raw=%.2f p=%.3f | idx_after_genes=%.2f p=%.3f | r1_raw=%.2f r1_resid=%.2f" % out[kind])
    # calibration: pure-noise series should give p<0.05 in about 5% of replicates (allow up to 15% of 40)
    fp = 0
    for _ in range(40):
        noise = [[0.5 + rng.gauss(0, 0.1) for _ in range(80)] for _ in range(3)]
        fp += cluster_index(noise, 150, rng)[1] < 0.05
    print("false-positive rate on pure noise: %d/40" % fp)
    assert fp <= 6, "test is not calibrated"
    assert out["cluster_independent"][0] > 2 and out["cluster_independent"][3] < 0.01, "independent clusters must survive gene adjustment"
    assert out["cluster_from_genes"][0] > 2 and out["cluster_from_genes"][2] < out["cluster_from_genes"][0] / 2, \
        "clusters caused by gene density must shrink after adjustment"
    print("SELFTEST OK")

if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--module", default="q1"); ap.add_argument("--windows"); ap.add_argument("--genes")
    ap.add_argument("--out", default="te_atlas_step18_nc"); ap.add_argument("--perms", type=int, default=1000)
    ap.add_argument("--seed", type=int, default=1); ap.add_argument("--selftest", action="store_true")
    a = ap.parse_args()
    if a.selftest: selftest(); sys.exit(0)
    if a.module != "q1": sys.exit("only module q1 is implemented in this version")
    if not (a.windows and a.genes): sys.exit("need --windows and --genes")
    run_q1(load(a.windows, a.genes), a.out, a.perms, a.seed)
