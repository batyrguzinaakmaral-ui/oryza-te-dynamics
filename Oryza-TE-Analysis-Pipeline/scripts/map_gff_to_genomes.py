#!/usr/bin/env python3
"""
map_gff_to_genomes.py -- which genome does each gene GFF belong to?
The files in gene_annotations_ncomms2024/ are named W-100_genome.fasta.gff3 (sample codes, not species).
Match: compare the sequence ids in each GFF with the sequence ids in every genome index (gfai/*.fai, gfa/*.fai).

Usage (from /xdisk/dcopetti/mdalam/rte):
    python3 map_gff_to_genomes.py --gff-dir gene_annotations_ncomms2024 --fai-dirs gfai gfa --out gff_to_genome.tsv
Output: gff, best_genome, shared_seqids, gff_seqids, genome_seqids, n_genes (mRNA/gene lines)
Stdlib only.
"""
import argparse, glob, os


def gff_ids(path, maxlines=400000):
    ids, n = set(), 0
    with open(path) as fh:
        for i, line in enumerate(fh):
            if line.startswith("#"):
                continue
            c = line.split("\t", 3)
            if len(c) > 2:
                ids.add(c[0])
                if c[2] == "gene":
                    n += 1
            if i > maxlines and n:
                break
    return ids, n


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--gff-dir", required=True)
    ap.add_argument("--fai-dirs", nargs="+", required=True)
    ap.add_argument("--out", default="gff_to_genome.tsv")
    a = ap.parse_args()
    fais = {}
    for d in a.fai_dirs:
        for p in glob.glob(os.path.join(d, "*.fai")):
            name = os.path.basename(p)
            for suf in (".fa.gz.fai", ".fa.fai", ".fai"):
                if name.endswith(suf):
                    name = name[: -len(suf)]
                    break
            fais[name] = {l.split("\t")[0] for l in open(p)}
    print(f"{len(fais)} genome indexes read")
    rows = []
    for g in sorted(glob.glob(os.path.join(a.gff_dir, "*.gff*"))):
        ids, n = gff_ids(g)
        best = max(fais.items(), key=lambda kv: len(kv[1] & ids), default=(None, set()))
        shared = len(best[1] & ids)
        rows.append([os.path.basename(g), best[0] if shared else "NO_MATCH", shared, len(ids), len(best[1]), n])
    with open(a.out, "w") as fh:
        fh.write("gff\tbest_genome\tshared_seqids\tgff_seqids\tgenome_seqids\tn_gene_lines\n")
        for r in rows:
            fh.write("\t".join(map(str, r)) + "\n")
    for r in rows:
        if "ncomms2024" in str(r[1]) or r[1] == "NO_MATCH" or any(k in str(r[1]) for k in ("rhizomatis", "eichingeri", "punctata", "officinalis", "minuta", "alta", "latifolia", "grandiglumis", "malampuzhaensis")):
            print("\t".join(map(str, r)))
    print(f"\nFull table: {a.out}")


if __name__ == "__main__":
    main()
