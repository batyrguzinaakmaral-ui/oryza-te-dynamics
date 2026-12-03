#!/usr/bin/env python3
"""
step10_subgenome_junctions.py

Turns the subgenome mosaic of step9 into a breakpoints table that step6 can test
(TE density at the junctions where a chromosome switches from one subgenome to another).

Input  : subgenome_segments.tsv (step9)
Output : breakpoints_subgenome.tsv with the columns step6 needs
         (query, q_chr, type, bp_start, bp_end, event_class, weight) plus extra info.

One record per junction between two consecutive runs on a chromosome:
    bp_start = end of the last gene of the left run
    bp_end   = start of the first gene of the right run     (the interval between the two genes)
Pseudo-replication: the same exchange is seen in related species (e.g. minuta and malampuzhaensis).
Records of the same genome group (BBCC / CCDD) with the same direction (left_label>right_label) and
run sizes within --tol (default 10%) are one EVENT; weight = 1 / records in the event.
The two junctions of a reciprocal pair (B>C on one chromosome, C>B on its homeolog) are different
breakpoints and stay separate events.

Usage:
    python3 step10_subgenome_junctions.py \
        --segments dual_students_te_oryza_nku/data/te_atlas_step9/subgenome_segments.tsv \
        --outdir dual_students_te_oryza_nku/data/te_atlas_step10
then
    python3 step6_te_at_breakpoints.py --breakpoints <outdir>/breakpoints_subgenome.tsv --use-weights \
        --lens <step4>/genome_seq_lengths.tsv --orthologs-dir <step4> --edta-dir edta --outdir <outdir>/step6
Stdlib only.
"""

import argparse
import csv
import os
from collections import defaultdict

GROUP = {"minuta": "BBCC", "malampuzhaensis": "BBCC", "punctata": "BBCC",
         "alta": "CCDD", "latifolia": "CCDD", "grandiglumis": "CCDD"}


def close(a, b, tol):
    return abs(a - b) <= tol * max(a, b)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--segments", required=True)
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--tol", type=float, default=0.10)
    args = ap.parse_args()
    os.makedirs(args.outdir, exist_ok=True)

    segs = defaultdict(list)
    with open(args.segments) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            segs[(r["species"], r["seq"])].append(
                (int(r["start"]), int(r["end"]), r["label"], int(r["n_genes"])))

    recs = []
    for (sp, seq), s in segs.items():
        s.sort()
        for a, b in zip(s, s[1:]):
            bs, be = a[1], b[0]
            if be <= bs:
                be = bs + 1000
            recs.append({"query": sp, "q_chr": seq, "type": "subgenome_exchange",
                         "bp_start": bs, "bp_end": be, "n_left": a[3], "n_right": b[3],
                         "left_label": a[2], "right_label": b[2], "group": GROUP.get(sp, "?")})

    parent = list(range(len(recs)))

    def find(i):
        while parent[i] != i:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i

    for i in range(len(recs)):
        for j in range(i + 1, len(recs)):
            a, b = recs[i], recs[j]
            if (a["group"] == b["group"] and a["left_label"] == b["left_label"]
                    and a["right_label"] == b["right_label"]
                    and close(a["n_left"], b["n_left"], args.tol)
                    and close(a["n_right"], b["n_right"], args.tol)):
                parent[find(i)] = find(j)
    clusters = defaultdict(list)
    for i in range(len(recs)):
        clusters[find(i)].append(i)

    n_sp_group = defaultdict(set)
    for r in recs:
        n_sp_group[r["group"]].add(r["query"])
    all_sp = {g: {sp for sp, gg in GROUP.items() if gg == g} for g in ("BBCC", "CCDD")}

    for k, idx in enumerate(sorted(clusters.values(), key=lambda x: (recs[x[0]]["group"], recs[x[0]]["q_chr"])), 1):
        sp = sorted({recs[i]["query"] for i in idx})
        grp = recs[idx[0]]["group"]
        cls = "shared_group" if len(sp) == len(all_sp.get(grp, sp)) else ("shared_subset" if len(sp) > 1 else "private")
        for i in idx:
            recs[i].update({"event_id": f"X{k:03d}", "event_class": cls,
                            "n_species_in_event": len(sp), "weight": round(1.0 / len(idx), 5)})

    cols = ["query", "q_chr", "type", "bp_start", "bp_end", "group", "left_label", "right_label",
            "n_left", "n_right", "event_id", "event_class", "n_species_in_event", "weight"]
    with open(os.path.join(args.outdir, "breakpoints_subgenome.tsv"), "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(cols)
        for r in sorted(recs, key=lambda r: (r["event_id"], r["query"], r["q_chr"])):
            w.writerow([r[c] for c in cols])

    events = defaultdict(list)
    for r in recs:
        events[r["event_id"]].append(r)
    lines = [f"junctions={len(recs)} events={len(events)}"]
    for eid, rs in sorted(events.items()):
        sp = "+".join(sorted({r['query'] for r in rs}))
        r0 = rs[0]
        lines.append(f"  {eid} {r0['group']} {r0['left_label']}>{r0['right_label']} "
                     f"genes {r0['n_left']}|{r0['n_right']}  records={len(rs)}  {sp}  [{r0['event_class']}]")
    rep = "\n".join(lines)
    open(os.path.join(args.outdir, "junction_events.txt"), "w").write(rep + "\n")
    print(rep)
    print(f"\nFiles in {args.outdir}: breakpoints_subgenome.tsv, junction_events.txt")


if __name__ == "__main__":
    main()
