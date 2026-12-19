#!/usr/bin/env python3
"""Build the Oryza TE atlas SQLite database from pipeline result tables (stdlib only).

Usage:
  python3 build_atlas_db.py --results <dir holding te_atlas_step*_nc folders> --out atlas.sqlite
  (--results may be given more than once; every folder is searched)

Sources are the pipeline's own TSV outputs (steps 4-16). Nothing is recomputed here.
Tables te_family, te_copy and gene_annotation are created empty: they are filled on the
HPC from EDTA GFF3 / TElib.fa / gene GFF3 (data that must not leave the HPC if it is RiTE).
"""
import argparse, csv, glob, os, re, sqlite3, sys

def infer(vals):
    """INTEGER / REAL / TEXT from a column's values."""
    kind = "INTEGER"
    for v in vals:
        if v == "" or v is None:
            continue
        try:
            int(v); continue
        except ValueError:
            pass
        try:
            float(v); kind = "REAL" if kind == "INTEGER" else kind; continue
        except ValueError:
            return "TEXT"
    return kind

def clean(name):
    n = re.sub(r"\W+", "_", name.strip()).strip("_").lower()
    return n if n and not n[0].isdigit() else "c_" + n

def load(con, table, path, extra=None, append=False):
    with open(path, newline="") as fh:
        rd = csv.reader(fh, delimiter="\t")
        try:
            head = next(rd)
        except StopIteration:
            return 0
        rows = [r for r in rd if r and any(c.strip() for c in r)]
    cols = [clean(h) for h in head]
    rows = [(r + [""] * len(cols))[:len(cols)] for r in rows]
    extra = extra or {}
    cols = list(extra) + cols
    rows = [list(extra.values()) + r for r in rows]
    if not append:
        types = [infer([r[i] for r in rows]) for i in range(len(cols))]
        for i, k in enumerate(extra):
            types[i] = "TEXT"
        con.execute(f"DROP TABLE IF EXISTS {table}")
        con.execute(f"CREATE TABLE {table} (" + ",".join(f'"{c}" {t}' for c, t in zip(cols, types)) + ")")
    con.executemany(f"INSERT INTO {table} VALUES ({','.join('?' * len(cols))})",
                    [[(v if v != "" else None) for v in r] for r in rows])
    return len(rows)

def find(roots, rel):
    for r in roots:
        hits = glob.glob(os.path.join(r, rel))
        if hits:
            return sorted(hits)
    return []

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--results", action="append", required=True)
    ap.add_argument("--out", default="atlas.sqlite")
    a = ap.parse_args()
    if os.path.exists(a.out):
        os.remove(a.out)
    con = sqlite3.connect(a.out)
    log, created = [], set()

    def one(table, rel, extra_from=None):
        n = 0
        for p in find(a.results, rel):
            extra = extra_from(p) if extra_from else None
            n += load(con, table, p, extra, append=table in created)
            created.add(table)
        log.append((table, n))

    one("assemblies", "te_atlas_step4_nc/genome_assembly_summary.tsv")
    one("seq_lengths", "te_atlas_step4_nc/genome_seq_lengths.tsv")
    one("genome_te_totals", "te_atlas_step11_nc/genome_te_totals.tsv")
    one("te_windows_1mb", "te_atlas_step11_nc/te_density_windows.tsv")
    one("subgenome_segments", "te_atlas_step9_nc/subgenome_segments.tsv")
    one("chromosome_summary", "te_atlas_step9_nc/chromosome_summary.tsv")
    one("name_vs_label", "te_atlas_step15_nc/name_vs_label.tsv")
    one("busco_homeologs", "te_atlas_step8_nc/homeolog_assignment.tsv")
    one("busco_orthologs", "te_atlas_step4_nc/busco_orthologs_*_vs_officinalis.tsv",
        lambda p: {"species": re.search(r"orthologs_(.+)_vs_", os.path.basename(p)).group(1)})
    one("exchange_breakpoints", "te_atlas_step10_nc/breakpoints_subgenome.tsv")
    for mg in ("mg20", "mg40"):
        one("inversion_breakpoints", f"te_atlas_step7_nc_{mg}/breakpoints_with_events.tsv",
            lambda p, mg=mg: {"threshold": mg})
        one("inversion_events", f"te_atlas_step7_nc_{mg}/breakpoint_events.tsv",
            lambda p, mg=mg: {"threshold": mg})
    one("portraits_250kb", "te_atlas_step14_nc/portrait_*.tsv",
        lambda p: dict(zip(("species", "chrom"), re.match(r"portrait_([^_]+)_(.+)\.tsv", os.path.basename(p)).groups())))
    one("junction_te", "te_atlas_step14_nc/junction_context_*.tsv",
        lambda p: dict(zip(("species", "chrom"), re.match(r"junction_context_([^_]+)_(.+)\.tsv", os.path.basename(p)).groups())))
    one("subgenome_te_tests", "te_atlas_step12_nc/subgenome_te_tests.tsv")
    one("leaf_te_table", "te_atlas_step12_nc/leaf_te_table.tsv")
    one("superfamily_by_leaf", "te_atlas_step16_nc/superfamily_by_leaf.tsv")
    one("superfamily_matrix", "te_atlas_step16_nc/superfamily_matrix.tsv")

    # tables filled on the HPC (raw annotation layer) - schema fixed now so queries do not change later
    con.executescript("""
    CREATE TABLE IF NOT EXISTS te_family (family_id TEXT PRIMARY KEY, species TEXT, superfamily TEXT,
        wicker_code TEXT, consensus_len INTEGER, consensus_seq TEXT, has_ltr INTEGER, has_tsd INTEGER,
        tesorter_domains TEXT, rite_match_id TEXT, rite_identity REAL, rite_coverage REAL);
    CREATE TABLE IF NOT EXISTS te_copy (copy_id TEXT PRIMARY KEY, family_id TEXT, species TEXT, seq TEXT,
        start INTEGER, end INTEGER, strand TEXT, intact INTEGER, identity REAL, subgenome TEXT);
    CREATE TABLE IF NOT EXISTS gene_annotation (gene_id TEXT PRIMARY KEY, species TEXT, seq TEXT,
        start INTEGER, end INTEGER, strand TEXT, description TEXT, go_terms TEXT, source TEXT);
    CREATE TABLE IF NOT EXISTS data_status (layer TEXT PRIMARY KEY, status TEXT, note TEXT);
    DELETE FROM data_status;
    INSERT INTO data_status VALUES
      ('windows_1mb','filled','from step11'),
      ('subgenome_segments','filled','from step9'),
      ('busco_orthologs','filled','from step4, query genome vs O. officinalis'),
      ('exchange_and_inversion_breakpoints','filled','steps 5-7, 10'),
      ('te_family','empty','fill on HPC from EDTA TElib.fa + TEsorter'),
      ('te_copy','empty','fill on HPC from EDTA GFF3'),
      ('gene_annotation','empty','needs full gene GFF3 for the ncomms2024 assemblies (BUSCO genes only so far)');
    """)

    # indexes
    for stmt in [
        "CREATE INDEX IF NOT EXISTS ix_w ON te_windows_1mb(species, chrom, win_start)",
        "CREATE INDEX IF NOT EXISTS ix_o ON busco_orthologs(species, q_seq, q_start)",
        "CREATE INDEX IF NOT EXISTS ix_o_id ON busco_orthologs(busco_id)",
        "CREATE INDEX IF NOT EXISTS ix_s ON subgenome_segments(species, seq, start)",
        "CREATE INDEX IF NOT EXISTS ix_eb ON exchange_breakpoints(query, q_chr)",
    ]:
        try:
            con.execute(stmt)
        except sqlite3.OperationalError as e:
            print("index skipped:", e, file=sys.stderr)

    # views
    con.executescript("""
    DROP VIEW IF EXISTS v_gene_local_te;
    CREATE VIEW v_gene_local_te AS
    SELECT o.species, o.busco_id, o.q_seq AS chrom, o.q_start, o.q_end, o.q_status,
           o.ref_seq, o.ref_start, o.rel_orientation,
           (SELECT s.label FROM subgenome_segments s WHERE s.species=o.species AND s.seq=o.q_seq
              AND o.q_start BETWEEN s.start AND s.end LIMIT 1) AS subgenome,
           w.frac_all, w.frac_ltr, w.frac_dna, w.frac_intact, w.frac_old
    FROM busco_orthologs o
    LEFT JOIN te_windows_1mb w ON w.species=o.species AND w.chrom=o.q_seq
         AND o.q_start >= w.win_start AND o.q_start < w.win_end;
    DROP VIEW IF EXISTS v_breakpoint_overview;
    CREATE VIEW v_breakpoint_overview AS
    SELECT 'exchange' AS kind, query AS species, q_chr AS chrom, bp_start, bp_end, event_id, left_label||'>'||right_label AS detail
    FROM exchange_breakpoints;
    """)
    con.commit()
    for t, n in log:
        print(f"{t:24s} {n:8d} rows")
    for v in ("v_gene_local_te",):
        n = con.execute(f"SELECT COUNT(*), SUM(frac_all IS NOT NULL) FROM {v}").fetchone()
        print(f"{v}: {n[0]} genes, {n[1]} with a TE window")
    con.close()

if __name__ == "__main__":
    main()
