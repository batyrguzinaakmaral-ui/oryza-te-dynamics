#!/bin/bash
# run_all_hpc.sh -- rebuild EVERYTHING from the current HPC data, into a NEW folder (nothing existing is overwritten or deleted).
#
# Where:   on the HPC, from /xdisk/dcopetti/mdalam/rte        (shell, not gatekeeper: type `shell` first)
# How:     bash run_all_hpc.sh            real run
#          DRY=1 bash run_all_hpc.sh      only print what would run
#          STAMP=20261212 bash run_all_hpc.sh   fixed name of the output folder
# Needs:   the pipeline scripts (step5..step16) and step18_*.py in ONE folder (set SCRIPTS=... if not found automatically),
#          te_atlas_step4_nc (orthologs + genome_seq_lengths.tsv, made once by steps 1-4), cm/ (BUSCO tables), edta/ (EDTA GFF3).
# Result:  $D/rebuild_$STAMP/te_atlas_step*_nc ... , logs in $D/rebuild_$STAMP/logs, and ONE small archive
#          $D/rebuild_$STAMP/results_bundle_$STAMP.tar.gz  -> download this file (no RiTE data in it) and run make_all_figures.py on your laptop.
# One failing step does not stop the others; the final summary lists OK / FAILED / SKIPPED.
set -uo pipefail
ROOT=${ROOT:-/xdisk/dcopetti/mdalam/rte}
cd "$ROOT" || { echo "cannot cd to $ROOT"; exit 1; }
D=dual_students_te_oryza_nku/data
STAMP=${STAMP:-$(date +%Y%m%d_%H%M)}
DRY=${DRY:-0}
OUT=$D/rebuild_$STAMP
L=$D/te_atlas_step4_nc/genome_seq_lengths.tsv

# ---- find the scripts ----
SCRIPTS=${SCRIPTS:-}
if [ -z "$SCRIPTS" ]; then
  for c in Oryza-TE-Analysis-Pipeline/scripts $D . ; do
    if [ -f "$c/step8_busco_phylogeny.py" ]; then SCRIPTS=$c; break; fi
  done
fi
[ -n "$SCRIPTS" ] || { echo "step scripts not found; set SCRIPTS=/path/to/folder"; exit 1; }
S18=${S18:-$SCRIPTS}; [ -f "$S18/step18_te_distribution.py" ] || S18=.
echo "scripts: $SCRIPTS   step18: $S18   output: $OUT   dry-run: $DRY"

if [ "$DRY" != "1" ]; then
  [ -e "$OUT" ] && { echo "$OUT already exists; choose another STAMP"; exit 1; }
  mkdir -p "$OUT/logs"
fi
OK=(); FAIL=(); SKIP=()
run () {   # run NAME CMD...   (stdout+stderr -> logs/NAME.log)
  local name=$1; shift
  if [ "$DRY" = "1" ]; then echo "[dry] $name: $*"; return; fi
  echo ">>> $name"; local t0=$(date +%s)
  if "$@" > "$OUT/logs/$name.log" 2>&1; then OK+=("$name ($(( $(date +%s)-t0 ))s)"); else FAIL+=("$name  -> see $OUT/logs/$name.log"); tail -3 "$OUT/logs/$name.log"; fi
}
need () { [ -e "$1" ] || { echo "MISSING input: $1"; return 1; }; }

# ---- 0. preflight (read-only) ----
echo "== preflight =="
for p in "$D/te_atlas_step4_nc" "$L" cm edta; do need "$p" || SKIP+=("preflight: $p missing"); done
echo "ncomms2024 EDTA annotations found: $(find edta -name '*ncomms2024*TEanno.gff3' 2>/dev/null | wc -l) (expected 9)"
echo "BUSCO tables in cm/: $(ls cm 2>/dev/null | grep -c poales_odb12)"
echo "orthologs: $(ls $D/te_atlas_step4_nc/busco_orthologs_*_vs_officinalis.tsv 2>/dev/null | wc -l) (expected 8)"
[ "$DRY" = "1" ] || { date; hostname; python3 --version; } > "$OUT/logs/00_environment.txt" 2>&1

# ---- 1. steps 8-12, 15, 16 (subgenome labels, segments, junctions, TE windows, tests, superfamilies) ----
run s08 python3 $SCRIPTS/step8_busco_phylogeny.py --cm-dir cm --outdir $OUT/te_atlas_step8_nc --taxa nc
run s09 python3 $SCRIPTS/step9_subgenome_mosaic.py --assign $OUT/te_atlas_step8_nc/homeolog_assignment.tsv --outdir $OUT/te_atlas_step9_nc
run s10 python3 $SCRIPTS/step10_subgenome_junctions.py --segments $OUT/te_atlas_step9_nc/subgenome_segments.tsv --outdir $OUT/te_atlas_step10_nc
run s11 python3 $SCRIPTS/step11_te_density_tracks.py --lens $L --edta-dir edta --outdir $OUT/te_atlas_step11_nc
run s12 python3 $SCRIPTS/step12_subgenome_te.py --windows $OUT/te_atlas_step11_nc/te_density_windows.tsv --segments $OUT/te_atlas_step9_nc/subgenome_segments.tsv --outdir $OUT/te_atlas_step12_nc
run s15 python3 $SCRIPTS/step15_name_vs_label.py --assign $OUT/te_atlas_step8_nc/homeolog_assignment.tsv --outdir $OUT/te_atlas_step15_nc
run s16 python3 $SCRIPTS/step16_superfamily_by_subgenome.py --segments $OUT/te_atlas_step9_nc/subgenome_segments.tsv --lens $L --edta-dir edta --outdir $OUT/te_atlas_step16_nc

# ---- 2. breakpoints: exchanges (step10 -> step6), inversions/translocations at two stringencies (steps 5-7-6) ----
run s06_exchange python3 $SCRIPTS/step6_te_at_breakpoints.py --breakpoints $OUT/te_atlas_step10_nc/breakpoints_subgenome.tsv --lens $L --edta-dir edta --outdir $OUT/te_atlas_step10_nc/step6w --use-weights --perms 5000 --local-mb 3.0 --seed 1
for MG in 20 40; do
  run s05_mg$MG python3 $SCRIPTS/step5_synteny_blocks.py --step4-dir $D/te_atlas_step4_nc --outdir $OUT/te_atlas_step5_nc_mg$MG --min-genes $MG
  run s07_mg$MG python3 $SCRIPTS/step7_cluster_breakpoints.py --breakpoints $OUT/te_atlas_step5_nc_mg$MG/breakpoints.tsv --outdir $OUT/te_atlas_step7_nc_mg$MG
  run s06_mg$MG python3 $SCRIPTS/step6_te_at_breakpoints.py --breakpoints $OUT/te_atlas_step7_nc_mg$MG/breakpoints_with_events.tsv --lens $L --edta-dir edta --orthologs-dir $D/te_atlas_step4_nc --outdir $OUT/te_atlas_step6w_nc_mg$MG --use-weights --perms 5000 --local-mb 3.0 --seed 1
done

# ---- 3. step18: distribution (q1) and gene neighbourhood (q3) ----
run s18_q1 python3 $S18/step18_te_distribution.py --module q1 --windows $OUT/te_atlas_step11_nc/te_density_windows.tsv --genes $OUT/te_atlas_step8_nc/homeolog_assignment.tsv --out $OUT/te_atlas_step18_nc --perms 1000
GFFARGS=()
for sp in officinalis rhizomatis eichingeri minuta malampuzhaensis punctata alta latifolia grandiglumis; do
  g=$(find edta -name "*ncomms2024_Oryza_${sp}_*TEanno.gff3" 2>/dev/null | head -1)
  if [ -n "$g" ]; then GFFARGS+=(--gff "$sp=$g"); else SKIP+=("q3: no GFF3 for $sp"); fi
done
if [ ${#GFFARGS[@]} -gt 0 ]; then
  run s18_q3 python3 $S18/step18_gene_vicinity.py "${GFFARGS[@]}" --genes $OUT/te_atlas_step8_nc/homeolog_assignment.tsv --out $OUT/te_atlas_step18_nc
fi

# ---- 4. optional per-chromosome views (uncomment; the chromosome ids differ per assembly) ----
# run s14_alta_C1 python3 $SCRIPTS/step14_chromosome_portrait.py --species alta --chrom C1 --orthologs-dir $D/te_atlas_step4_nc --segments $OUT/te_atlas_step9_nc/subgenome_segments.tsv --lens $L --edta-dir edta --outdir $OUT/te_atlas_step14_nc

# ---- 5. bundle: only small tables (no sequences, no RiTE) ----
if [ "$DRY" = "1" ]; then echo "[dry] bundle"; exit 0; fi
B=$OUT/bundle_tmp; mkdir -p $B
for d in te_atlas_step8_nc te_atlas_step9_nc te_atlas_step10_nc te_atlas_step11_nc te_atlas_step12_nc te_atlas_step15_nc te_atlas_step16_nc \
         te_atlas_step5_nc_mg20 te_atlas_step5_nc_mg40 te_atlas_step7_nc_mg20 te_atlas_step7_nc_mg40 \
         te_atlas_step6w_nc_mg20 te_atlas_step6w_nc_mg40 te_atlas_step18_nc; do
  [ -d $OUT/$d ] && cp -r $OUT/$d $B/
done
mkdir -p $B/te_atlas_step4_nc; cp $D/te_atlas_step4_nc/*.tsv $B/te_atlas_step4_nc/ 2>/dev/null
cp $OUT/te_atlas_step10_nc/step6w/te_at_breakpoints_per_bp.tsv $B/exchange_step6w_per_bp_nc.tsv 2>/dev/null
cp -r $OUT/logs $B/logs
tar czf $OUT/results_bundle_$STAMP.tar.gz -C $B .
ls -la $OUT/results_bundle_$STAMP.tar.gz

echo; echo "################ SUMMARY ################"
echo "OK:      ${#OK[@]}";   printf '   %s\n' "${OK[@]:-}"
echo "FAILED:  ${#FAIL[@]}"; printf '   %s\n' "${FAIL[@]:-}"
echo "SKIPPED: ${#SKIP[@]}"; printf '   %s\n' "${SKIP[@]:-}"
echo "download: $ROOT/$OUT/results_bundle_$STAMP.tar.gz"
