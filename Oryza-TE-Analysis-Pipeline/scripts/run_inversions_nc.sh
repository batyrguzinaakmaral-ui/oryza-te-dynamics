#!/bin/bash
# Re-run steps 5-7 (inversion/translocation breakpoints and TE-at-breakpoint tests) on the ncomms2024 set.
# Run from /xdisk/dcopetti/mdalam/rte :   bash run_inversions_nc.sh
set -e
cd /xdisk/dcopetti/mdalam/rte
D=dual_students_te_oryza_nku/data
for MG in 20 40; do
  echo "=============== min-genes $MG ==============="
  python3 step5_synteny_blocks.py --step4-dir $D/te_atlas_step4_nc --outdir $D/te_atlas_step5_nc_mg$MG --min-genes $MG > $D/te_atlas_step5_nc_mg$MG.log
  python3 step7_cluster_breakpoints.py --breakpoints $D/te_atlas_step5_nc_mg$MG/breakpoints.tsv --outdir $D/te_atlas_step7_nc_mg$MG > $D/te_atlas_step7_nc_mg$MG.log
  # all events, weighted (each event counts once)
  python3 step6_te_at_breakpoints.py --breakpoints $D/te_atlas_step7_nc_mg$MG/breakpoints_with_events.tsv --lens $D/te_atlas_step4_nc/genome_seq_lengths.tsv --edta-dir edta --orthologs-dir $D/te_atlas_step4_nc --outdir $D/te_atlas_step6w_nc_mg$MG --use-weights --perms 5000 --local-mb 3.0 --seed 1 > $D/te_atlas_step6w_nc_mg$MG.log
  # same, without events seen in every species (reference artefacts)
  python3 step6_te_at_breakpoints.py --breakpoints $D/te_atlas_step7_nc_mg$MG/breakpoints_with_events.tsv --lens $D/te_atlas_step4_nc/genome_seq_lengths.tsv --edta-dir edta --orthologs-dir $D/te_atlas_step4_nc --outdir $D/te_atlas_step6wd_nc_mg$MG --use-weights --drop-class shared_all --perms 5000 --local-mb 3.0 --seed 1 > $D/te_atlas_step6wd_nc_mg$MG.log
done
echo; echo "######## SUMMARY ########"
for MG in 20 40; do
  echo "--- mg$MG: step5 summary"; sed -n '/=== summary ===/,/Positive control/p' $D/te_atlas_step5_nc_mg$MG.log | head -14
  echo "--- mg$MG: events"; cat $D/te_atlas_step7_nc_mg$MG/events_report.txt
  echo "--- mg$MG: step6 weighted"; sed -n '/POOLED/,/weighted:/p' $D/te_atlas_step6w_nc_mg$MG.log
  echo "--- mg$MG: step6 weighted, shared_all dropped"; sed -n '/POOLED/,/weighted:/p' $D/te_atlas_step6wd_nc_mg$MG.log
done
