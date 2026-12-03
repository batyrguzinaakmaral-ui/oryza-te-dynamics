#!/bin/bash
# Run on the HPC:  cd /xdisk/dcopetti/mdalam/rte && bash prepare_data_on_hpc.sh
# Collects the small input tables for the R scripts into ONE archive: repo_data_nc.tar.gz  (a few MB).
set -e
cd /xdisk/dcopetti/mdalam/rte
D=dual_students_te_oryza_nku/data
S=repo_data_stage; rm -rf $S; mkdir -p $S/data/{exchange_nc,inversions_nc_mg20,inversions_nc_mg40,superfamily_nc}
cp $D/te_atlas_step10_nc/breakpoints_subgenome.tsv           $S/data/exchange_nc/
cp $D/te_atlas_step10_nc/step6w/te_at_breakpoints_per_bp.tsv $S/data/exchange_nc/
for MG in 20 40; do
  cp $D/te_atlas_step6w_nc_mg$MG/te_at_breakpoints_per_bp.tsv  $S/data/inversions_nc_mg$MG/
  cp $D/te_atlas_step7_nc_mg$MG/breakpoints_with_events.tsv    $S/data/inversions_nc_mg$MG/
done
cp $D/te_atlas_step16_nc/superfamily_matrix.tsv $D/te_atlas_step16_nc/superfamily_by_leaf.tsv $S/data/superfamily_nc/
mkdir -p $S/data/tree_nc; cp $D/te_atlas_step8_nc/tree.nwk $S/data/tree_nc/
tar czf repo_data_nc.tar.gz -C $S data
rm -rf $S
ls -la repo_data_nc.tar.gz; tar tzf repo_data_nc.tar.gz
