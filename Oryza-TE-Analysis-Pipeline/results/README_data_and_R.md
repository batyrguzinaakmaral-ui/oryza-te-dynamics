# R figures for the Oryza TE project (ncomms2024 set)

## Repository layout
```
Oryza-TE-Analysis-Pipeline/
  R/            00_config.R  01_power_breakpoints.R  02_superfamily_by_subgenome.R  03_breakpoint_te_per_event.R  run_all.R
  data/         (from repo_data_nc.tar.gz)
  figures/      (written by the scripts)
```
Open the folder as an RStudio project (File > New Project > Existing Directory), so the working directory is the repo root.

## Input files (all small TSV tables produced on the HPC)
| Path in repo | HPC source | Made by |
|---|---|---|
| data/exchange_nc/breakpoints_subgenome.tsv | te_atlas_step10_nc/ | step10 |
| data/exchange_nc/te_at_breakpoints_per_bp.tsv | te_atlas_step10_nc/step6w/ | step6 (--use-weights) |
| data/inversions_nc_mg20/te_at_breakpoints_per_bp.tsv, breakpoints_with_events.tsv | te_atlas_step6w_nc_mg20/, te_atlas_step7_nc_mg20/ | step6, step7 |
| data/inversions_nc_mg40/...  (same two files) | te_atlas_step6w_nc_mg40/, te_atlas_step7_nc_mg40/ | step6, step7 |
| data/superfamily_nc/superfamily_matrix.tsv, superfamily_by_leaf.tsv | te_atlas_step16_nc/ | step16 |
| data/tree_nc/tree.nwk | te_atlas_step8_nc/ | step8 |

One command on the HPC builds the archive: `bash prepare_data_on_hpc.sh` -> `repo_data_nc.tar.gz`.
Download it, unpack into the repo root (`tar xzf repo_data_nc.tar.gz`, or unzip with 7-Zip on Windows).

## Figures
| Script | Output (figures/) | What it shows |
|---|---|---|
| 01_power_breakpoints.R | fig_power_breakpoints_nc | TE at breakpoints (exchange n=9, inversions n=22 and n=52), CI and minimum detectable effect |
| 02_superfamily_by_subgenome.R | fig_superfamily_stacked_nc, fig_superfamily_subgenome_diff_nc | TE family composition per subgenome; D-C and B-C differences within a species |
| 03_breakpoint_te_per_event.R | fig_exchange_breakpoints_obs_vs_null_nc | each exchange breakpoint vs its local control |
| 04_tree_superfamily.R | fig_tree_superfamily_nc | subgenome tree with TE load and family composition of each leaf |

Method of 01: per independent event, mean observed and mean control TE fraction over its breakpoints; ratio of sums over events; 10,000 bootstrap resamples of events (seed 1). Minimum detectable effect = exp((z0.95 + z0.80) * SD of log bootstrap ratios).
