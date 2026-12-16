#!/usr/bin/env python3
"""make_all_figures.py -- build the atlas database, the power table and ALL figures from the HPC results bundle.
Usage (laptop; needs python3 with numpy pandas scipy matplotlib):
    python3 make_all_figures.py results_bundle_XXXX.tar.gz   [OUT_FOLDER]
    python3 make_all_figures.py path/to/unpacked_results_folder [OUT_FOLDER]
The folder must contain te_atlas_step*_nc folders (the bundle made by run_all_hpc.sh).
build_atlas_db.py (atlas_db/) is looked for next to this folder or in ../atlas_db ; if it is absent the sqlite-based figures (F4, F6) are skipped."""
import os, sys, subprocess, tarfile, time
HERE = os.path.dirname(os.path.abspath(__file__))
src = sys.argv[1] if len(sys.argv) > 1 else sys.exit(__doc__)
out = os.path.abspath(sys.argv[2] if len(sys.argv) > 2 else "figures_" + time.strftime("%Y%m%d_%H%M"))
os.makedirs(out, exist_ok=True)
if os.path.isfile(src) and src.endswith((".tar.gz", ".tgz")):
    res = os.path.join(out, "_results"); os.makedirs(res, exist_ok=True)
    with tarfile.open(src) as t: t.extractall(res)
else:
    res = os.path.abspath(src)
res = os.path.abspath(res)
figs = os.path.join(out, "figures"); os.makedirs(figs, exist_ok=True)
log = []
def run(name, *cmd):
    r = subprocess.run(cmd, cwd=HERE, capture_output=True, text=True)
    ok = r.returncode == 0
    log.append((name, "OK" if ok else "FAILED", "" if ok else (r.stderr.strip().splitlines() or [""])[-1][:200]))
    print(("OK    " if ok else "FAILED"), name, "" if ok else log[-1][2])
    return ok

# 1. sqlite atlas (used by F4, F6 and for the AI-assistant project)
db = os.path.join(res, "atlas_snapshot.sqlite")
builder = next((p for p in (os.path.join(HERE, "build_atlas_db.py"), os.path.join(HERE, "..", "atlas_db", "build_atlas_db.py")) if os.path.isfile(p)), None)
if not os.path.isfile(db) and builder:
    run("atlas_db", sys.executable, builder, "--results", res, "--out", db)
elif not builder and not os.path.isfile(db):
    print("build_atlas_db.py not found: F4 and F6 will fail")

py = sys.executable
run("power_breakpoints", py, "power_breakpoints.py", res, figs)
for s in ("fig_F1_superfamily_delta", "fig_F2_superfamily_heatmap", "fig_F3_subgenome_composition",
          "fig_F4_homoeolog_exchange_matrix", "fig_F5_breakpoint_forest", "fig_F6_records_vs_events",
          "fig_F7_size_vs_te", "fig_F8_density_tracks", "fig_F9_chr1_synteny"):
    run(s, py, s + ".py", res, figs)
if os.path.isdir(os.path.join(res, "te_atlas_step18_nc")):
    run("fig_F11_te_clustering", py, "fig_F11_te_clustering.py", os.path.join(res, "te_atlas_step18_nc"), figs)
else:
    log.append(("fig_F11_te_clustering", "SKIPPED", "no te_atlas_step18_nc in the bundle"))
with open(os.path.join(out, "build_log.tsv"), "w") as f:
    f.write("step\tstatus\tnote\n" + "\n".join("\t".join(x) for x in log) + "\n")
print("\nfigures:", figs, "\nlog:", os.path.join(out, "build_log.tsv"))
