# run_all.R  -- rebuilds every figure from the files in data/.  Open the RStudio project in the repo root, then:
#   source("R/run_all.R")
for (f in c("R/01_power_breakpoints.R", "R/02_superfamily_by_subgenome.R", "R/03_breakpoint_te_per_event.R", "R/04_tree_superfamily.R")) {
  message("== ", f); source(f, echo = FALSE)
}
