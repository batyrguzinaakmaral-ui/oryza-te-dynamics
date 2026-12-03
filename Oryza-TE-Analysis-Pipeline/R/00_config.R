# 00_config.R  -- shared settings. Every script starts with source("R/00_config.R")
# Run from the repository root (the folder that contains R/, data/, figures/).
pkgs <- c("readr", "dplyr", "tidyr", "ggplot2", "stringr", "forcats", "patchwork")
miss <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
if (length(miss)) install.packages(miss)
suppressPackageStartupMessages(lapply(pkgs, library, character.only = TRUE))

data_dir <- "data"
fig_dir  <- "figures"
dir.create(fig_dir, showWarnings = FALSE)

# subgenome colours (same as the Python figures)
col_sub <- c(B = "#C44E52", C = "#4C72B0", D = "#55A868")

# TE family groups, same order and definition as step14/step16 (group_of)
fam_levels <- c("Gypsy", "Copia", "LTR_other", "CACTA", "Mutator", "hAT", "PIF",
                "Tc1", "Helitron", "MITE", "nonLTR", "other")
col_fam <- c(Gypsy = "#8C510A", Copia = "#BF812D", LTR_other = "#DFC27D",
             CACTA = "#01665E", Mutator = "#35978F", hAT = "#80CDC1", PIF = "#C7EAE5",
             Tc1 = "#5E4FA2", Helitron = "#D6604D", MITE = "#F4A582",
             nonLTR = "#878787", other = "#BABABA")

# species order: diploid C, BBCC, CCDD
sp_levels <- c("officinalis", "rhizomatis", "eichingeri",
               "punctata", "minuta", "malampuzhaensis",
               "alta", "grandiglumis", "latifolia")

theme_te <- function(base = 11) {
  theme_minimal(base_size = base) +
    theme(panel.grid.minor = element_blank(),
          plot.title = element_text(face = "bold"),
          strip.text = element_text(face = "bold"))
}

save_fig <- function(p, name, w, h) {
  ggsave(file.path(fig_dir, paste0(name, ".png")), p, width = w, height = h, dpi = 300, bg = "white")
  ggsave(file.path(fig_dir, paste0(name, ".pdf")), p, width = w, height = h, bg = "white")
}
