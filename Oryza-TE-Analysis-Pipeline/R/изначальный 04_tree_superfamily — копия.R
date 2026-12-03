# 04_tree_superfamily.R
# Subgenome tree (step8, aa k-mer distance on BUSCO homeologs) with the TE family composition of every leaf.
# Figure: fig_tree_superfamily_nc   (answers Michael's question 2: TE types per level + subgenomes on the tree)
# Inputs: data/tree_nc/tree.nwk            (step8_nc/tree.nwk)
#         data/superfamily_nc/superfamily_matrix.tsv   (step16_nc)
source("R/00_config.R")
if (!requireNamespace("ape", quietly = TRUE)) install.packages("ape")
suppressPackageStartupMessages(library(ape))

m <- read_tsv(file.path(data_dir, "superfamily_nc/superfamily_matrix.tsv"), show_col_types = FALSE)
long <- m %>%
  pivot_longer(all_of(fam_levels), names_to = "family", values_to = "cov") %>%
  mutate(family = factor(family, levels = fam_levels)) %>%
  group_by(leaf) %>% mutate(comp = 100 * cov / sum(cov)) %>% ungroup()

# ---- tree: keep leaves that have TE data (drops the extra diploid O. punctata BB leaf), ladderize
tr <- read.tree(file.path(data_dir, "tree_nc/tree.nwk"))
tr <- drop.tip(tr, setdiff(tr$tip.label, m$leaf))
tr <- reorder(ladderize(tr), "cladewise")
n    <- Ntip(tr)
edge <- tr$edge
tip_order <- tr$tip.label[edge[edge[, 2] <= n, 2]]

# ---- tree coordinates computed by hand (no ggtree needed): x = distance from root, y = row
x <- node.depth.edgelength(tr)
y <- numeric(n + tr$Nnode)
y[edge[edge[, 2] <= n, 2]] <- seq_len(n)
kids <- split(edge[, 2], edge[, 1])
for (p in rev(unique(edge[, 1]))) y[p] <- mean(y[kids[[as.character(p)]]])
seg_h <- tibble(x0 = x[edge[, 1]], x1 = x[edge[, 2]], y = y[edge[, 2]])
seg_v <- tibble(p = as.integer(names(kids)),
                y0 = vapply(kids, function(k) min(y[k]), numeric(1)),
                y1 = vapply(kids, function(k) max(y[k]), numeric(1))) %>%
  mutate(x = x[p])

ylim_rev <- scale_y_reverse(limits = c(n + .6, .4), expand = c(0, 0))
p_tree <- ggplot() +
  geom_segment(data = seg_h, aes(x = x0, xend = x1, y = y, yend = y), linewidth = .6) +
  geom_segment(data = seg_v, aes(x = x, xend = x, y = y0, yend = y1), linewidth = .6) +
  ylim_rev + labs(x = "distance", y = NULL, title = "Subgenome tree") +
  theme_te() + theme(axis.text.y = element_blank(), panel.grid = element_blank())

# ---- leaf labels with a subgenome colour tile
lab <- tibble(leaf = tip_order, ypos = seq_len(n)) %>%
  mutate(sub = str_extract(leaf, "[BCD]$"), name = str_replace(leaf, "_[BCD]$", ""))
p_lab <- ggplot(lab) +
  geom_tile(aes(x = 0, y = ypos, fill = sub), width = .35, height = .8) +
  geom_text(aes(x = .3, y = ypos, label = name), hjust = 0, size = 3.4, fontface = "italic") +
  scale_fill_manual(values = col_sub, name = "subgenome") +
  scale_x_continuous(limits = c(-.25, 2.2), expand = c(0, 0)) + ylim_rev +
  theme_void() + theme(legend.position = "none")

# ---- bars: coverage (% of subgenome) and composition (% of the TE fraction)
bars <- long %>% mutate(ypos = match(leaf, tip_order))
bar_panel <- function(col, ttl, xlab) {
  ggplot(bars, aes(x = .data[[col]], y = ypos, fill = family)) +
    geom_col(width = .78, orientation = "y") +
    scale_fill_manual(values = col_fam, name = "TE group") + ylim_rev +
    labs(x = xlab, y = NULL, title = ttl) + theme_te() +
    theme(axis.text.y = element_blank(), panel.grid.major.y = element_blank())
}
p_cov  <- bar_panel("cov",  "TE load",        "% of subgenome covered")
p_comp <- bar_panel("comp", "TE composition", "% of the TE fraction")

fig <- (p_tree | p_lab | p_cov | p_comp) +
  plot_layout(widths = c(1.1, .9, 2.4, 2.4), guides = "collect") &
  theme(legend.position = "bottom")
fig <- fig + plot_annotation(
  caption = "Tree: step8 (BUSCO amino-acid k-mer distance). Tile colour: subgenome (B red, C blue, D green). EDTA calls, union of intervals per TE group.")
save_fig(fig, "fig_tree_superfamily_nc", 13, 6)
