# plot7_synteny_dotplot.R
# Macro-synteny dot plots: O. officinalis (CC reference, x) vs each of the five
# allotetraploids (y), one dot per BUSCO ortholog, coloured by relative gene
# strand. Query chromosomes are ordered by their reference partner, so the two
# homeologous subgenomes appear as two stacked diagonals per reference chromosome.
#   * a diagonal segment running the other way / colour flip  -> inversion
#   * dots jumping to a different reference column            -> translocation
# Plus a chromosome-pairing heatmap (query chr x reference chr) that shows
# translocations at a glance.
#
# NOT TESTED IN THE SANDBOX (no R there) -- the logic mirrors step5, which was
# tested. If it errors, paste the message back.
#
# Put these files in ONE folder (setwd() to it):
#   from step4: busco_orthologs_*_vs_officinalis.tsv, genome_seq_lengths.tsv
#   from step5: chromosome_partners.tsv, breakpoints.tsv

library(tidyverse)
try(Sys.setlocale("LC_ALL", "en_US.UTF-8"), silent = TRUE)

min_chr <- 10e6   # same chromosome-scale cutoff as step5 (--min-chr-mb 10)

# ---- 1) sequence lengths, chromosome tables ---------------------------------
lens <- read_tsv("genome_seq_lengths.tsv", col_types = cols(.default = "c")) %>%
  mutate(length = as.numeric(length))

ref_chr <- lens %>%
  filter(str_detect(genome, "_Oryza_officinalis_"), length >= min_chr) %>%
  arrange(desc(length)) %>%
  mutate(ref_idx = row_number(),
         ref_label = paste0("R", ref_idx),
         ref_off = cumsum(lag(length, default = 0)))

partners <- read_tsv("chromosome_partners.tsv", col_types = cols(.default = "c")) %>%
  select(query, seqid = q_chr, ref_partner, purity) %>%
  mutate(purity = as.numeric(purity))

q_chr <- lens %>%
  filter(!str_detect(genome, "_Oryza_officinalis_"), length >= min_chr) %>%
  mutate(query = str_match(genome, "_Oryza_(.+)_[A-Z]+$")[, 2]) %>%
  left_join(partners, by = c("query", "seqid")) %>%
  left_join(select(ref_chr, ref_partner = seqid, ref_idx), by = "ref_partner") %>%
  arrange(query, ref_idx, desc(length)) %>%
  group_by(query) %>%
  mutate(q_off = cumsum(lag(length, default = 0)),
         q_label = paste0("Q", row_number())) %>%
  ungroup()

# keep the name <-> label mapping so figures can be traced back to sequences
write_tsv(select(ref_chr, seqid, ref_label, length), "chromosome_labels_reference.tsv")
write_tsv(select(q_chr, query, seqid, q_label, ref_partner, purity, length),
          "chromosome_labels_query.tsv")

# ---- 2) orthologs -> plotting coordinates -----------------------------------
read_one <- function(f) {
  q <- str_match(f, "busco_orthologs_(.+)_vs_officinalis")[, 2]
  read_tsv(f, col_types = cols(.default = "c")) %>%
    mutate(query = q,
           across(c(ref_start, ref_end, q_start, q_end), as.numeric))
}
orth <- map_dfr(list.files(pattern = "^busco_orthologs_.*_vs_officinalis\\.tsv$"), read_one)
stopifnot(nrow(orth) > 0)

pts <- orth %>%
  inner_join(select(ref_chr, ref_seq = seqid, ref_off, ref_label), by = "ref_seq") %>%
  inner_join(select(q_chr, query, q_seq = seqid, q_off, q_label), by = c("query", "q_seq")) %>%
  mutate(x = (ref_off + (ref_start + ref_end) / 2) / 1e6,
         y = (q_off + (q_start + q_end) / 2) / 1e6)

cat("Orthologs plotted per species:\n")
print(count(pts, query))

ref_bounds <- (ref_chr$ref_off + ref_chr$length) / 1e6
q_bounds <- q_chr %>% transmute(query, yb = (q_off + length) / 1e6)

# ---- 3) dot plot --------------------------------------------------------------
p_dot <- ggplot(pts, aes(x, y, colour = rel_orientation)) +
  geom_vline(xintercept = ref_bounds, linewidth = 0.15, colour = "grey75") +
  geom_hline(data = q_bounds, aes(yintercept = yb), linewidth = 0.15, colour = "grey75") +
  geom_point(size = 0.3, alpha = 0.7) +
  scale_colour_manual(values = c("+" = "#2166AC", "-" = "#B2182B"),
                      name = "Gene strand\nvs. officinalis") +
  guides(colour = guide_legend(override.aes = list(size = 3, alpha = 1))) +
  facet_wrap(~ query, scales = "free_y", ncol = 3) +
  labs(title = "BUSCO macro-synteny: allotetraploids vs. O. officinalis (CC)",
       subtitle = "Query chromosomes ordered by reference partner; two stacked diagonals = two subgenomes",
       x = "O. officinalis position, Mb (chromosomes R1-R12, longest first)",
       y = "Query position, Mb") +
  theme_minimal(base_size = 11) +
  theme(plot.title = element_text(face = "bold"),
        strip.text = element_text(face = "italic", size = 11),
        panel.grid = element_blank())

ggsave("plot7_synteny_dotplot.png", p_dot, width = 14, height = 9, dpi = 300)

# ---- 4) pairing heatmap: where do translocations show up? -----------------------
mat <- pts %>%
  count(query, q_label, ref_label) %>%
  group_by(query, q_label) %>% mutate(frac = n / sum(n)) %>% ungroup() %>%
  mutate(ref_label = factor(ref_label, levels = ref_chr$ref_label),
         q_label = factor(q_label, levels = rev(paste0("Q", 1:40))))

p_mat <- ggplot(mat, aes(ref_label, q_label, fill = frac)) +
  geom_tile(colour = "white", linewidth = 0.2) +
  scale_fill_viridis_c(option = "magma", direction = -1, limits = c(0, 1),
                       name = "Share of the query\nchromosome's orthologs") +
  facet_wrap(~ query, scales = "free_y", ncol = 3) +
  labs(title = "Which reference chromosome does each query chromosome come from?",
       subtitle = "Expect two query chromosomes per reference column; a second tile in a row = translocation",
       x = "O. officinalis chromosome", y = "Query chromosome") +
  theme_minimal(base_size = 10) +
  theme(plot.title = element_text(face = "bold"),
        strip.text = element_text(face = "italic", size = 11),
        axis.text.x = element_text(angle = 90, vjust = 0.5))

ggsave("plot7b_chromosome_pairing.png", p_mat, width = 14, height = 9, dpi = 300)

# ---- 5) breakpoint summary --------------------------------------------------------
bp <- read_tsv("breakpoints.tsv", col_types = cols(.default = "c")) %>%
  mutate(bp_width = as.numeric(bp_width))
cat("\nBreakpoints per species and type:\n")
print(count(bp, query, type))
cat("\nMedian breakpoint interval width (bp) -- the real positional resolution:",
    median(bp$bp_width, na.rm = TRUE), "\n")
cat("Saved: plot7_synteny_dotplot.png, plot7b_chromosome_pairing.png,",
    "chromosome_labels_reference.tsv, chromosome_labels_query.tsv\n")
