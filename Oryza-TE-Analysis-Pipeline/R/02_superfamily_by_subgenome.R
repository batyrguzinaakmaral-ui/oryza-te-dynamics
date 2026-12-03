# 02_superfamily_by_subgenome.R
# TE family composition of every subgenome (step16_superfamily_by_subgenome.py).
# Figures: fig_superfamily_stacked_nc, fig_superfamily_subgenome_diff_nc
# Input: data/superfamily_nc/superfamily_matrix.tsv   (leaf, 12 family columns = % of the subgenome, total)
source("R/00_config.R")

m <- read_tsv(file.path(data_dir, "superfamily_nc/superfamily_matrix.tsv"), show_col_types = FALSE) %>%
  mutate(species = str_extract(leaf, "^[a-z]+"), sub = str_extract(leaf, "[BCD]$"))
long <- m %>%
  pivot_longer(all_of(fam_levels), names_to = "family", values_to = "pct") %>%
  mutate(family = factor(family, levels = fam_levels),
         species = factor(species, levels = sp_levels),
         leaf = factor(leaf, levels = unique(leaf[order(species, sub)])))

# (a) stacked bars: % of subgenome covered by each family
a <- ggplot(long, aes(leaf, pct, fill = family)) +
  geom_col(width = .8) +
  scale_fill_manual(values = col_fam) +
  labs(x = NULL, y = "% of subgenome covered", fill = "TE group",
       title = "TE family composition per subgenome (ncomms2024)") +
  theme_te() + theme(axis.text.x = element_text(angle = 45, hjust = 1))
save_fig(a, "fig_superfamily_stacked_nc", 11, 5)

# (b) within-species difference to the C subgenome: D - C (CCDD) and B - C (BBCC)
diff <- long %>%
  filter(species %in% c("punctata", "minuta", "malampuzhaensis", "alta", "grandiglumis", "latifolia")) %>%
  select(species, sub, family, pct) %>%
  pivot_wider(names_from = sub, values_from = pct) %>%
  mutate(other = ifelse(is.na(D), "B", "D"),
         d = ifelse(is.na(D), B - C, D - C),
         pair = ifelse(is.na(D), "B − C (BBCC)", "D − C (CCDD)"))
b <- ggplot(diff, aes(d, fct_rev(family))) +
  geom_vline(xintercept = 0, linetype = "dashed") +
  geom_point(aes(colour = other, shape = species), size = 3, stroke = 1) +
  scale_colour_manual(values = col_sub, name = "subgenome vs C") +
  scale_shape_manual(values = c(16, 17, 15, 3, 4, 8), name = "species") +
  facet_wrap(~ pair) +
  labs(x = "difference in % of subgenome covered (same species)", y = NULL,
       title = "Which TE groups differ between subgenomes of the same species",
       subtitle = "Positive: more in B/D than in C. Within-species comparison removes lineage effects.",
       caption = "Caution: MITE and Helitron calls differ between EDTA runs and should be read as hypotheses.") +
  theme_te()
save_fig(b, "fig_superfamily_subgenome_diff_nc", 10, 5.5)

print(diff %>% arrange(pair, family, species) %>% mutate(d = round(d, 2)) %>%
        select(species, family, d), n = 80)
