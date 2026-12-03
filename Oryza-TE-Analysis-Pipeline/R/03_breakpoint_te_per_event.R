# 03_breakpoint_te_per_event.R
# Every exchange breakpoint: observed TE fraction vs. its local control, by class.
# Figure: fig_exchange_breakpoints_obs_vs_null_nc
# Input: data/exchange_nc/te_at_breakpoints_per_bp.tsv
source("R/00_config.R")
per <- read_tsv(file.path(data_dir, "exchange_nc/te_at_breakpoints_per_bp.tsv"), show_col_types = FALSE)
long <- per %>%
  pivot_longer(c(starts_with("obs_"), starts_with("local_null_")),
               names_to = c(".value", "class"),
               names_pattern = "(obs|local_null)_(.*)") %>%
  mutate(class = factor(recode(class, all = "All TE", LTR = "LTR", DNA = "DNA", intact = "Intact"),
                        levels = c("All TE", "LTR", "DNA", "Intact")),
         group = ifelse(species %in% c("minuta", "malampuzhaensis"), "BBCC", "CCDD"))
p <- ggplot(long, aes(local_null, obs, colour = group)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed") +
  geom_point(size = 2.6, alpha = .85) +
  facet_wrap(~ class, scales = "free") +
  scale_colour_manual(values = c(BBCC = "#C44E52", CCDD = "#55A868"), name = NULL) +
  labs(x = "mean TE fraction of the local control (±3 Mb)", y = "TE fraction in the breakpoint interval",
       title = "Subgenome-exchange breakpoints vs. their genomic neighbourhood",
       subtitle = "Dashed line: no difference. The BBCC points (both species share the two events) are LTR-rich.") +
  theme_te()
save_fig(p, "fig_exchange_breakpoints_obs_vs_null_nc", 9, 7)
