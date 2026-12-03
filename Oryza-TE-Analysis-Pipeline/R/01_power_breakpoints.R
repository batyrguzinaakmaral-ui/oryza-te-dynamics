# 01_power_breakpoints.R
# TE content at rearrangement breakpoints (ncomms2024 set) with a power analysis.
# Figure: fig_power_breakpoints_nc.(png|pdf)
# Inputs (see data/README.md):
#   data/exchange_nc/breakpoints_subgenome.tsv            step10_nc
#   data/exchange_nc/te_at_breakpoints_per_bp.tsv         step10_nc/step6w
#   data/inversions_nc_mg20|mg40/te_at_breakpoints_per_bp.tsv      step6w_nc_mgXX
#   data/inversions_nc_mg20|mg40/breakpoints_with_events.tsv       step7_nc_mgXX
source("R/00_config.R")
set.seed(1)
B   <- 10000
Kz  <- qnorm(0.95) + qnorm(0.80)     # one-sided alpha = .05, power = 80%
cls <- c(all = "All TE", LTR = "LTR", DNA = "DNA", intact = "Intact")

# one row per independent event: mean obs and mean null over its breakpoints
per_event <- function(per, ev_tab, type_keep = NULL) {
  d <- per %>%
    mutate(bp_start = as.numeric(bp_start)) %>%
    inner_join(ev_tab %>% transmute(species = query, q_chr, bp_start = as.numeric(bp_start), event_id),
               by = c("species", "q_chr", "bp_start"))
  if (!is.null(type_keep)) d <- filter(d, type %in% type_keep)
  d
}

boot_ratio <- function(d, cl) {
  ev <- d %>%
    group_by(event_id) %>%
    summarise(o = mean(.data[[paste0("obs_", cl)]]),
              n = mean(.data[[paste0("local_null_", cl)]]), .groups = "drop")
  r0 <- sum(ev$o) / sum(ev$n)
  bs <- replicate(B, { i <- sample.int(nrow(ev), replace = TRUE); sum(ev$o[i]) / sum(ev$n[i]) })
  se <- sd(log(bs[bs > 0]))
  tibble(class = cl, n_events = nrow(ev), ratio = r0,
         lo = unname(quantile(bs, .025)), hi = unname(quantile(bs, .975)),
         mde_up = exp(Kz * se), mde_dn = exp(-Kz * se))
}

rd <- function(p) read_tsv(p, show_col_types = FALSE, progress = FALSE)

sets <- list(
  "Exchange (subgenome swaps)" = per_event(
    rd(file.path(data_dir, "exchange_nc/te_at_breakpoints_per_bp.tsv")),
    rd(file.path(data_dir, "exchange_nc/breakpoints_subgenome.tsv"))),
  "Inversions, min-genes 40" = per_event(
    rd(file.path(data_dir, "inversions_nc_mg40/te_at_breakpoints_per_bp.tsv")),
    rd(file.path(data_dir, "inversions_nc_mg40/breakpoints_with_events.tsv")), "inversion"),
  "Inversions, min-genes 20" = per_event(
    rd(file.path(data_dir, "inversions_nc_mg20/te_at_breakpoints_per_bp.tsv")),
    rd(file.path(data_dir, "inversions_nc_mg20/breakpoints_with_events.tsv")), "inversion"))

res <- bind_rows(lapply(names(sets), function(s)
  bind_rows(lapply(names(cls), function(cl) boot_ratio(sets[[s]], cl))) %>% mutate(set = s)))
res <- res %>%
  mutate(set = factor(set, levels = rev(names(sets))),
         class = factor(cls[class], levels = cls),
         lab = paste0(set, " (n=", n_events, ")"))
write_tsv(res, file.path(fig_dir, "power_breakpoints_nc.tsv"))
print(res %>% mutate(across(where(is.numeric), ~ round(.x, 2))), n = Inf)

pal <- c("Exchange (subgenome swaps)" = "#C44E52", "Inversions, min-genes 40" = "#4C72B0",
         "Inversions, min-genes 20" = "#55A868")

p <- ggplot(res, aes(y = set, colour = set, fill = set)) +
  geom_rect(aes(xmin = mde_dn, xmax = mde_up, ymin = as.numeric(set) - .4, ymax = as.numeric(set) + .4),
            alpha = .13, colour = NA) +
  geom_vline(xintercept = 1, linetype = "dashed") +
  geom_linerange(aes(xmin = lo, xmax = hi), linewidth = 1.2, orientation = "y") +
  geom_point(aes(x = ratio), size = 3) +
  facet_wrap(~ class, nrow = 1) +
  scale_colour_manual(values = pal, guide = "none") +
  scale_fill_manual(values = pal, guide = "none") +
  scale_y_discrete(labels = function(x) res$lab[match(x, res$set)]) +
  coord_cartesian(xlim = c(0.2, 1.7)) +
  labs(x = "observed / local control",  y = NULL,
       title = "TE content at rearrangement breakpoints (ncomms2024)",
       subtitle = "Point = ratio of means over independent events; line = 95% bootstrap CI; shaded = effect detectable with 80% power",
       caption = "Local control: interval of the same width resampled within ±3 Mb on the same chromosome. Each event counts once.") +
  theme_te()
save_fig(p, "fig_power_breakpoints_nc", 13, 4.4)
