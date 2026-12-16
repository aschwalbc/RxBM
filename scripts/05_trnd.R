#----------------------------------------------------------------#
#  RxBM:                                                         #
#  Script: 05_trnd.R                                             #
#  One-way sensitivity analysis                                  #
#  Code by Alvaro Schwalb (alvaro.schwalb@lshtm.ac.uk)           #
#----------------------------------------------------------------#

# Packages
suppressPackageStartupMessages({
  library(here)
  library(rio)
  library(tidyverse)
})

# Settings
options(scipen = 999)
options(digits = 3)
rm(list = ls())

# 0. Data and functions ======
source(here("scripts", "func", "00_tree.R"))

num <- 1000
bms <- c("BM.2.6", "BM..46", "BM.246")
sets <- c(cln = "Clinic", scr = "Screening")

# 1. One-way sensitivity analysis ======
# 1.1 Estimates and ranges
rxouts_names <- c("htt_rx6", "htt_rx4", "htt_rx2", "mtt_rx6", "mtt_rx4", "mtt_rx2", "ett_rx6", "ett_rx4", "ett_rx2")
rxouts_base <- import(here("data", "runs_rlps_base_fit.Rdata"), trust = TRUE)
params_base <- list(cln = c(list(prop_htt = 0.244, prop_mtt = 0.522, sens = 0.80, rxuptk = NULL, rxcomp = 0.90, rxuptk_6m = NULL, rxcomp_6m = NULL), as.list(rxouts_base)),
                    scr = c(list(prop_htt = 0.05, prop_mtt = 0.25, sens = 0.80, rxuptk = 0.65, rxcomp = 0.65, rxuptk_6m = 0.50, rxcomp_6m = 0.50), as.list(rxouts_base)))

trnd_range <- list(cln = list(sens = c(lo = 0.50, hi = 1.00),
                              rxuptk = c(lo = 0.95, hi = 1.00),
                              rxcomp = c(lo = 0.80, hi = 1.00),
                              prop_mtt = c(lo = 0.05, hi = 0.75)),
                   scr = list(sens = c(lo = 0.50, hi = 1.00),
                              rxuptk = c(lo = 0.50, hi = 0.80),
                              rxcomp = c(lo = 0.50, hi = 0.80),
                              prop_mtt = c(lo = 0.10, hi = 0.50)))
rm(rxouts_base)

run_tree <- function(bm, pt) {
  prob <- tree(bm = bm, num = num, prop_htt = pt$prop_htt, prop_mtt = pt$prop_mtt, prop_ett = NULL,
               sens = pt$sens, rxuptk = c("6m" = pt$rxuptk_6m, "4m" = pt$rxuptk, "2m" = pt$rxuptk), rxcomp = c("6m" = pt$rxcomp_6m, "4m" = pt$rxcomp, "2m" = pt$rxcomp), rxouts = unlist(pt[rxouts_names]))

  tibble(bm = bm,
         fails = prob %>% filter(to %in% c("fail", "nocomp", "nouptk")) %>% pull(val) %>% sum(),
         rlps = prob %>% filter(to == "fail") %>% pull(val) %>% sum())
}

# 1.2 Baseline and one-way parameter swings
trnd <- map_dfr(names(sets), function(set) {
  base <- map_dfr(bms, run_tree, pt = params_base[[set]]) %>%
    pivot_longer(c(fails, rlps), names_to = "metric", values_to = "val_base")

  map_dfr(bms, function(bm) {
    map_dfr(names(trnd_range[[set]]), function(param) {
      map_dfr(c("lo", "hi"), function(level) {
        pt <- params_base[[set]]
        pt[[param]] <- trnd_range[[set]][[param]][[level]]

        run_tree(bm, pt) %>%
          mutate(param = param, level = level)
      })
    })
  }) %>%
    # 1.3 Outcome comparison against baseline
    pivot_longer(c(fails, rlps), names_to = "metric", values_to = "val") %>%
    left_join(base, by = c("bm", "metric")) %>%
    mutate(set = set, vs_base = (val - val_base) / val_base, .before = 1)
})
export(trnd, here("data", "runs_trnd.Rdata"))

# 1.4 Tornado plots
param_names <- c(sens = "Biomarker performance", rxuptk = "Treatment uptake", rxcomp = "Treatment completion", prop_mtt = "MTT distribution")

param_labs <- imap(trnd_range, function(ranges, set) {
  imap_chr(ranges, function(rng, param) {
    base_val <- params_base[[set]][[param]] %||% 0.95 # rxuptk NULL -> tree() default
    sprintf("%s<br><span style='font-size:7pt'>Base: %s<br>Range: %s - %s</span>", param_names[[param]], scales::percent(base_val),
            scales::percent(rng[["lo"]]), scales::percent(rng[["hi"]]))
  }) %>%
    set_names(paste(set, names(ranges), sep = "_"))
}) %>%
  unname() %>%
  unlist() # Named by set_param

metric_labs <- c(fails = "unfavourable outcomes", rlps = "relapses")
metric_file <- c(fails = "unfav", rlps = "rlps")
rows <- list(fails = list(cln = c("rxuptk", "prop_mtt", "sens", "rxcomp"), scr = c("prop_mtt", "sens", "rxuptk", "rxcomp")), # Bottom to top
             rlps = list(cln = c("rxuptk", "rxcomp", "prop_mtt", "sens"), scr = c("sens", "prop_mtt", "rxuptk", "rxcomp")))

for (m in names(metric_labs)) {

  points_m <- trnd %>%
    filter(metric == m) %>%
    mutate(row = factor(paste(set, param, sep = "_"), levels = unlist(imap(rows[[m]], ~ paste(.y, .x, sep = "_")), use.names = FALSE)),
           set = factor(set, levels = names(sets), labels = sets),
           bm = factor(bm, levels = bms),
           level = factor(level, levels = c("lo", "hi"), labels = c("Low value", "High value")))

  png(here("plots", paste0("05_tornado_", metric_file[m], ".png")), width = 9, height = 6, units = "in", res = 500)
  print(ggplot() +
          facet_grid(set ~ bm, scales = "free_y") +
          geom_segment(data = points_m, aes(y = row, yend = row, x = 0, xend = vs_base, colour = level),
                       linewidth = 7) +
          geom_vline(xintercept = 0, linetype = "dashed", colour = "#333333") +
          scale_colour_manual(values = c(`Low value` = "#83C5BE", `High value` = "#E29578"), name = NULL) +
          scale_y_discrete(labels = param_labs) +
          scale_x_continuous(breaks = scales::breaks_pretty(), labels = scales::percent) +
          guides(colour = guide_legend(override.aes = list(linewidth = 4))) +
          labs(y = NULL, x = sprintf("Proportional change in %s vs. baseline parameters", metric_labs[[m]]),
               subtitle = "One-way sensitivity analysis") +
          theme_light() +
          theme(text = element_text(family = "Open Sans"), plot.subtitle = element_text(size = 10), axis.title.x = element_text(size = 10), axis.text.y = ggtext::element_markdown(hjust = 1),
                legend.position = "bottom", panel.spacing.x = unit(1.5, "lines"), plot.margin = margin(5.5, 14, 5.5, 5.5)))
  dev.off()
}
