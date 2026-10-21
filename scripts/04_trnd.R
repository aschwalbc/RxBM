#----------------------------------------------------------------#
#  RxBM:                                                         #
#  Script: 04_trnd.R                                             #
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
source(here("scripts", "func", "00_daly.R"))

num <- 1000
bms <- c("NoBM.6", "BM.2.6", "BM..46", "BM.246")

# 1. One-way sensitivity analysis ======
# 1.1 Estimates and ranges
rxouts_names <- c("htt_rx6", "htt_rx4", "htt_rx2", "mtt_rx6", "mtt_rx4", "mtt_rx2", "ett_rx6", "ett_rx4", "ett_rx2")
rxouts_base <- import(here("data", "runs_rlps_base.Rdata"), trust = TRUE)
daly_rx_base <- unlist(import(here("data", "runs_daly_rx_base.Rdata"), trust = TRUE))
daly_outs_base <- unlist(import(here("data", "runs_daly_outs_base.Rdata"), trust = TRUE))
params_base <- c(list(prop_htt = 0.23, prop_mtt = 0.53, sens = 0.80, rxuptk = NULL, rxcomp = 0.90), as.list(rxouts_base))
daly_rx_range <- import(here("data", "runs_daly_rx_range.Rdata"), trust = TRUE)
daly_outs_range <- import(here("data", "runs_daly_outs_range.Rdata"), trust = TRUE)

base <- import(here("data", "runs_base.Rdata"), trust = TRUE) %>%
  select(bm, param, level, dalys = num_dalys, fails = num_fails)

trnd_range <- list(sens = c(lo = 0.50, hi = 1.00),
                   rxuptk = c(lo = 0.95, hi = 1.00),
                   rxcomp = c(lo = 0.80, hi = 1.00),
                   prop_mtt = c(lo = 0.05, hi = 0.75),
                   daly_rx = list(lo = unlist(select(filter(daly_rx_range, level == "lo"), -level)),
                                  hi = unlist(select(filter(daly_rx_range, level == "hi"), -level))),
                   daly_outs = list(lo = unlist(select(filter(daly_outs_range, level == "lo"), -level)),
                                    hi = unlist(select(filter(daly_outs_range, level == "hi"), -level))))
rm(rxouts_base, daly_rx_range, daly_outs_range)

# 1.2 One-way parameter swings
trnd <- map_dfr(bms, function(bm) {
  map_dfr(names(trnd_range), function(param) {
    map_dfr(c("lo", "hi"), function(level) {
      pt <- params_base
      daly_rx <- daly_rx_base
      daly_outs <- daly_outs_base

      if (param == "daly_rx") {
        daly_rx <- trnd_range[[param]][[level]]
      } else if (param == "daly_outs") {
        daly_outs <- trnd_range[[param]][[level]]
      } else {
        pt[[param]] <- trnd_range[[param]][[level]]
      }

      prob <- tree(bm = bm, num = num, prop_htt = pt$prop_htt, prop_mtt = pt$prop_mtt, prop_ett = NULL,
                   sens = pt$sens, rxuptk = pt$rxuptk, rxcomp = pt$rxcomp, rxouts = unlist(pt[rxouts_names]))

      tibble(bm = bm, param = param, level = level,
             dalys = daly(prob, daly_rx, daly_outs),
             fails = prob %>% filter(to %in% c("fail", "nocomp", "nouptk")) %>% pull(val) %>% sum())
    })
  })
})

# 1.3 Outcome comparison against baseline
trnd <- bind_rows(base, trnd) %>%
  arrange(bm, param)

trnd_daly <- trnd %>%
  filter(param != "base") %>%
  select(bm, param, level, val = dalys) %>%
  mutate(vs_nobm = (val - trnd$dalys[trnd$bm == "NoBM.6" & trnd$param == "base"]) /
           trnd$dalys[trnd$bm == "NoBM.6" & trnd$param == "base"]) %>%
  mutate(vs_base = (val - setNames(trnd$dalys[trnd$param == "base"], trnd$bm[trnd$param == "base"])[bm]) /
           setNames(trnd$dalys[trnd$param == "base"], trnd$bm[trnd$param == "base"])[bm])

trnd_fail <- trnd %>%
  filter(param != "base") %>%
  select(bm, param, level, val = fails) %>%
  mutate(vs_nobm = (val - trnd$fails[trnd$bm == "NoBM.6" & trnd$param == "base"]) /
           trnd$fails[trnd$bm == "NoBM.6" & trnd$param == "base"]) %>%
  mutate(vs_base = (val - setNames(trnd$fails[trnd$param == "base"], trnd$bm[trnd$param == "base"])[bm]) /
           setNames(trnd$fails[trnd$param == "base"], trnd$bm[trnd$param == "base"])[bm])

# 1.4 Tornado plots
param_names <- c(sens = "BM sensitivity", rxuptk = "Treatment uptake", rxcomp = "Treatment completion", prop_mtt = "MTT distribution",
                 daly_rx = "Treatment DALYs", daly_outs = "Outcome DALYs")

param_labs <- imap_chr(trnd_range, function(rng, param) {
  if (param %in% c("daly_rx", "daly_outs")) {
    sprintf("%s\n(%.2f - %.2f)", param_names[[param]], min(rng[["lo"]]), max(rng[["hi"]]))
  } else {
    sprintf("%s\n(%s - %s)", param_names[[param]], scales::percent(rng[["lo"]]), scales::percent(rng[["hi"]]))
  }
})

tornado_data <- list(dalys = trnd_daly, fails = trnd_fail)
tornado_excl <- list(dalys = character(), fails = c("daly_rx", "daly_outs"))
metric_labs <- c(dalys = "DALYs", fails = "unfavourable treatment outcomes")

comparison_labs <- c(vs_nobm = "vs. NoBM.6", vs_base = "vs. Baseline parameters")

for (metric in names(tornado_data)) {
  for (comparison in names(comparison_labs)) {

    data_m <- tornado_data[[metric]] %>%
      filter(!param %in% tornado_excl[[metric]]) %>%
      select(bm, param, level, value = all_of(comparison)) %>%
      pivot_wider(names_from = level, values_from = value) %>%
      group_by(bm) %>%
      mutate(swing = abs(hi - lo),
             param = fct_reorder(param, swing)) %>%
      ungroup()

    points_m <- data_m %>%
      pivot_longer(cols = c(lo, hi), names_to = "level", values_to = "val") %>%
      mutate(level = factor(level, levels = c("lo", "hi"), labels = c("Low value", "High value")))

    file_name <- sprintf("04_tornado_%s_%s.png", metric, sub("vs_", "", comparison))
    n_params <- n_distinct(data_m$param)
    plot_height <- 3 + n_params * 1
    plot_width <- plot_height * 1.5

    png(here("plots", file_name), width = plot_width, height = plot_height, units = "in", res = 500)
    print(ggplot() +
            facet_wrap(~bm) +
            geom_segment(data = points_m, aes(x = param, xend = param, y = 0, yend = val, colour = level),
                         linewidth = 16) +
            geom_hline(yintercept = 0, linetype = "dashed", colour = "#333333") +
            coord_flip() +
            scale_colour_manual(values = c(`Low value` = "#83C5BE", `High value` = "#E29578"), name = NULL) +
            scale_x_discrete(labels = param_labs[levels(data_m$param)]) +
            scale_y_continuous(breaks = scales::breaks_pretty(), labels = scales::percent) +
            guides(colour = guide_legend(override.aes = list(linewidth = 8))) +
            labs(x = NULL, y = sprintf("Proportional change in %s %s", metric_labs[[metric]], comparison_labs[[comparison]]),
                 subtitle = "One-way sensitivity analysis") +
            theme_light() +
            theme(text = element_text(family = "Open Sans"), legend.position = "bottom"))
    dev.off()
  }
}
