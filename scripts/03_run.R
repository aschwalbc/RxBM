#----------------------------------------------------------------#
#  RxBM:                                                         #
#  Script: 03_run.R                                              #
#  Running decision tree model                                  #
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

# 1. Baseline run ======
# 1.1 Point estimates and ranges
rxouts_names <- c("htt_rx6", "htt_rx4", "htt_rx2", "mtt_rx6", "mtt_rx4", "mtt_rx2", "ett_rx6", "ett_rx4", "ett_rx2")
rxouts_base <- import(here("data", "runs_rlps_base.Rdata"), trust = TRUE)
daly_rx_base <- unlist(import(here("data", "runs_daly_rx_base.Rdata"), trust = TRUE))
daly_outs_base <- unlist(import(here("data", "runs_daly_outs_base.Rdata"), trust = TRUE))
daly_rx_range <- import(here("data", "runs_daly_rx_range.Rdata"), trust = TRUE)
daly_outs_range <- import(here("data", "runs_daly_outs_range.Rdata"), trust = TRUE)

params_base <- c(list(prop_htt = 0.23, prop_mtt = 0.53, sens = 0.80, rxcomp = 0.90), as.list(rxouts_base))

trnd_range <- list(sens = c(low = 0.50, high = 1.00),
                   rxcomp = c(low = 0.80, high = 1.00),
                   prop_mtt = c(low = 0.05, high = 0.75),
                   daly_rx = list(low = unlist(select(filter(daly_rx_range, level == "lo"), -level)),
                                  high = unlist(select(filter(daly_rx_range, level == "hi"), -level))),
                   daly_outs = list(low = unlist(select(filter(daly_outs_range, level == "lo"), -level)),
                                    high = unlist(select(filter(daly_outs_range, level == "hi"), -level))))
rm(rxouts_base, daly_rx_range, daly_outs_range)

# 1.2 Run baseline point-estimate tree model
base <- map_dfr(bms, function(bm) {
  prob <- tree(bm = bm, num = num, prop_htt = params_base$prop_htt, prop_mtt = params_base$prop_mtt, prop_ett = NULL,
               sens = params_base$sens, rxcomp = params_base$rxcomp, rxouts = unlist(params_base[rxouts_names]))
  tibble(bm = bm,
         dalys = daly(prob, daly_rx_base, daly_outs_base),
         fails = prob %>% filter(to %in% c("fail", "norx")) %>% pull(val) %>% sum())
})

# 1.3 Comparison plot of DALYs and treatment failures, by component
df <- map_dfr(bms, function(bm) {
  prob <- tree(bm = bm, num = num, prop_htt = params_base$prop_htt, prop_mtt = params_base$prop_mtt, prop_ett = NULL,
               sens = params_base$sens, rxcomp = params_base$rxcomp, rxouts = unlist(params_base[rxouts_names]))

  dalys <- prob %>%
    filter((from %in% c("htt", "mtt", "ett") & to %in% names(daly_rx_base)) | to %in% names(daly_outs_base)) %>%
    mutate(component = if_else(to %in% names(daly_rx_base), "daly_rx", "daly_outs"),
           value = if_else(to %in% names(daly_rx_base), val * daly_rx_base[to], val * daly_outs_base[to])) %>%
    group_by(component) %>%
    summarise(value = sum(value), .groups = "drop") %>%
    mutate(metric = "dalys")

  fails <- prob %>%
    filter(to %in% c("fail", "norx")) %>%
    group_by(component = to) %>%
    summarise(value = sum(val), .groups = "drop") %>%
    mutate(metric = "fails")

  bind_rows(dalys, fails) %>%
    mutate(bm = bm, .before = 1)
})

df <- df %>%
  mutate(bm = factor(bm, levels = bms),
         component = factor(component, levels = c("daly_rx", "daly_outs", "fail", "norx")))

png(here("plots", "03_outs.png"), width = 10, height = 6, units = "in", res = 500)
print(ggplot() +
        facet_wrap(~metric, scales = "free_y", labeller = labeller(metric = c(dalys = "DALYs", fails = "Treatment failures"))) +
        geom_col(data = df, aes(x = bm, y = value, fill = component)) +
        scale_fill_manual(values = c(daly_rx = "#006D77", daly_outs = "#83C5BE", fail = "#E29578", norx = "#FFDDD2"),
                          labels = c(daly_rx = "TB medication", daly_outs = "Treatment outcome",
                                     fail = "Treatment failures", norx = "Non-completion"), name = NULL) +
        scale_y_continuous(breaks = function(x) if (x[2] > 1000) scales::breaks_width(1000)(x) else scales::breaks_width(20)(x),
                           labels = function(x) if (max(x, na.rm = TRUE) >= 1000) scales::label_number(scale = 1e-3, suffix = "K")(x) else x,
                           expand = expansion(mult = c(0.01, 0.05))) +
        labs(x = NULL, y = NULL, subtitle = "DALYs and treatment failures across BM strategies") +
        theme_light() +
        theme(text = element_text(family = "Open Sans"), legend.position = "bottom"))
dev.off()
rm(df)
