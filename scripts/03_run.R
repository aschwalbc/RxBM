#----------------------------------------------------------------#
#  RxBM:                                                         #
#  Script: 03_run.R                                              #
#  Running decision tree model                                   #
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
# 1.1 Point estimates
rxouts_names <- c("htt_rx6", "htt_rx4", "htt_rx2", "mtt_rx6", "mtt_rx4", "mtt_rx2", "ett_rx6", "ett_rx4", "ett_rx2")
rxouts_base <- import(here("data", "runs_rlps_base.Rdata"), trust = TRUE)
daly_rx_base <- unlist(import(here("data", "runs_daly_rx_base.Rdata"), trust = TRUE))
daly_outs_base <- unlist(import(here("data", "runs_daly_outs_base.Rdata"), trust = TRUE))
params_base <- c(list(prop_htt = 0.23, prop_mtt = 0.53, sens = 0.80, rxcomp = 0.90), as.list(rxouts_base))
rm(rxouts_base)

# 1.2 Run baseline point-estimate tree model
base <- map_dfr(bms, function(bm) {
  prob <- tree(bm = bm, num = num, prop_htt = params_base$prop_htt, prop_mtt = params_base$prop_mtt, prop_ett = NULL,
               sens = params_base$sens, rxuptk = NULL, rxcomp = params_base$rxcomp, rxouts = unlist(params_base[rxouts_names]))
  tibble(bm = bm,
         num_dalys = daly(prob, daly_rx_base, daly_outs_base),
         num_fails = prob %>% filter(to %in% c("fail", "nocomp", "nouptk")) %>% pull(val) %>% sum())
}) %>%
  mutate(param = "base", level = "base",
         dif_dalys = num_dalys - num_dalys[bm == "NoBM.6"],
         dif_fails = num_fails - num_fails[bm == "NoBM.6"],
         prp_dalys = dif_dalys / num_dalys[bm == "NoBM.6"],
         prp_fails = dif_fails / num_fails[bm == "NoBM.6"]) %>%
  select(bm, param, level, num_dalys, num_fails, dif_dalys, dif_fails, prp_dalys, prp_fails)
export(base, here("data", "runs_base.Rdata"))

# 1.3 DALYs and treatment failures by component
df <- map_dfr(bms, function(bm) {
  prob <- tree(bm = bm, num = num, prop_htt = params_base$prop_htt, prop_mtt = params_base$prop_mtt, prop_ett = NULL,
               sens = params_base$sens, rxuptk = NULL, rxcomp = params_base$rxcomp, rxouts = unlist(params_base[rxouts_names]))

  dalys <- prob %>%
    filter(to %in% names(daly_outs_base)) %>%
    mutate(daly_rx = if_else(to %in% c("succ", "fail", "nocomp"), val * daly_rx_base[str_extract(from, "(6m|4m|2m)$")], 0), # No medication DALYs for non-uptake
           daly_outs = val * daly_outs_base[to]) %>%
    summarise(across(c(daly_rx, daly_outs), sum)) %>%
    pivot_longer(everything(), names_to = "component", values_to = "value") %>%
    mutate(metric = "dalys")

  fails <- prob %>%
    filter(to %in% c("fail", "nocomp", "nouptk")) %>%
    group_by(component = to) %>%
    summarise(value = sum(val), .groups = "drop") %>%
    mutate(metric = "fails")

  bind_rows(dalys, fails) %>%
    mutate(bm = bm, .before = 1)
})

# 1.4 Plots of model outputs
# 1.4.1 Plot of DALYs and unfavourable outcomes by component
df <- df %>%
  mutate(bm = factor(bm, levels = bms),
         component = factor(component, levels = c("daly_rx", "daly_outs", "fail", "nocomp", "nouptk")))

png(here("plots", "03_outs_all.png"), width = 10, height = 6, units = "in", res = 500)
ggplot() +
  facet_wrap(~metric, scales = "free_y", labeller = labeller(metric = c(dalys = "DALYs", fails = "Unfavourable outcomes"))) +
  geom_col(data = df, aes(x = bm, y = value, fill = component)) +
  scale_fill_manual(values = c(daly_rx = "#006D77", daly_outs = "#83C5BE", fail = "#E29578", nocomp = "#FFB4A2", nouptk = "#FFDDD2"),
                    labels = c(daly_rx = "TB medication", daly_outs = "Treatment outcome",
                               fail = "Treatment failures", nocomp = "Non-completion", nouptk = "Non-uptake"), name = NULL) +
  scale_y_continuous(breaks = function(x) if (x[2] > 1000) scales::breaks_width(1000)(x) else scales::breaks_width(20)(x),
                     labels = function(x) if (max(x, na.rm = TRUE) >= 1000) scales::label_number(scale = 1e-3, suffix = "K")(x) else x,
                     expand = expansion(mult = c(0.01, 0.05))) +
  labs(x = NULL, y = NULL, subtitle = "DALYs and unfavourable outcomes across BM strategies") +
  theme_light() +
  theme(text = element_text(family = "Open Sans"), legend.position = "bottom")
dev.off()
rm(df)

# 1.4.2 Plot of numeric difference vs no BM use counterfactual
comp <- base %>%
  filter(bm != "NoBM.6") %>%
  select(bm, dalys = dif_dalys, fails = dif_fails) %>%
  pivot_longer(cols = c(dalys, fails), names_to = "metric", values_to = "value") %>%
  mutate(bm = factor(bm, levels = bms[bms != "NoBM.6"])) %>%
  group_by(metric) %>%
  mutate(lim = max(abs(value))) %>%
  ungroup() %>%
  bind_rows(distinct(., metric, lim) %>%
              crossing(sign = c(1, -1)) %>%
              mutate(bm = NA, value = lim * sign)) %>%
  select(-lim, -sign)

png(here("plots", "03_outs_difnum.png"), width = 8, height = 5, units = "in", res = 500)
ggplot(filter(comp, !is.na(bm)), aes(x = bm, y = value, fill = metric)) +
  facet_wrap(~metric, scales = "free_y", labeller = labeller(metric = c(dalys = "DALYs", fails = "Unfavourable outcomes"))) +
  geom_blank(data = filter(comp, is.na(bm)), inherit.aes = FALSE, aes(y = value)) +
  geom_col() +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "#333333") +
  scale_fill_manual(values = c(dalys = "#006D77", fails = "#E29578"), guide = "none") +
  scale_y_continuous(breaks = scales::breaks_pretty(),
                     labels = function(x) if (max(abs(x), na.rm = TRUE) >= 1000) scales::label_number(scale = 1e-3, suffix = "K")(x) else x,
                     expand = expansion(mult = c(0.1, 0.1))) +
  labs(x = NULL, y = NULL, subtitle = "Change in DALYs and unfavourable outcomes vs. no BM use counterfactual") +
  theme_light() +
  theme(text = element_text(family = "Open Sans"))
dev.off()
rm(comp)

# 1.4.3 Plot of proportional difference vs no BM use counterfactual
comp <- base %>%
  filter(bm != "NoBM.6") %>%
  select(bm, dalys = prp_dalys, fails = prp_fails) %>%
  pivot_longer(cols = c(dalys, fails), names_to = "metric", values_to = "value") %>%
  mutate(bm = factor(bm, levels = bms[bms != "NoBM.6"]))

png(here("plots", "03_outs_difprp.png"), width = 8, height = 5, units = "in", res = 500)
ggplot(comp, aes(x = bm, y = value, fill = metric)) +
  facet_wrap(~metric, labeller = labeller(metric = c(dalys = "DALYs", fails = "Unfavourable outcomes"))) +
  geom_col() +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "#333333") +
  scale_fill_manual(values = c(dalys = "#006D77", fails = "#E29578"), guide = "none") +
  scale_y_continuous(breaks = scales::breaks_pretty(), labels = scales::label_percent(),
                     expand = expansion(mult = c(0.1, 0.1))) +
  labs(x = NULL, y = NULL, subtitle = "Proportional change in DALYs and unfavourable outcomes vs. no BM use counterfactual") +
  theme_light() +
  theme(text = element_text(family = "Open Sans"))
dev.off()
rm(comp)
