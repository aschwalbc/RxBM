#----------------------------------------------------------------#
#  RxBM:                                                         #
#  Script: 04_runscr.R                                           #
#  Running decision tree model in a screening scenario           #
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
run <- "fit" # CHANGE HERE TO "fit" OR "ucsf"
sfx <- if (run == "ucsf") "_ucsf" else "_fit"
tag <- if (run == "ucsf") "[Screening, Data]" else "[Screening, Fit]"
bms <- c("NoBM.6", "BM.2.6", "BM..46", "BM.246")

# 1. Baseline run ======
# 1.1 Point estimates
rxouts_names <- c("htt_rx6", "htt_rx4", "htt_rx2", "mtt_rx6", "mtt_rx4", "mtt_rx2", "ett_rx6", "ett_rx4", "ett_rx2")
rxouts_base <- import(here("data", paste0("runs_rlps_base", sfx, ".Rdata")), trust = TRUE)
daly_rx_base <- unlist(import(here("data", "runs_daly_rx_base.Rdata"), trust = TRUE))
daly_outs_base <- unlist(import(here("data", "runs_daly_outs_base.Rdata"), trust = TRUE))
params_base <- c(list(prop_htt = 0.05, prop_mtt = 0.25, sens = 0.80, rxuptk = 0.65, rxcomp = 0.65), as.list(rxouts_base))
rm(rxouts_base)

# 1.2 Run baseline point-estimate tree model
base <- map_dfr(bms, function(bm) {
  prob <- tree(bm = bm, num = num, prop_htt = params_base$prop_htt, prop_mtt = params_base$prop_mtt, prop_ett = NULL,
               sens = params_base$sens, rxuptk = c("6m" = 0.50, "4m" = params_base$rxuptk, "2m" = params_base$rxuptk), rxcomp = c("6m" = 0.50, "4m" = params_base$rxcomp, "2m" = params_base$rxcomp), rxouts = unlist(params_base[rxouts_names]))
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
export(base, here("data", paste0("runs_scr_base", sfx, ".Rdata")))
rm(base, params_base, daly_rx_base, daly_outs_base)

# 2. Uncertainty ======
# 2.1 Sampled parameters
daly_rx_unc <- import(here("data", "runs_daly_rx.Rdata"), trust = TRUE)
daly_outs_unc <- import(here("data", "runs_daly_outs.Rdata"), trust = TRUE)

params_unc <- import(here("data", paste0("runs_rlps", sfx, ".Rdata")), trust = TRUE) %>%
  filter(if (run == "ucsf") TRUE else dist_mtt == "0.50-0.60") %>%
  select(uid, all_of(rxouts_names)) %>%
  inner_join(filter(import(here("data", "runs_htt.Rdata"), trust = TRUE), bmhtt == "0.00-0.10"), by = "uid") %>%
  inner_join(filter(import(here("data", "runs_mtt.Rdata"), trust = TRUE), bmmtt == "0.20-0.30"), by = "uid") %>%
  inner_join(filter(import(here("data", "runs_sens.Rdata"), trust = TRUE), bmsens == "0.80-0.85"), by = "uid") %>%
  inner_join(filter(import(here("data", "runs_rxcomp.Rdata"), trust = TRUE), bmrxcomp == "0.65-0.70"), by = "uid") %>%
  inner_join(filter(import(here("data", "runs_rxuptk.Rdata"), trust = TRUE), bmrxuptk == "0.65-0.70"), by = "uid") %>%
  select(uid, prop_htt, prop_mtt, sens, rxuptk, rxcomp, all_of(rxouts_names)) %>%
  mutate(across(all_of(rxouts_names), unname))

# 2.2 Run uncertainty tree model (DALYs, unfavourable outcomes, and relapses by component)
df <- params_unc %>%
  pmap_dfr(function(uid, prop_htt, prop_mtt, sens, rxuptk, rxcomp, ...) {
    rxouts <- unlist(list(...)[rxouts_names])
    daly_rx <- daly_rx_unc %>% filter(uid == !!uid) %>% select(-uid) %>% unlist() %>% set_names(~ str_remove(., "^daly_rx_"))
    daly_outs <- daly_outs_unc %>% filter(uid == !!uid) %>% select(-uid) %>% unlist() %>% set_names(~ str_remove(., "^daly_outs_"))
    map_dfr(bms, function(bm) {
      prob <- tree(bm = bm, num = num, prop_htt = prop_htt, prop_mtt = prop_mtt, prop_ett = NULL,
                   sens = sens, rxuptk = c("6m" = 0.50, "4m" = rxuptk, "2m" = rxuptk), rxcomp = c("6m" = 0.50, "4m" = rxcomp, "2m" = rxcomp), rxouts = rxouts)

      dalys <- prob %>%
        filter(to %in% names(daly_outs)) %>%
        mutate(daly_rx = if_else(to %in% c("succ", "fail", "nocomp"), val * daly_rx[str_extract(from, "(6m|4m|2m)$")], 0),
               daly_outs = val * daly_outs[to]) %>%
        summarise(across(c(daly_rx, daly_outs), sum)) %>%
        pivot_longer(everything(), names_to = "component", values_to = "value") %>%
        mutate(metric = "dalys")

      fails <- prob %>%
        filter(to %in% c("fail", "nocomp", "nouptk")) %>%
        group_by(component = to) %>%
        summarise(value = sum(val), .groups = "drop") %>%
        mutate(metric = "fails")

      rlps <- fails %>%
        filter(component == "fail") %>%
        mutate(metric = "rlps")

      ncomp <- fails %>%
        filter(component == "nocomp") %>%
        mutate(metric = "ncomp")

      bind_rows(dalys, fails, rlps, ncomp) %>%
        mutate(uid = uid, bm = bm, .before = 1)
    })
  })

# 2.3 Totals and differences vs no BM use counterfactual
unc <- df %>%
  group_by(uid, bm, metric) %>%
  summarise(value = sum(value), .groups = "drop") %>%
  pivot_wider(names_from = metric, names_prefix = "num_", values_from = value) %>%
  group_by(uid) %>%
  mutate(dif_dalys = num_dalys - num_dalys[bm == "NoBM.6"],
         dif_fails = num_fails - num_fails[bm == "NoBM.6"],
         dif_rlps = num_rlps - num_rlps[bm == "NoBM.6"],
         dif_ncomp = num_ncomp - num_ncomp[bm == "NoBM.6"],
         prp_dalys = dif_dalys / num_dalys[bm == "NoBM.6"],
         prp_fails = dif_fails / num_fails[bm == "NoBM.6"],
         prp_rlps = dif_rlps / num_rlps[bm == "NoBM.6"],
         prp_ncomp = dif_ncomp / num_ncomp[bm == "NoBM.6"]) %>%
  ungroup()
export(unc, here("data", paste0("runs_scr_unc", sfx, ".Rdata")))

# 2.4 Plots of model outputs
metric_labs <- c(dalys = "DALYs", fails = "unfavourable outcomes", rlps = "relapses", ncomp = "non-completions")
metric_file <- c(dalys = "dalys", fails = "unfav", rlps = "rlps", ncomp = "ncomp")
metric_cols <- c(dalys = "#006D77", fails = "#B5523B", rlps = "#E29578", ncomp = "#FFB4A2")

# 2.4.1 Plots of absolute numbers by component
tot <- unc %>%
  select(uid, bm, dalys = num_dalys, fails = num_fails, rlps = num_rlps, ncomp = num_ncomp) %>%
  pivot_longer(c(dalys, fails, rlps, ncomp), names_to = "metric", values_to = "value") %>%
  group_by(bm, metric) %>%
  summarise(med = median(value), lo = quantile(value, 0.025), hi = quantile(value, 0.975), .groups = "drop")

df <- df %>%
  group_by(bm, metric, component) %>%
  summarise(value = median(value), .groups = "drop") %>%
  mutate(bm = factor(bm, levels = bms),
         component = factor(component, levels = c("daly_rx", "daly_outs", "fail", "nocomp", "nouptk")))
tot <- mutate(tot, bm = factor(bm, levels = bms))
lims <- list(dalys = c(0, 20000), fails = c(0, 800), rlps = c(0, 150), ncomp = c(0, 300))

for (m in names(metric_labs)) {
  png(here("plots", paste0("04_scr_", metric_file[m], "_num", sfx, ".png")), width = 6, height = 5, units = "in", res = 500)
  print(ggplot() +
          geom_col(data = filter(df, metric == m), aes(x = bm, y = value, fill = component)) +
          geom_errorbar(data = filter(tot, metric == m), aes(x = bm, ymin = lo, ymax = hi), width = 0.2, colour = "#333333") +
          scale_fill_manual(values = c(daly_rx = "#006D77", daly_outs = "#83C5BE", fail = "#E29578", nocomp = "#FFB4A2", nouptk = "#FFDDD2"),
                            labels = c(daly_rx = "TB medication", daly_outs = "Treatment outcome",
                                       fail = "Relapses", nocomp = "Non-completion", nouptk = "Non-uptake"), name = NULL) +
          scale_y_continuous(breaks = function(x) if (x[2] > 1000) scales::breaks_width(2000)(x) else if (x[2] > 500) scales::breaks_width(100)(x) else scales::breaks_width(50)(x),
                             labels = function(x) if (max(x, na.rm = TRUE) >= 1000) scales::label_number(scale = 1e-3, suffix = "K")(x) else x,
                             expand = expansion(mult = c(0.01, 0.05))) +
          coord_cartesian(ylim = lims[[m]]) +
          labs(x = NULL, y = NULL, subtitle = paste("Number of", metric_labs[m], "across BM strategies", tag)) +
          theme_light() +
          theme(text = element_text(family = "Open Sans"), plot.subtitle = element_text(size = 10), legend.position = if (m %in% c("rlps", "ncomp")) "none" else "bottom"))
  dev.off()
}
rm(df, tot, lims)

# 2.4.2 Plots of numeric difference vs no BM use counterfactual
comp <- unc %>%
  filter(bm != "NoBM.6") %>%
  select(uid, bm, dalys = dif_dalys, fails = dif_fails, rlps = dif_rlps, ncomp = dif_ncomp) %>%
  pivot_longer(cols = c(dalys, fails, rlps, ncomp), names_to = "metric", values_to = "value") %>%
  group_by(bm, metric) %>%
  summarise(med = median(value), lo = quantile(value, 0.025), hi = quantile(value, 0.975), .groups = "drop") %>%
  mutate(bm = factor(bm, levels = bms[bms != "NoBM.6"]))
lims <- list(dalys = c(-3000, 3000), fails = c(-200, 200), rlps = c(-100, 100), ncomp = c(-100, 100))

for (m in names(metric_labs)) {
  png(here("plots", paste0("04_scr_", metric_file[m], "_difnum", sfx, ".png")), width = 6, height = 5, units = "in", res = 500)
  print(ggplot(filter(comp, metric == m), aes(x = bm, y = med, fill = metric)) +
          geom_col() +
          geom_errorbar(aes(ymin = lo, ymax = hi), width = 0.2, colour = "#333333") +
          geom_hline(yintercept = 0, linetype = "dashed", colour = "#333333") +
          scale_fill_manual(values = metric_cols, guide = "none") +
          scale_y_continuous(breaks = scales::breaks_pretty(),
                             labels = function(x) if (max(abs(x), na.rm = TRUE) >= 1000) scales::label_number(scale = 1e-3, suffix = "K")(x) else x,
                             expand = expansion(mult = c(0.1, 0.1))) +
          coord_cartesian(ylim = lims[[m]]) +
          labs(x = NULL, y = NULL, subtitle = paste("Change in", metric_labs[m], "vs. no BM use counterfactual", tag)) +
          theme_light() +
          theme(text = element_text(family = "Open Sans"), plot.subtitle = element_text(size = 10)))
  dev.off()
}
rm(comp, lims)

# 2.4.3 Plots of proportional difference vs no BM use counterfactual
comp <- unc %>%
  filter(bm != "NoBM.6") %>%
  select(uid, bm, dalys = prp_dalys, fails = prp_fails, rlps = prp_rlps, ncomp = prp_ncomp) %>%
  pivot_longer(cols = c(dalys, fails, rlps, ncomp), names_to = "metric", values_to = "value") %>%
  group_by(bm, metric) %>%
  summarise(med = median(value), lo = quantile(value, 0.025), hi = quantile(value, 0.975), .groups = "drop") %>%
  mutate(bm = factor(bm, levels = bms[bms != "NoBM.6"]))
lims <- list(dalys = c(-0.20, 0.05), fails = c(-0.25, 0.05), rlps = c(-0.50, 30), ncomp = c(-0.25, 0.10))

for (m in names(metric_labs)) {
  png(here("plots", paste0("04_scr_", metric_file[m], "_difprp", sfx, ".png")), width = 6, height = 5, units = "in", res = 500)
  print(ggplot(filter(comp, metric == m), aes(x = bm, y = med, fill = metric)) +
          geom_col() +
          geom_errorbar(aes(ymin = lo, ymax = hi), width = 0.2, colour = "#333333") +
          geom_hline(yintercept = 0, linetype = "dashed", colour = "#333333") +
          scale_fill_manual(values = metric_cols, guide = "none") +
          scale_y_continuous(breaks = scales::breaks_pretty(), labels = scales::label_percent(),
                             expand = expansion(mult = c(0.1, 0.1))) +
          coord_cartesian(ylim = lims[[m]]) +
          labs(x = NULL, y = NULL, subtitle = paste("Proportional change in", metric_labs[m], "vs. no BM use counterfactual", tag)) +
          theme_light() +
          theme(text = element_text(family = "Open Sans"), plot.subtitle = element_text(size = 10)))
  dev.off()
}
rm(comp, lims, metric_labs, metric_file, metric_cols, m)
