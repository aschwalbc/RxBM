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
  library(progress)
})

# Settings
options(scipen = 999)
options(digits = 3)
rm(list = ls())

# 0. Data and functions ======
source(here("scripts", "func", "00_tree.R"))

num <- 1000
bms <- c("NoBM.6", "BM.2.6", "BM..46", "BM.246")

rlps <- import(here("data", "runs_rlps.Rdata"), trust = TRUE)
sens <- import(here("data", "runs_sens.Rdata"), trust = TRUE)
rxcomp <- import(here("data", "runs_rxcomp.Rdata"), trust = TRUE)

# 1. Baseline ======
# 1.0 Baseline parameters
rlps_base <- rlps %>%
  filter(dist_mtt == "0.55-0.65") %>%
  select(-dist_mtt)

sens_base <- sens %>%
  filter(bmsens == "0.80-0.85") %>%
  select(uid, sens)

rxcomp_base <- rxcomp %>%
  filter(bmrxcomp == "0.90-0.95") %>%
  select(uid, rxcomp)

params <- rlps_base %>%
  inner_join(sens_base, by = "uid") %>%
  inner_join(rxcomp_base, by = "uid")
rm(rlps_base, sens_base, rxcomp_base)

# 1.1 Run baseline tree model
pb <- progress_bar$new(total = nrow(params) * length(bms))

res <- map_dfr(bms, function(bm) {
  pmap_dfr(params, function(uid, prop_htt, prop_mtt, sens, rxcomp, ...) {
    pb$tick()
    tree(bm = bm, num = num, prop_htt = prop_htt, prop_mtt = prop_mtt, prop_ett = NULL,
         sens = sens, rxcomp = rxcomp, rxouts = unlist(list(...))) %>%
      mutate(uid = uid, .before = 1)
  })
})

# 1.2 Baseline data curation
sum <- res %>%
  filter(to %in% c("fail", "norx")) %>%
  group_by(bm, uid) %>%
  summarise(val = sum(val) / num, .groups = "drop") %>%
  pivot_wider(names_from = bm, values_from = val) %>%
  pivot_longer(cols = -c(uid, NoBM.6), names_to = "bm", values_to = "val") %>%
  mutate(diff = val - NoBM.6) %>%
  group_by(bm) %>%
  summarise(med = median(diff), lo = quantile(diff, 0.025), hi = quantile(diff, 0.975), .groups = "drop")

# 2. One-sensitivity analysis ======
# 2.1 Baseline point estimates and ranges
rxouts_names <- c("htt_rx6", "htt_rx4", "htt_rx2", "mtt_rx6", "mtt_rx4", "mtt_rx2", "ett_rx6", "ett_rx4", "ett_rx2")
rxouts_base <- import(here("data", "runs_rlps_base.Rdata"), trust = TRUE)

params_base <- c(list(prop_htt = 0.23, prop_mtt = 0.53, sens = 0.80, rxcomp = 0.90), as.list(rxouts_base))

tornado_range <- list(sens = c(low = 0.50, high = 1.00),
                      rxcomp = c(low = 0.80, high = 1.00),
                      prop_mtt = c(low = 0.05, high = 0.75))

# 2.2 Run baseline point-estimate tree model
base <- map_dfr(bms, function(bm) {
  val <- tree(bm = bm, num = num, prop_htt = params_base$prop_htt, prop_mtt = params_base$prop_mtt, prop_ett = NULL,
              sens = params_base$sens, rxcomp = params_base$rxcomp, rxouts = unlist(params_base[rxouts_names])) %>%
    filter(to %in% c("fail", "norx")) %>%
    summarise(val = sum(val)) %>%
    pull(val)
  tibble(bm = bm, base = val)
})

# 2.3 One-way parameter swings
tornado <- map_dfr(bms, function(bm) {
  map_dfr(names(tornado_range), function(param) {
    map_dfr(c("low", "high"), function(level) {
      pt <- params_base
      pt[[param]] <- tornado_range[[param]][[level]]

      val <- tree(bm = bm, num = num, prop_htt = pt$prop_htt, prop_mtt = pt$prop_mtt, prop_ett = NULL,
                  sens = pt$sens, rxcomp = pt$rxcomp, rxouts = unlist(pt[rxouts_names])) %>%
        filter(to %in% c("fail", "norx")) %>%
        summarise(val = sum(val)) %>%
        pull(val)

      tibble(bm = bm, param = param, level = level, val = val)
    })
  })
})

# 2.4 Proportional difference from baseline
base <- base %>%
  pivot_wider(names_from = bm, values_from = base) %>%
  pivot_longer(cols = -NoBM.6, names_to = "bm", values_to = "base") %>%
  mutate(base = (base - NoBM.6) / num) %>%
  select(bm, base)

tornado <- tornado %>%
  pivot_wider(names_from = bm, values_from = val) %>%
  pivot_longer(cols = -c(param, level, NoBM.6), names_to = "bm", values_to = "val") %>%
  mutate(val = (val - NoBM.6) / num) %>%
  select(-NoBM.6) %>%
  pivot_wider(names_from = level, values_from = val) %>%
  left_join(base, by = "bm") %>%
  mutate(low = low - base, high = high - base) %>%
  mutate(swing = abs(high - low)) %>%
  group_by(bm) %>%
  mutate(param = fct_reorder(param, swing)) %>%
  ungroup() %>%
  pivot_longer(cols = c(low, high), names_to = "level", values_to = "val") %>%
  mutate(level = factor(level, levels = c("low", "high"), labels = c("Low value", "High value")))

# 2.5 Tornado plot
param_names <- c(sens = "BM sensitivity", rxcomp = "Treatment completion", prop_mtt = "MTT distribution")
param_labels <- imap_chr(tornado_range, function(rng, param) {
  sprintf("%s\n(%s - %s)", param_names[[param]], scales::percent(rng[["low"]]), scales::percent(rng[["high"]]))
})

png(here("plots", "03_tornado.png"), width = 9, height = 5, units = "in", res = 500)
ggplot() +
  facet_wrap(~bm) +
  geom_segment(data = tornado, aes(x = param, xend = param, y = 0, yend = val, colour = level), linewidth = 16) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "#333333") +
  coord_flip() +
  scale_colour_manual(values = c(`Low value` = "#83C5BE", `High value` = "#E29578"), name = NULL) +
  scale_x_discrete(labels = param_labels) +
  scale_y_continuous(labels = scales::percent, breaks = scales::breaks_width(0.02)) +
  guides(colour = guide_legend(override.aes = list(linewidth = 8))) +
  labs(x = NULL, y = "Change in treatment failure (relapse or non-completion) against counterfactual",
       subtitle = "One-way sensitivity analysis") +
  theme_light() +
  theme(text = element_text(family = "Open Sans"), legend.position = "bottom")
dev.off()
