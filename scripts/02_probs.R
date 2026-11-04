#----------------------------------------------------------------#
#  RxBM:                                                         #
#  Script: 02_probs.R                                            #
#  Defining probabilities for decision tree                      #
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
set.seed(19640610)
rm(list = ls())

# 1. BM sensitivity ======
# 1.1 Random draws of BM sensitivity
uids <- unique(import(here("data", "runs_rlps_fit.Rdata"), trust = TRUE)$uid)

sens_base <- tibble(uid = uids)  %>%
  mutate(sens = runif(n(), min = 0.00, max = 0.05))

sens <- sens_base %>%
  crossing(bmsens = seq(0.00, 0.95, by = 0.05)) %>%
  mutate(sens = sens + bmsens) %>%
  mutate(bmsens = sprintf("%.2f-%.2f", bmsens, bmsens + 0.05)) %>%
  select(uid, bmsens, sens) %>%
  arrange(bmsens)
export(sens, here("data", "runs_sens.Rdata"))
rm(sens_base, uids)

# 1.2 Exploratory plots of BM sensitivity
png(here("plots", "02_bmsens.png"), width = 8, height = 6, units = "in", res = 500)
ggplot() +
  geom_histogram(data = filter(sens, bmsens == "0.50-0.55"), aes(x = sens), bins = 10, colour = "#FFFFFF", fill = "#006D77") +
  scale_y_continuous(breaks = seq(0, 15, 5), labels = seq(0, 15, 5), expand = expansion(mult = c(0.01, 0.01))) +
  scale_x_continuous(breaks = seq(0.50, 0.55, 0.01), labels = scales::percent_format(accuracy = 1)(seq(0, 0.05, 0.01)), expand = expansion(mult = c(0.06, 0.06))) +
  coord_cartesian(xlim = c(0.50, 0.55), ylim = c(0, 15)) +
  labs(x = "BM sensitivity", y = "Count", subtitle = "Distribution of BM sensitivity") +
  theme_light() +
  theme(text = element_text(family = "Open Sans"))
dev.off()
rm(sens)

# 2. Treatment uptake ======
# 2.1 Random draws of treatment uptake
uids <- unique(import(here("data", "runs_rlps_fit.Rdata"), trust = TRUE)$uid)

rxuptk_base <- tibble(uid = uids)  %>%
  mutate(rxuptk = runif(n(), min = 0.00, max = 0.05))

rxuptk <- rxuptk_base %>%
  crossing(bmrxuptk = seq(0.00, 0.95, by = 0.05)) %>%
  mutate(rxuptk = rxuptk + bmrxuptk) %>%
  mutate(bmrxuptk = sprintf("%.2f-%.2f", bmrxuptk, bmrxuptk + 0.05)) %>%
  select(uid, bmrxuptk, rxuptk) %>%
  arrange(bmrxuptk)
export(rxuptk, here("data", "runs_rxuptk.Rdata"))
rm(rxuptk_base, uids)

# 2.2 Exploratory plots of treatment uptake
png(here("plots", "02_rxuptk.png"), width = 8, height = 6, units = "in", res = 500)
ggplot() +
  geom_histogram(data = filter(rxuptk, bmrxuptk == "0.95-1.00"), aes(x = rxuptk), bins = 10, colour = "#FFFFFF", fill = "#006D77") +
  scale_y_continuous(breaks = seq(0, 15, 5), labels = seq(0, 15, 5), expand = expansion(mult = c(0.01, 0.01))) +
  scale_x_continuous(breaks = seq(0.95, 1.00, 0.01), labels = scales::percent_format(accuracy = 1)(seq(0, 0.05, 0.01)), expand = expansion(mult = c(0.06, 0.06))) +
  coord_cartesian(xlim = c(0.95, 1.00), ylim = c(0, 15)) +
  labs(x = "Treatment uptake", y = "Count", subtitle = "Distribution of treatment uptake") +
  theme_light() +
  theme(text = element_text(family = "Open Sans"))
dev.off()
rm(rxuptk)

# 3. Treatment completion ======
# 3.1 Random draws of treatment completion
uids <- unique(import(here("data", "runs_rlps_fit.Rdata"), trust = TRUE)$uid)

rxcomp_base <- tibble(uid = uids)  %>%
  mutate(rxcomp = runif(n(), min = 0.00, max = 0.05))

rxcomp <- rxcomp_base %>%
  crossing(bmrxcomp = seq(0.00, 0.95, by = 0.05)) %>%
  mutate(rxcomp = rxcomp + bmrxcomp) %>%
  mutate(bmrxcomp = sprintf("%.2f-%.2f", bmrxcomp, bmrxcomp + 0.05)) %>%
  select(uid, bmrxcomp, rxcomp) %>%
  arrange(bmrxcomp)
export(rxcomp, here("data", "runs_rxcomp.Rdata"))
rm(rxcomp_base, uids)

# 3.2 Exploratory plots of treatment completion
png(here("plots", "02_rxcomp.png"), width = 8, height = 6, units = "in", res = 500)
ggplot() +
  geom_histogram(data = filter(rxcomp, bmrxcomp == "0.80-0.85"), aes(x = rxcomp), bins = 10, colour = "#FFFFFF", fill = "#006D77") +
  scale_y_continuous(breaks = seq(0, 15, 5), labels = seq(0, 15, 5), expand = expansion(mult = c(0.01, 0.01))) +
  scale_x_continuous(breaks = seq(0.80, 0.85, 0.01), labels = scales::percent_format(accuracy = 1)(seq(0, 0.05, 0.01)), expand = expansion(mult = c(0.06, 0.06))) +
  coord_cartesian(xlim = c(0.80, 0.85), ylim = c(0, 15)) +
  labs(x = "Treatment completion", y = "Count", subtitle = "Distribution of treatment completion") +
  theme_light() +
  theme(text = element_text(family = "Open Sans"))
dev.off()
rm(rxcomp)

# 4. DALYs ======
# 4.1 Treatment DALYs
# 4.1.1 Receiving TB medication
yr_adj <- tibble(dur = c("6m", "4m", "2m"), val = c(6 / 12, 4 / 12, 2 / 12)) # Duration adjustment

daly_tbmed <- tibble(val = 0.049, lo = 0.031, hi = 0.072) %>% # Receiving TB medication
  crossing(select(yr_adj, dur, adj = val)) %>%
  mutate(across(c(val, lo, hi), ~ .x * adj), .keep = "unused") %>%
  mutate(type = "tbmed") %>%
  relocate(type, dur)
rm(yr_adj)

# 4.1.2 Adverse events
rsk_adj <- tibble(dur = c("6m", "4m", "2m"), val = c(0.14, 0.14 * (2 / 3), 0.14 * (1 / 3))) # Risk adjustment

daly_ae <- tibble(val = 0.114, lo = 0.011, hi = 0.324) %>% # Adverse events
  crossing(select(rsk_adj, dur, adj = val)) %>%
  mutate(across(c(val, lo, hi), ~ .x * adj), .keep = "unused") %>%
  mutate(type = "ae") %>%
  relocate(type, dur)

# 4.1.3 Serious adverse events
daly_sae <- tibble(val = 0.35, lo = 0.25, hi = 0.50) %>% # Serious adverse events
  crossing(select(rsk_adj, dur, adj = val)) %>%
  mutate(across(c(val, lo, hi), ~ .x * adj), .keep = "unused") %>%
  mutate(type = "sae") %>%
  relocate(type, dur)
rm(rsk_adj)

# 4.1.4 Total treatment DALYs
daly_rx <- bind_rows(daly_tbmed, daly_ae, daly_sae)
rm(daly_tbmed, daly_ae, daly_sae)

daly_all <- daly_rx %>%
  group_by(dur) %>%
  summarise(across(c(val, lo, hi), sum), .groups = "drop") %>%
  mutate(type = "all") %>%
  relocate(type, dur)

daly_rx_base <- daly_all %>%
  select(dur, val) %>%
  pivot_wider(names_from = dur, values_from = val)
export(daly_rx_base, here("data", "runs_daly_rx_base.Rdata"))
rm(daly_rx_base)

daly_rx_range <- daly_all %>%
  select(dur, lo, hi) %>%
  pivot_longer(cols = c(lo, hi), names_to = "level", values_to = "value") %>%
  pivot_wider(names_from = dur, values_from = value)
export(daly_rx_range, here("data", "runs_daly_rx_range.Rdata"))
rm(daly_rx_range)

daly_rx <- daly_rx %>%
  bind_rows(daly_all) %>%
  mutate(dur = factor(dur, levels = c("6m", "4m", "2m"), ordered = TRUE)) %>%
  mutate(type = factor(type, levels = c("tbmed", "ae", "sae", "all"), ordered = TRUE)) %>%
  relocate(type, dur) %>%
  arrange(type, dur)

# 4.1.5 Plots of treatment DALYs
png(here("plots", "02_daly_rx_groups.png"), width = 8, height = 6, units = "in", res = 500)
ggplot() +
  facet_wrap(~type, labeller = labeller(type = c(tbmed = "Receiving TB medication", ae = "Adverse events", sae = "Serious adverse events", all = "Total treatment DALYs"))) +
  geom_point(data = daly_rx, aes(x = dur, y = val), size = 3, colour = "#006D77") +
  geom_errorbar(data = daly_rx, aes(x = dur, ymin = lo, ymax = hi), width = 0.2, linewidth = 0.5, colour = "#006D77") +
  scale_y_continuous(labels = scales::number_format(accuracy = 0.01), breaks = seq(0, 0.16, 0.02), expand = expansion(mult = c(0.01, 0.01))) +
  scale_x_discrete(labels = c("6m" = "6 months", "4m" = "4 months", "2m" = "2 months")) +
  coord_cartesian(ylim = c(0, 0.16)) +
  labs(x = "Treatment duration", y = "DALYs", subtitle = "DALYs associated with treatment") +
  theme_light() +
  theme(text = element_text(family = "Open Sans"))
dev.off()

# 4.1.6 Plots of overall treatment DALYs
png(here("plots", "02_daly_rx_all.png"), width = 8, height = 6, units = "in", res = 500)
ggplot() +
  geom_point(data = filter(daly_rx, type == "all"), aes(x = dur, y = val), size = 3, colour = "#006D77") +
  geom_errorbar(data = filter(daly_rx, type == "all"), aes(x = dur, ymin = lo, ymax = hi), width = 0.2, linewidth = 0.5, colour = "#006D77") +
  scale_y_continuous(labels = scales::number_format(accuracy = 0.01), breaks = seq(0, 0.16, 0.02), expand = expansion(mult = c(0.01, 0.01))) +
  scale_x_discrete(labels = c("6m" = "6 months", "4m" = "4 months", "2m" = "2 months")) +
  coord_cartesian(ylim = c(0, 0.16)) +
  labs(x = "Treatment duration", y = "DALYs", subtitle = "DALYs associated with treatment") +
  theme_light() +
  theme(text = element_text(family = "Open Sans"))
dev.off()

# 4.1.7 Random draws of treatment DALYs
uids <- unique(import(here("data", "runs_rlps_fit.Rdata"), trust = TRUE)$uid)

daly_rx <- tibble(uid = uids) %>%
  crossing(select(daly_all, dur, lo, hi)) %>%
  mutate(daly_rx = runif(n(), min = lo, max = hi)) %>%
  select(uid, dur, daly_rx) %>%
  pivot_wider(names_from = dur, values_from = daly_rx, names_prefix = "daly_rx_")
export(daly_rx, here("data", "runs_daly_rx.Rdata"))
rm(daly_all, uids)

# 4.1.8 Exploratory plots of treatment DALYs
daly_rx <- daly_rx %>%
  pivot_longer(cols = starts_with("daly_rx_"), names_to = "dur", names_prefix = "daly_rx_", values_to = "daly_rx")

png(here("plots", "02_daly_rx.png"), width = 8, height = 6, units = "in", res = 500)
ggplot() +
  facet_wrap(~dur, scales = "free_x", labeller = labeller(dur = c("6m" = "6 months", "4m" = "4 months", "2m" = "2 months"))) +
  geom_histogram(data = daly_rx, aes(x = daly_rx), bins = 10, colour = "#FFFFFF", fill = "#006D77") +
  scale_y_continuous(expand = expansion(mult = c(0.01, 0.01))) +
  scale_x_continuous(labels = scales::number_format(accuracy = 0.001), breaks = scales::pretty_breaks(n = 4), expand = expansion(mult = c(0.06, 0.06))) +
  labs(x = "DALYs", y = "Count", subtitle = "Distribution of treatment DALYs") +
  theme_light() +
  theme(text = element_text(family = "Open Sans"), axis.text.x = element_text(angle = 45, hjust = 1))
dev.off()
rm(daly_rx)

# 4.2 Relapse and non-completion DALYs
daly_outs_all <- tibble(type = c("nouptk", "succ"), val = c(22.09, 8.46), lo = c(19.51, 6.10), hi = c(24.84, 11.35)) %>% # Treated and untreated TB DALYs
  bind_rows(mutate(filter(., type == "succ"), across(c(val, lo, hi), ~ .x * 1.5), type = "nocomp")) %>% # Non-completion based on treated TB DALYs
  bind_rows(mutate(filter(., type == "succ"), across(c(val, lo, hi), ~ .x * 1.2), type = "fail")) # Treatment failure based on treated TB DALYs

daly_outs_base <- daly_outs_all %>%
  select(type, val) %>%
  pivot_wider(names_from = type, values_from = val)
export(daly_outs_base, here("data", "runs_daly_outs_base.Rdata"))
rm(daly_outs_base)

daly_outs_range <- daly_outs_all %>%
  select(type, lo, hi) %>%
  pivot_longer(cols = c(lo, hi), names_to = "level", values_to = "value") %>%
  pivot_wider(names_from = type, values_from = value)
export(daly_outs_range, here("data", "runs_daly_outs_range.Rdata"))
rm(daly_outs_range)

# 4.2.1 Plots of treatment outcome DALYs
png(here("plots", "02_daly_outs_groups.png"), width = 8, height = 6, units = "in", res = 500)
ggplot() +
  geom_point(data = daly_outs_all, aes(x = type, y = val), size = 3, colour = "#006D77") +
  geom_errorbar(data = daly_outs_all, aes(x = type, ymin = lo, ymax = hi), width = 0.2, linewidth = 0.5, colour = "#006D77") +
  scale_y_continuous(labels = scales::number_format(accuracy = 1), breaks = seq(0, 25, 5), expand = expansion(mult = c(0.01, 0.01))) +
  scale_x_discrete(limits = c("nouptk", "nocomp", "fail", "succ"), labels = c("nouptk" = "Non-uptake", "nocomp" = "Non-completion", "fail" = "Treatment failure/relapse", "succ" = "Successful treatment")) +
  coord_cartesian(ylim = c(0, 25)) +
  labs(x = "Treatment outcome", y = "DALYs", subtitle = "DALYs associated with treatment outcomes") +
  theme_light() +
  theme(text = element_text(family = "Open Sans"))
dev.off()

# 4.2.2 Random draws of treatment outcome DALYs
uids <- unique(import(here("data", "runs_rlps_fit.Rdata"), trust = TRUE)$uid)

daly_outs <- tibble(uid = uids) %>%
  crossing(select(daly_outs_all, type, lo, hi)) %>%
  mutate(daly_outs = runif(n(), min = lo, max = hi)) %>%
  select(uid, type, daly_outs) %>%
  pivot_wider(names_from = type, values_from = daly_outs, names_prefix = "daly_outs_")
export(daly_outs, here("data", "runs_daly_outs.Rdata"))
rm(daly_outs_all, uids)

# 4.2.3 Exploratory plots of treatment outcome DALYs
daly_outs <- daly_outs %>%
  pivot_longer(cols = starts_with("daly_outs_"), names_to = "type", names_prefix = "daly_outs_", values_to = "daly_outs") %>%
  mutate(type = factor(type, levels = c("nouptk", "nocomp", "fail", "succ")))

png(here("plots", "02_daly_outs.png"), width = 8, height = 6, units = "in", res = 500)
ggplot() +
  facet_wrap(~type, scales = "free_x", labeller = labeller(type = c("nouptk" = "Non-uptake", "nocomp" = "Non-completion", "fail" = "Treatment failure/relapse", "succ" = "Successful treatment"))) +
  geom_histogram(data = daly_outs, aes(x = daly_outs), bins = 10, colour = "#FFFFFF", fill = "#006D77") +
  scale_y_continuous(expand = expansion(mult = c(0.01, 0.01))) +
  scale_x_continuous(labels = scales::number_format(accuracy = 0.1), breaks = scales::pretty_breaks(n = 4), expand = expansion(mult = c(0.06, 0.06))) +
  labs(x = "DALYs", y = "Count", subtitle = "Distribution of treatment outcome DALYs") +
  theme_light() +
  theme(text = element_text(family = "Open Sans"), axis.text.x = element_text(angle = 45, hjust = 1))
dev.off()
rm(daly_outs)
