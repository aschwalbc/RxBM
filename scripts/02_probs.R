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
uids <- unique(import(here("data", "runs_rlps.Rdata"))$uid)

sens_base <- tibble(uid = uids)  %>%
  mutate(sens = runif(n(), min = 0.50, max = 0.55))

sens <- sens_base %>%
  crossing(bmsens = seq(0.50, 0.95, by = 0.05)) %>%
  mutate(sens = sens + (bmsens - 0.50)) %>%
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

# 2. Treatment completion ======
# 2.1 Random draws of treatment completion
uids <- unique(import(here("data", "runs_rlps.Rdata"))$uid)

rxcomp_base <- tibble(uid = uids)  %>%
  mutate(rxcomp = runif(n(), min = 0.80, max = 0.85))

rxcomp <- rxcomp_base %>%
  crossing(bmrxcomp = seq(0.80, 0.95, by = 0.05)) %>%
  mutate(rxcomp = rxcomp + (bmrxcomp - 0.80)) %>%
  mutate(bmrxcomp = sprintf("%.2f-%.2f", bmrxcomp, bmrxcomp + 0.05)) %>%
  select(uid, bmrxcomp, rxcomp) %>%
  arrange(bmrxcomp)
export(rxcomp, here("data", "runs_rxcomp.Rdata"))
rm(rxcomp_base, uids)

# 2.2 Exploratory plots of treatment completion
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
