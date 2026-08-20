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
