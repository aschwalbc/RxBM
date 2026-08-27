#----------------------------------------------------------------#
#  RxBM:                                                         #
#  Script: 00_rxouts.R                                           #
#  Illustrative treatment failure curve                          #
#  Code by Alvaro Schwalb (alvaro.schwalb@lshtm.ac.uk)           #
#----------------------------------------------------------------#

# Packages
suppressPackageStartupMessages({
  library(here)
  library(tidyverse)
})

# Settings
options(scipen = 999)
options(digits = 3)
rm(list = ls())

# 1. Illustrative curve ======
floor <- 0.03
start <- 0.95
rate  <- 0.50

fit_df <- data.frame(dur = seq(0, 8, by = 0.05)) %>%
  mutate(fit = floor + (start - floor) * exp(-rate * dur))

# 1.2 Curve of failure by treatment duration
png(here("plots", "00_rxouts_all.png"), width = 8, height = 6, units = "in", res = 500)
ggplot() +
  geom_line(data = fit_df, aes(x = dur, y = fit), colour = "#6A040F", linewidth = 1) +
  scale_y_continuous(labels = scales::percent_format(accuracy = 1), breaks = seq(0, 1, 0.1), expand = expansion(mult = c(0.01, 0.01))) +
  scale_x_continuous(breaks = seq(0, 8, 1), expand = expansion(mult = c(0.01, 0.01))) +
  coord_cartesian(ylim = c(0, 1), xlim = c(0, 8)) +
  labs(x = "Treatment duration (months)", y = "Failure/Relapse (%)") +
  theme_light() +
  theme(text = element_text(family = "Open Sans"))
dev.off()

# 2. Curves by treatment-need group ======
shift_mtt <- 2
shift_ett <- 4

groups_df <- bind_rows(
  data.frame(dur = seq(0, 8, by = 0.05), group = "htt") %>%
    mutate(fit = floor + (start - floor) * exp(-rate * dur)),
  data.frame(dur = seq(0, 8, by = 0.05), group = "mtt") %>%
    mutate(fit = floor + (start - floor) * exp(-rate * (dur + shift_mtt))),
  data.frame(dur = seq(0, 8, by = 0.05), group = "ett") %>%
    mutate(fit = floor + (start - floor) * exp(-rate * (dur + shift_ett)))
)

# 2.2 Curves of failure by treatment duration and treatment-need group
png(here("plots", "00_rxouts_groups.png"), width = 8, height = 6, units = "in", res = 500)
ggplot() +
  geom_line(data = groups_df, aes(x = dur, y = fit, colour = group), linewidth = 1) +
  scale_colour_manual(breaks = c("htt", "mtt", "ett"), values = c(htt = "#6A040F", mtt = "#DC2F02", ett = "#FAA307"),
                      labels = c(htt = "Harder-to-treat", mtt = "Moderately-harder-to-treat", ett = "Easier-to-treat")) +
  scale_y_continuous(labels = scales::percent_format(accuracy = 1), breaks = seq(0, 1, 0.1), expand = expansion(mult = c(0.01, 0.01))) +
  scale_x_continuous(breaks = seq(0, 8, 1), expand = expansion(mult = c(0.01, 0.01))) +
  coord_cartesian(ylim = c(0, 1), xlim = c(0, 8)) +
  labs(x = "Treatment duration (months)", y = "Failure/Relapse (%)") +
  theme_light() +
  theme(text = element_text(family = "Open Sans"), legend.position = "none")
dev.off()
