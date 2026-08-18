#----------------------------------------------------------------#
#  RxBM:                                                         #
#  Script: 01_rlps.R                                             #
#  Evaluating relapse probabilities                              #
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

# 1. Data ======
df <- import(here("data", "fail", "shortrx.csv")) %>%
  filter(dur < 7) %>%
  filter(str_detect(as.character(reg), "^[^/]*R[^/]*(/[^/]*R[^/]*)*$")) %>% # Rifampicin-containing regimens throughout
  filter(str_detect(as.character(reg), "Z")) %>% # Pyrazinamide-containing regimens anywhere
  select(dur, pop, rlps = rlps_pct)

# 2. Overall curve ======
# 2.1 Generalised linear model with quasibinomial family
fit <- glm(rlps ~ dur, family = quasibinomial(link = "logit"), weights = pop, data = df)
fit_df <- data.frame(dur = seq(0, 7, by = 0.1))
pred <- predict(fit, fit_df, type = "link", se.fit = TRUE)
fit_df$fit <- plogis(pred$fit)
fit_df$lo  <- plogis(pred$fit - 1.96 * pred$se.fit)
fit_df$hi  <- plogis(pred$fit + 1.96 * pred$se.fit)
fit_df$group <- "all"
rm(pred)

# 2.2 Relapse probabilities by treatment duration
png(here("plots", "01_rlps_all.png"), width = 8, height = 6, units = "in", res = 500)
ggplot() +
  geom_line(data = fit_df, aes(x = dur, y = fit, colour = group), linewidth = 0.8) +
  geom_ribbon(data = fit_df, aes(x = dur, ymin = lo, ymax = hi, fill = group), alpha = 0.2) +
  geom_point(data = df, aes(x = dur, y = rlps), shape = 2, size = 2) +
  scale_colour_manual(breaks = c("all"), values = c(all = "#006d77"), labels = c(all = "Overall")) +
  scale_fill_manual(breaks = c("all"), values = c(all = "#006d77"), labels = c(all = "Overall")) +
  scale_y_continuous(labels = scales::percent_format(accuracy = 1), breaks = seq(0, 1, 0.1), expand = expansion(mult = c(0.01, 0.01))) +
  scale_x_continuous(breaks = seq(0, 6, 1), expand = expansion(mult = c(0.01, 0.01))) +
  coord_cartesian(ylim = c(0, 1), xlim = c(0, 6)) +
  labs(x = "Treatment duration (months)", y = "Relapse (%)", colour = "Treatment-need group", fill = "Treatment-need group",
       subtitle = "Treatment-need group distribution: Unknown") +
  theme_light() +
  theme(text = element_text(family = "Open Sans"), legend.position = "bottom")
dev.off()

# 3. Individual curves =====
# 3.1 Function to calibrate relapse probabilities per treatment-need group
source(here("scripts", "func", "00_rxneeds.R"))

# 3.2 Exploratory curves for each treatment-need group
prop_htt <- 0.23 # Chang et al. 2024
prop_mtt <- 0.53 # Chang et al. 2024
groups <- rxneeds(fit, prop_htt, prop_mtt)

png(here("plots", "01_rlps_groups.png"), width = 8, height = 6, units = "in", res = 500)
ggplot() +
  geom_line(data = groups$curves, aes(x = dur, y = fit, colour = group), linewidth = 0.8) +
  scale_colour_manual(breaks = c("htt", "mtt", "ett"), values = c(htt = "#6A040F", mtt = "#DC2F02", ett = "#FAA307"),
                      labels = c(htt = "Harder-to-treat", mtt = "Moderately-harder-to-treat", ett = "Easier-to-treat")) +
  scale_y_continuous(labels = scales::percent_format(accuracy = 1), breaks = seq(0, 1, 0.1), expand = expansion(mult = c(0.01, 0.01))) +
  scale_x_continuous(breaks = seq(0, 6, 1), expand = expansion(mult = c(0.01, 0.01))) +
  coord_cartesian(ylim = c(0, 1), xlim = c(0, 6)) +
  labs(x = "Treatment duration (months)", y = "Relapse (%)", colour = "Treatment-need group",
       subtitle = paste0("Treatment-need group distribution: HTT = ", scales::percent(groups$weights["htt"]), "; MTT = ", scales::percent(groups$weights["mtt"]), "; ETT = ", scales::percent(groups$weights["ett"]))) +
  theme_light() +
  theme(text = element_text(family = "Open Sans"), legend.position = "bottom")
dev.off()
