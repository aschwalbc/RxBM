#----------------------------------------------------------------#
#  RxBM:                                                         #
#  Script: 00_fail.R                                             #
#  Evaluating probabilities of unfavourable outcomes             #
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
# 1.1 Import data
shortrx <- import(here("data", "fail", "shortrx.csv"))
survrx <- import(here("data", "fail", "survrx.csv"))

# 1.2 Short treatment data
short_df <- shortrx %>%
  filter(dur < 8) %>%
  filter(str_detect(as.character(reg), "^[^/]*R[^/]*(/[^/]*R[^/]*)*$")) %>% # Rifampicin-containing regimens throughout
  mutate(type = "fail") %>%
  select(dur, pop, fail = rlps_pct, type)

# 1.3 Survival data
surv_df <- survrx %>%
  filter(dx == "all") %>%
  mutate(dur = 0) %>%
  mutate(type = "mort") %>%
  select(dur, pop, fail, type)

# 1.4 Combine data
df <- bind_rows(short_df, surv_df)
rm(list = setdiff(ls(), "df"))

# 2. Fit ======
# 2.1 Generalised linear model with quasibinomial family
fit <- glm(fail ~ dur, family = quasibinomial(link = "logit"), weights = pop, data = df)
pred_df <- data.frame(dur = seq(0, 10, length.out = 100))
pred <- predict(fit, pred_df, type = "link", se.fit = TRUE)
pred_df$fit <- plogis(pred$fit)
pred_df$lo  <- plogis(pred$fit - 1.96 * pred$se.fit)
pred_df$hi  <- plogis(pred$fit + 1.96 * pred$se.fit)

# 2.2 Extend to other treatment needs
rxn6 <- pred_df %>%
  mutate(rxn = "rxn6m")

rxn4 <- pred_df %>%
  mutate(rxn = "rxn4m") %>%
  mutate(dur = dur - 2) %>%
  filter(dur >= 0)

rxn2 <- pred_df %>%
  mutate(rxn = "rxn2m") %>%
  mutate(dur = dur - 4) %>%
  filter(dur >= 0)

pred_df <- bind_rows(rxn6, rxn4, rxn2)
rm(rxn6, rxn4, rxn2, pred)

# 3. Plots ======
# 3.1 Proportion with unfavourable outcomes by treatment duration
png(here("plots", "unfouts.png"), width = 8, height = 6, units = "in", res = 500)
ggplot() +
  geom_point(data = df, aes(x = dur, y = fail, shape = type), size = 2) +
  geom_line(data = filter(pred_df, rxn == "rxn6m"), aes(x = dur, y = fit), colour = "#DE0A26") +
  geom_ribbon(data = filter(pred_df, rxn == "rxn6m"), aes(x = dur, ymin = lo, ymax = hi), fill = "#DE0A26", alpha = 0.2) +
  scale_shape_manual(values = c(mort = 4, fail = 2), breaks = c("mort", "fail"), labels = c("Mortality", "Relapse")) +
  scale_y_continuous(labels = scales::percent_format(accuracy = 1), breaks = seq(0, 1, 0.1), expand = expansion(mult = c(0.01, 0.01))) +
  scale_x_continuous(breaks = seq(0, 7, 1), expand = expansion(mult = c(0.01, 0.01))) +
  coord_cartesian(ylim = c(0, 0.85), xlim = c(0, 7)) +
  labs(x = "Treatment duration (months)", y = "Proportion with unfavourable outcomes", shape = "Outcome") +
  theme_light() +
  theme(text = element_text(family = "Open Sans"), legend.position = "bottom")
dev.off()

# 3.2 Proportion with unfavourable outcomes by treatment duration and phenotype
png(here("plots", "unfouts_type.png"), width = 8, height = 6, units = "in", res = 500)
ggplot() +
  geom_point(data = df, aes(x = dur, y = fail, shape = type), size = 2) +
  geom_line(data = pred_df, aes(x = dur, y = fit, colour = rxn)) +
  geom_ribbon(data = pred_df, aes(x = dur, ymin = lo, ymax = hi, fill = rxn), alpha = 0.2) +
  scale_shape_manual(values = c(mort = 4, fail = 2), breaks = c("mort", "fail"), labels = c("Mortality", "Relapse")) +
  scale_colour_manual(values = c("rxn6m" = "#DE0A26", "rxn4m" = "#F9A825", "rxn2m" = "#1E88E5"),
                      breaks = c("rxn6m", "rxn4m", "rxn2m"), labels = c("6 months", "4 months", "2 months")) +
  scale_fill_manual(values = c("rxn6m" = "#DE0A26", "rxn4m" = "#F9A825", "rxn2m" = "#1E88E5"),
                    breaks = c("rxn6m", "rxn4m", "rxn2m"), labels = c("6 months", "4 months", "2 months")) +
  scale_y_continuous(labels = scales::percent_format(accuracy = 1), breaks = seq(0, 1, 0.1), expand = expansion(mult = c(0.01, 0.01))) +
  scale_x_continuous(breaks = seq(0, 7, 1), expand = expansion(mult = c(0.01, 0.01))) +
  coord_cartesian(ylim = c(0, 0.85), xlim = c(0, 7)) +
  labs(x = "Treatment duration (months)", y = "Proportion with unfavourable outcomes",
       colour = "Treatment needs", fill = "Treatment needs", shape = "Outcome") +
  theme_light() +
  theme(text = element_text(family = "Open Sans"), legend.position = "bottom")
dev.off()

# 4. Tables ======
# 4.1 Predicted probabilities of unfavourable outcomes by treatment duration
tab_rxn6 <- data.frame(dur = 0:10) %>%
  mutate(val = predict(fit, newdata = ., type = "response")) %>%
  mutate(lo = predict(fit, newdata = ., type = "link") - 1.96 * predict(fit, newdata = ., type = "link", se.fit = TRUE)$se.fit) %>%
  mutate(hi = predict(fit, newdata = ., type = "link") + 1.96 * predict(fit, newdata = ., type = "link", se.fit = TRUE)$se.fit) %>%
  mutate(lo = plogis(lo), hi = plogis(hi)) %>%
  mutate(rxn = "rxn6m")

tab_rxn4 <- tab_rxn6 %>%
  mutate(dur = dur - 2) %>%
  filter(dur >= 0) %>%
  mutate(rxn = "rxn4m")

tab_rxn2 <- tab_rxn6 %>%
  mutate(dur = dur - 4) %>%
  filter(dur >= 0) %>%
  mutate(rxn = "rxn2m")

tab <- bind_rows(tab_rxn6, tab_rxn4, tab_rxn2) %>%
  select(rxn, dur, val, lo, hi) %>%
  filter(dur %in% c(0, 2, 4, 6)) %>%
  mutate(dur = as.character(dur)) %>%
  mutate(dur = case_when(dur == "0" ~ "dur0m", dur == "2" ~ "dur2m",
                         dur == "4" ~ "dur4m", dur == "6" ~ "dur6m"))
rm(tab_rxn6, tab_rxn4, tab_rxn2)
export(tab, here("data", "fail", "fail.csv"))
