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
  select(dur, pop, fail = rlps_pct)

# 1.3 Survival data
surv_df <- survrx %>%
  filter(dx == "all") %>%
  mutate(dur = 0) %>%
  select(dur, pop, fail)

# 1.4 Combine data
df <- bind_rows(short_df, surv_df)
rm(list = setdiff(ls(), "df"))

# 2. Fit ======
# 2.1 Generalised linear model with quasibinomial family
fit <- glm(fail ~ dur, family = quasibinomial(link = "logit"), weights = pop, data = df)
pred_df <- data.frame(dur = seq(0, 7, length.out = 100))
pred <- predict(fit, pred_df, type = "link", se.fit = TRUE)
pred_df$fit <- plogis(pred$fit)
pred_df$lo  <- plogis(pred$fit - 1.96 * pred$se.fit)
pred_df$hi  <- plogis(pred$fit + 1.96 * pred$se.fit)

# 3. Plots ======
# 3.0 Labels
label <- data.frame(dur = 0:7)
label$fit <- predict(fit, newdata = label, type = "response")
label$lab <- scales::percent(label$fit, accuracy = 0.1)

# 3.1 Proportion with unfavourable outcomes by treatment duration
png(here("plots", "fail.png"), width = 8, height = 6, units = "in", res = 500)
ggplot() +
  geom_point(data = df, aes(x = dur, y = fail), shape = 1, size = 4) +
  geom_line(data = pred_df, aes(x = dur, y = fit), colour = "#DE0A26") +
  geom_ribbon(data = pred_df, aes(x = dur, ymin = lo, ymax = hi), fill = "#DE0A26", alpha = 0.2) +
  geom_text(data = label, aes(x = dur, label = lab), y = 0.9, fontface = "bold", size = 3.5) +
  scale_y_continuous(labels = scales::percent_format(accuracy = 1), breaks = seq(0, 1, by = 0.1), expand = c(0.005, 0.005)) +
  scale_x_continuous(breaks = seq(0, 7, by = 1), expand = c(0.03, 0.03)) +
  coord_cartesian(xlim = c(0, 7), ylim = c(0, 1)) +
  labs(x = "Treatment duration (months)", y = "Proportion with unfavourable outcomes") +
  theme_linedraw() +
  theme(text = element_text(family = "Open Sans"))
dev.off()

# 4. Tables ======
# 4.1 Predicted probabilities of unfavourable outcomes by treatment duration
tab <- data.frame(dur = 0:7) %>%
  mutate(fail = predict(fit, newdata = ., type = "response")) %>%
  mutate(lo = predict(fit, newdata = ., type = "link") - 1.96 * predict(fit, newdata = ., type = "link", se.fit = TRUE)$se.fit) %>%
  mutate(hi = predict(fit, newdata = ., type = "link") + 1.96 * predict(fit, newdata = ., type = "link", se.fit = TRUE)$se.fit) %>%
  mutate(lo = plogis(lo), hi = plogis(hi))
