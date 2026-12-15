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
set.seed(19640610)
rm(list = ls())

# 1. Data ======
df <- import(here("data", "rlps_bmrc.csv")) %>%
  filter(dur < 7) %>%
  filter(str_detect(as.character(reg), "^[^/]*R[^/]*(/[^/]*R[^/]*)*$")) %>% # Rifampicin-containing regimens throughout
  filter(str_detect(as.character(reg), "Z")) %>% # Pyrazinamide-containing regimens anywhere
  select(dur, pop, rlps = rlps_pct) %>%
  add_row(dur = 2, pop = 184, rlps = 0.2228) %>% # TRUNCATE RL, 41/184 (Paton et al. Lancet Infect Dis 2025)
  add_row(dur = 2, pop = 78, rlps = 0.1282) %>% # TRUNCATE RC, 10/78 (Paton et al. Lancet Infect Dis 2025)
  add_row(dur = 2, pop = 42, rlps = 0.1429) %>% # TRUNCATE PL, 6/42 (Paton et al. Lancet Infect Dis 2025)
  add_row(dur = 2, pop = 189, rlps = 0.1270) %>% # TRUNCATE BL, 24/189 (Paton et al. Lancet Infect Dis 2025)
  add_row(dur = 4, pop = 784, rlps = 0.0536) %>% # S31 P, 42/784 (Dorman et al. N Engl J Med 2021)
  add_row(dur = 4, pop = 791, rlps = 0.0898) %>% # S31 PM, 71/791 (Dorman et al. N Engl J Med 2021)
  add_row(dur = 4, pop = 186, rlps = 0.0538) %>% # RIFASHORT 1200mg R, 10/186 (Jindani et al. NEJM Evid 2023)
  add_row(dur = 4, pop = 186, rlps = 0.0645) %>% # RIFASHORT 1800mg R, 12/186 (Jindani et al. NEJM Evid 2023)
  add_row(dur = 4, pop = 694, rlps = 0.1628) %>% # OFLOTUB G, 113/694 (Merle et al. N Engl J Med 2014)
  add_row(dur = 4, pop = 568, rlps = 0.1215) %>% # REMoxTB M for E, 69/568 (Gillespie et al. N Engl J Med 2014)
  add_row(dur = 4, pop = 551, rlps = 0.1742) %>% # REMoxTB M for H, 96/551 (Gillespie et al. N Engl J Med 2014)
  add_row(dur = 4, pop = 165, rlps = 0.1758) # RIFAQUIN PM, 29/165 (Jindani et al. N Engl J Med 2014)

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
png(here("plots", "01_rlps_all_fit.png"), width = 8, height = 6, units = "in", res = 500)
ggplot() +
  geom_line(data = filter(fit_df, dur <= 2), aes(x = dur, y = fit, colour = group), linewidth = 0.8, linetype = "dashed", alpha = 0.2, show.legend = FALSE) +
  geom_ribbon(data = filter(fit_df, dur <= 2), aes(x = dur, ymin = lo, ymax = hi, fill = group), alpha = 0.05, show.legend = FALSE) +
  geom_line(data = filter(fit_df, dur >= 2), aes(x = dur, y = fit, colour = group), linewidth = 0.8) +
  geom_ribbon(data = filter(fit_df, dur >= 2), aes(x = dur, ymin = lo, ymax = hi, fill = group), alpha = 0.2) +
  geom_point(data = df, aes(x = dur, y = rlps), shape = 2, size = 2) +
  scale_colour_manual(breaks = c("all"), values = c(all = "#006D77"), labels = c(all = "Overall")) +
  scale_fill_manual(breaks = c("all"), values = c(all = "#006D77"), labels = c(all = "Overall")) +
  scale_y_continuous(labels = scales::percent_format(accuracy = 1), breaks = seq(0, 1, 0.1), expand = expansion(mult = c(0.01, 0.01))) +
  scale_x_continuous(breaks = seq(0, 6, 1), expand = expansion(mult = c(0.01, 0.01))) +
  coord_cartesian(ylim = c(0, 1), xlim = c(0, 6)) +
  labs(x = "Treatment duration (months)", y = "Relapse (%)", colour = "Treatment-need group", fill = "Treatment-need group",
       subtitle = "Treatment-need group distribution: Unknown") +
  theme_light() +
  theme(text = element_text(family = "Open Sans"), legend.position = "bottom")
dev.off()
rm(df, fit_df)

# 3. Individual curves =====
# 3.1 Function to calibrate relapse probabilities per treatment-need group
source(here("scripts", "func", "00_rxneeds.R"))

# 3.2 Exploratory curves for each treatment-need group
prop_htt <- 0.244 # Chang et al. 2024
prop_mtt <- 0.522 # Chang et al. 2024
groups <- rxneeds(fit, prop_htt, prop_mtt)
export(groups$outcomes, here("data", "runs_rlps_base_fit.Rdata"))
rm(prop_htt, prop_mtt)

trunc <- tibble(group = c("ett", "mtt", "htt"), rlps = c(10, 31, 24), pop = c(147, 161, 68)) %>% # TRUNCATE
  mutate(val = rlps / pop) %>%
  mutate(se = sqrt(val * (1 - val) / pop)) %>%
  mutate(lo = pmax(val - 1.96 * se, 0), hi = pmin(val + 1.96 * se, 1)) %>%
  select(group, val, lo, hi)

png(here("plots", "01_rlps_groups_fit.png"), width = 8, height = 6, units = "in", res = 500)
ggplot() +
  geom_line(data = filter(groups$curves, dur <= 2), aes(x = dur, y = fit, colour = group), linewidth = 0.8, linetype = "dashed", alpha = 0.2, show.legend = FALSE) +
  geom_line(data = filter(groups$curves, dur >= 2), aes(x = dur, y = fit, colour = group), linewidth = 0.8) +
  geom_errorbar(data = trunc, aes(x = 2, ymin = lo, ymax = hi, colour = group), width = 0.1, show.legend = FALSE) +
  geom_point(data = trunc, aes(x = 2, y = val, colour = group), size = 2, show.legend = FALSE) +
  scale_colour_manual(breaks = c("htt", "mtt", "ett"), values = c(htt = "#6A040F", mtt = "#DC2F02", ett = "#FAA307"),
                      labels = c(htt = "Harder-to-treat", mtt = "Moderately-harder-to-treat", ett = "Easier-to-treat")) +
  scale_y_continuous(labels = scales::percent_format(accuracy = 1), breaks = seq(0, 1, 0.1), expand = expansion(mult = c(0.01, 0.01))) +
  scale_x_continuous(breaks = seq(0, 6, 1), expand = expansion(mult = c(0.01, 0.01))) +
  coord_cartesian(ylim = c(0, 1), xlim = c(0, 6)) +
  labs(x = "Treatment duration (months)", y = "Relapse (%)", colour = "Treatment-need group",
       subtitle = paste0("Treatment-need group distribution: HTT = ", scales::percent(groups$weights["htt"]),
                         "; MTT = ", scales::percent(groups$weights["mtt"]), "; ETT = ", scales::percent(groups$weights["ett"]))) +
  theme_light() +
  theme(text = element_text(family = "Open Sans"), legend.position = "bottom")
dev.off()
rm(groups, trunc)

# 3.3 Relapse probabilities from S31 (UCSF data)
s31 <- import(here("data", "rlpscurve_ucsf.csv")) %>%
  select(dur = Tx_dur, group = RISK_GROUP, site = SITE_NAME, starts_with("relapse")) %>%
  filter(site == "All") %>%
  select(-site) %>%
  rename(val = relapse_med, lo = relapse_low, hi = relapse_high) %>%
  mutate(group = case_when(group == "Low risk" ~ "ett", group == "Moderate risk" ~ "mtt", group == "High risk" ~ "htt"))

png(here("plots", "01_rlps_groups_ucsf.png"), width = 8, height = 6, units = "in", res = 500)
ggplot() +
  geom_line(data = filter(s31, dur <= 60), aes(x = dur / 30, y = val, colour = group), linewidth = 0.8, linetype = "dashed", alpha = 0.2, show.legend = FALSE) +
  geom_ribbon(data = filter(s31, dur <= 60), aes(x = dur / 30, ymin = lo, ymax = hi, fill = group), alpha = 0.05, show.legend = FALSE) +
  geom_line(data = filter(s31, dur >= 60), aes(x = dur / 30, y = val, colour = group), linewidth = 0.8) +
  geom_ribbon(data = filter(s31, dur >= 60), aes(x = dur / 30, ymin = lo, ymax = hi, fill = group), alpha = 0.2) +
  scale_colour_manual(breaks = c("htt", "mtt", "ett"), values = c(htt = "#6A040F", mtt = "#DC2F02", ett = "#FAA307"),
                      labels = c(htt = "Harder-to-treat", mtt = "Moderately-harder-to-treat", ett = "Easier-to-treat")) +
  scale_fill_manual(breaks = c("htt", "mtt", "ett"), values = c(htt = "#6A040F", mtt = "#DC2F02", ett = "#FAA307"),
                    labels = c(htt = "Harder-to-treat", mtt = "Moderately-harder-to-treat", ett = "Easier-to-treat")) +
  scale_y_continuous(labels = scales::percent_format(accuracy = 1), breaks = seq(0, 1, 0.1), expand = expansion(mult = c(0.01, 0.01))) +
  scale_x_continuous(breaks = seq(0, 6, 1), expand = expansion(mult = c(0.01, 0.01))) +
  coord_cartesian(ylim = c(0, 1), xlim = c(0, 6)) +
  labs(x = "Treatment duration (months)", y = "Relapse (%)", colour = "Treatment-need group", fill = "Treatment-need group",
       subtitle = paste0("Treatment-need group distribution: HTT = 24.4%; MTT = 52.2%; ETT = 23.3%")) +
  theme_light() +
  theme(text = element_text(family = "Open Sans"), legend.position = "bottom")
dev.off()
rm(s31)

# 4. Treatment-need distribution =======
# 4.1 Random draws of treatment-need distribution
runs <- 1000
uids <- replicate(runs, paste0(sample(LETTERS, 12, replace = TRUE), collapse = ""))

dist_ucsf <- import(here("data", "dist_ucsf.csv")) %>%
  crossing(uid = uids) %>%
  mutate(prop = runif(n(), min = lo, max = hi)) %>%
  select(uid, group, prop) %>%
  pivot_wider(names_from = group, values_from = prop, names_prefix = "prop_") %>%
  mutate(total = prop_htt + prop_mtt + prop_ett, across(c(prop_htt, prop_mtt, prop_ett), ~ .x / total)) %>%
  select(uid, prop_htt, prop_mtt, prop_ett)
export(dist_ucsf, here("data", "runs_dist_ucsf.Rdata"))

dist_base <- tibble(uid = uids, prop_htt = runif(runs, min = 0.00, max = 0.10), prop_mtt = runif(runs, min = 0.00, max = 0.10))

htt <- dist_base %>%
  select(uid, prop_htt) %>%
  crossing(bmhtt = seq(0.00, 0.90, by = 0.10)) %>%
  mutate(prop_htt = prop_htt + bmhtt) %>%
  mutate(bmhtt = sprintf("%.2f-%.2f", bmhtt, bmhtt + 0.10)) %>%
  select(uid, bmhtt, prop_htt) %>%
  arrange(bmhtt)
export(htt, here("data", "runs_htt.Rdata"))

mtt <- dist_base %>%
  select(uid, prop_mtt) %>%
  crossing(bmmtt = seq(0.00, 0.90, by = 0.10)) %>%
  mutate(prop_mtt = prop_mtt + bmmtt) %>%
  mutate(bmmtt = sprintf("%.2f-%.2f", bmmtt, bmmtt + 0.10)) %>%
  select(uid, bmmtt, prop_mtt) %>%
  arrange(bmmtt)
export(mtt, here("data", "runs_mtt.Rdata"))

dist <- filter(htt, bmhtt == "0.20-0.30") %>%
  inner_join(filter(mtt, bmmtt %in% c("0.10-0.20", "0.20-0.30", "0.30-0.40", "0.40-0.50", "0.50-0.60", "0.60-0.70")), by = "uid", relationship = "one-to-many") %>%
  select(uid, dist_mtt = bmmtt, prop_htt, prop_mtt) %>%
  arrange(dist_mtt)
export(dist, here("data", "runs_dist_fit.Rdata"))
rm(dist_base, htt, mtt)

# 4.2 Relapse probabilities by treatment duration and treatment-need distribution
rlps_ucsf <- import(here("data", "rlps_ucsf.csv")) %>%
  crossing(tibble(uid = uids, u = runif(runs))) %>%
  mutate(rlps = if_else(u < 0.5, lo + (val - lo) * u / 0.5, val + (hi - val) * (u - 0.5) / 0.5)) %>%
  select(uid, group, dur, rlps) %>%
  pivot_wider(names_from = c(group, dur), values_from = rlps) %>%
  inner_join(dist_ucsf, by = "uid") %>%
  select(uid, prop_htt, prop_mtt, all_of(c("htt_rx6", "htt_rx4", "htt_rx2", "mtt_rx6", "mtt_rx4", "mtt_rx2", "ett_rx6", "ett_rx4", "ett_rx2")))
export(rlps_ucsf, here("data", "runs_rlps_ucsf.Rdata"))

rlps_base_ucsf <- import(here("data", "rlps_ucsf.csv")) %>%
  mutate(outs = paste0(group, "_", dur)) %>%
  select(outs, val) %>%
  pivot_wider(names_from = outs, values_from = val) %>%
  select(htt_rx6, htt_rx4, htt_rx2, mtt_rx6, mtt_rx4, mtt_rx2, ett_rx6, ett_rx4, ett_rx2)
export(rlps_base_ucsf, here("data", "runs_rlps_base_ucsf.Rdata"))

coefs <- MASS::mvrnorm(runs, coef(fit), vcov(fit)) %>% # Sampled intercept and slope per run
  as_tibble(.name_repair = ~ c("alpha", "beta")) %>%
  mutate(uid = uids, .before = 1)
export(coefs, here("data", "runs_coefs_fit.Rdata"))

dist <- inner_join(dist, coefs, by = "uid")

rlps <- dist %>%
  pmap_dfr(function(uid, dist_mtt, prop_htt, prop_mtt, alpha, beta) {
    rxneeds(fit, prop_htt, prop_mtt, coefs = c(alpha, beta))$outcomes %>%
      mutate(uid = uid, dist_mtt = dist_mtt, prop_htt = prop_htt, prop_mtt = prop_mtt)
  }) %>%
  select(uid, dist_mtt, prop_htt, prop_mtt, everything())
export(rlps, here("data", "runs_rlps_fit.Rdata"))

# 4.3 Exploratory curves per MTT distribution bracket
df <- dist %>%
  pmap_dfr(function(uid, dist_mtt, prop_htt, prop_mtt, alpha, beta) {
    rxneeds(fit, prop_htt, prop_mtt, coefs = c(alpha, beta))$curves %>%
      mutate(uid = uid, dist_mtt = dist_mtt, prop_htt = prop_htt, prop_mtt = prop_mtt)
  })  %>%
  mutate(mtt_min = as.numeric(sub("-.*", "", dist_mtt)), mtt_max = as.numeric(sub(".*-", "", dist_mtt)),
         label = paste0("HTT = 20-30%; MTT = ", sprintf("%02d-%02d%%", round(100 * mtt_min), round(100 * mtt_max)),
                        "; ETT = ", sprintf("%02d-%02d%%", round(100 * (1 - 0.30 - mtt_max)), round(100 * (1 - 0.20 - mtt_min))))) %>%
  group_by(label, dur, group) %>%
  summarise(val = median(fit), lo = quantile(fit, 0.025), hi = quantile(fit, 0.975), .groups = "drop")

trunc <- tibble(group = c("ett", "mtt", "htt"), rlps = c(10, 31, 24), pop = c(147, 161, 68)) %>% # TRUNCATE
  mutate(val = rlps / pop) %>%
  mutate(se = sqrt(val * (1 - val) / pop)) %>%
  mutate(lo = pmax(val - 1.96 * se, 0), hi = pmin(val + 1.96 * se, 1)) %>%
  select(group, val, lo, hi)

png(here("plots", "01_rlps_dist_fit.png"), width = 8, height = 6, units = "in", res = 500)
ggplot() +
  geom_line(data = filter(df, dur <= 2, label == "HTT = 20-30%; MTT = 50-60%; ETT = 10-30%"), aes(x = dur, y = val, colour = group), linewidth = 0.8, linetype = "dashed", alpha = 0.2, show.legend = FALSE) +
  geom_ribbon(data = filter(df, dur <= 2, label == "HTT = 20-30%; MTT = 50-60%; ETT = 10-30%"), aes(x = dur, ymin = lo, ymax = hi, fill = group), alpha = 0.05, show.legend = FALSE) +
  geom_line(data = filter(df, dur >= 2, label == "HTT = 20-30%; MTT = 50-60%; ETT = 10-30%"), aes(x = dur, y = val, colour = group), linewidth = 0.8) +
  geom_ribbon(data = filter(df, dur >= 2, label == "HTT = 20-30%; MTT = 50-60%; ETT = 10-30%"), aes(x = dur, ymin = lo, ymax = hi, fill = group), alpha = 0.2) +
  geom_errorbar(data = trunc, aes(x = 2, ymin = lo, ymax = hi, colour = group), width = 0.1, show.legend = FALSE) +
  geom_point(data = trunc, aes(x = 2, y = val, colour = group), size = 2, show.legend = FALSE) +
  scale_colour_manual(breaks = c("htt", "mtt", "ett"), values = c(htt = "#6A040F", mtt = "#DC2F02", ett = "#FAA307"),
                      labels = c(htt = "Harder-to-treat", mtt = "Moderately-harder-to-treat", ett = "Easier-to-treat")) +
  scale_fill_manual(breaks = c("htt", "mtt", "ett"), values = c(htt = "#6A040F", mtt = "#DC2F02", ett = "#FAA307"),
                    labels = c(htt = "Harder-to-treat", mtt = "Moderately-harder-to-treat", ett = "Easier-to-treat")) +
  scale_y_continuous(labels = scales::percent_format(accuracy = 1), breaks = seq(0, 1, 0.1), limits = c(0, 1), expand = expansion(mult = c(0.01, 0.01))) +
  scale_x_continuous(breaks = seq(0, 6, 1), expand = expansion(mult = c(0.01, 0.01))) +
  coord_cartesian(ylim = c(0, 1), xlim = c(0, 6)) +
  labs(x = "Treatment duration (months)", y = "Relapse (%)", colour = "Treatment-need group", fill = "Treatment-need group",
       subtitle = "Treatment-need group distribution: HTT = 20-30%; MTT = 50-60%; ETT = 20-30%") +
  theme_light() +
  theme(text = element_text(family = "Open Sans"), legend.position = "bottom")
dev.off()

png(here("plots", "01_rlps_dists_fit.png"), width = 9, height = 6, units = "in", res = 500)
ggplot() +
  facet_wrap(~label) +
  geom_line(data = filter(df, dur <= 2), aes(x = dur, y = val, colour = group), linewidth = 0.8, linetype = "dashed", alpha = 0.2, show.legend = FALSE) +
  geom_ribbon(data = filter(df, dur <= 2), aes(x = dur, ymin = lo, ymax = hi, fill = group), alpha = 0.05, show.legend = FALSE) +
  geom_line(data = filter(df, dur >= 2), aes(x = dur, y = val, colour = group), linewidth = 0.8) +
  geom_ribbon(data = filter(df, dur >= 2), aes(x = dur, ymin = lo, ymax = hi, fill = group), alpha = 0.2) +
  scale_colour_manual(breaks = c("htt", "mtt", "ett"), values = c(htt = "#6A040F", mtt = "#DC2F02", ett = "#FAA307"),
                      labels = c(htt = "Harder-to-treat", mtt = "Moderately-harder-to-treat", ett = "Easier-to-treat")) +
  scale_fill_manual(breaks = c("htt", "mtt", "ett"), values = c(htt = "#6A040F", mtt = "#DC2F02", ett = "#FAA307"),
                    labels = c(htt = "Harder-to-treat", mtt = "Moderately-harder-to-treat", ett = "Easier-to-treat")) +
  scale_y_continuous(labels = scales::percent_format(accuracy = 1), breaks = seq(0, 1, 0.2), limits = c(0, 1), expand = expansion(mult = c(0.01, 0.01))) +
  scale_x_continuous(breaks = seq(0, 6, 2), expand = expansion(mult = c(0.01, 0.01))) +
  labs(x = "Treatment duration (months)", y = "Relapse (%)", colour = "Treatment-need group", fill = "Treatment-need group",
       subtitle = "Relapse probabilities by MTT distribution") +
  theme_light() +
  theme(text = element_text(family = "Open Sans"), legend.position = "bottom")
dev.off()
