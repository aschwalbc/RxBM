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
source(here("scripts", "02_tree.R"))
probs <- import(here("data", "probs", "probs.Rdata"))
bm_labs <- c("0" = "NoBM.6", "1" = "BM.246", "2" = "BM..46", "3" = "BM.2.6")

# 1. Run scenarios ======
fail <- tibble()

bm_ids <- c(0, 1, 2, 3)
dist_ids <- seq(5, 75, by = 10)
sen_ids <- seq(50, 95, by = 5)

pb <- progress_bar$new(total = length(dist_ids) * sum(ifelse(bm_ids == 0, 1, length(sen_ids))))

for (bm_id in bm_ids) {
  for (dist_id in dist_ids) {
    if (bm_id == 0) {
      pb$tick()
      tmp <- tree(prob = probs, num = 1000, bm = bm_id, dist = dist_id) %>%
        filter(to == "fail") %>%
        summarise(across(starts_with("run"), sum)) %>%
        pivot_longer(cols = starts_with("run"), names_to = "run", values_to = "fail") %>%
        mutate(sc = "nobm", bm = bm_labs[as.character(bm_id)], sen = 50, dist = dist_id, run = as.numeric(str_remove(run, "run"))) %>%
        select(sc, bm, sen, dist, run, fail)

      fail <- bind_rows(fail, tmp)
    } else {
      for (sen_id in sen_ids) {
        pb$tick()
        tmp <- tree(prob = probs, num = 1000, bm = bm_id, sen = sen_id, dist = dist_id) %>%
          filter(to == "fail") %>%
          summarise(across(starts_with("run"), sum)) %>%
          pivot_longer(cols = starts_with("run"), names_to = "run", values_to = "fail") %>%
          mutate(sc = "bm", bm = bm_labs[as.character(bm_id)], sen = sen_id, dist = dist_id, run = as.numeric(str_remove(run, "run"))) %>%
          select(sc, bm, sen, dist, run, fail)

        fail <- bind_rows(fail, tmp)
      }
    }
  }
}

res <- fail %>%
  group_by(sc, bm, sen, dist) %>%
  summarise(val = median(fail), lo = quantile(fail, 0.025), hi = quantile(fail, 0.975))
rm(list = setdiff(ls(), "res"))

# 2. Plots ======
dist_ids <- seq(5, 75, by = 10)
sen_ids <- seq(50, 95, by = 5)

# 2.1 Failures varying by BM sensitivity across phenotype distributions
# 2.1.1 Single selected phenotype distribution
dist_id <- dist_ids[2]

png(here("plots", "fail_dist.png"), width = 9, height = 6, units = "in", res = 500)
ggplot() +
  geom_point(data = filter(res, dist == dist_id & sc == "bm"), aes(x = sen + 2.5, y = val / 1e3, colour = bm), size = 1.5) +
  geom_line(data = filter(res, dist == dist_id), aes(x = sen + 2.5, y = val / 1e3, colour = bm)) +
  geom_ribbon(data = filter(res, dist == dist_id), aes(x = sen + 2.5, y = val / 1e3, ymin = lo / 1e3, ymax = hi / 1e3, fill = bm), alpha = 0.15) +
  geom_hline(data = filter(res, dist == dist_id & sc == "nobm"), aes(yintercept = val / 1e3), inherit.aes = FALSE, linetype = "solid", colour = "#D39DF9") +
  geom_rect(data = filter(res, dist == dist_id & sc == "nobm"), aes(xmin = 50, xmax = 100, ymin = lo / 1e3, ymax = hi / 1e3), inherit.aes = FALSE, fill = "#D39DF9", alpha = 0.15) +
  scale_y_continuous(labels = scales::percent_format(accuracy = 1), breaks = seq(0, 0.15, by = 0.01), limits = c(0, 0.15), expand = c(0, 0)) +
  scale_x_continuous(breaks = seq(50, 100, 5), labels = seq(50, 100, 5), limit = c(50, 100), expand = c(0, 0)) +
  coord_cartesian(xlim = c(50, 100), ylim = c(0, 0.15)) +
  labs(title = "Treatment failures by BM sensitivity",
       subtitle = paste0("Of a population of 1000; treatment-need distribution = 20:", 80 - dist_id, ":", sprintf("%02d", dist_id)),
       x = "BM sensitivity (%)", y = "Treatment failures (%)", colour = NULL, fill = NULL) +
  theme_bw() +
  theme(text = element_text(family = "Open Sans"), panel.grid.minor = element_blank(), legend.position = "bottom")
dev.off()

# 2.1.2 All phenotype distributions
png(here("plots", "fail_dist_all.png"), width = 14, height = 8, units = "in", res = 500)
ggplot() +
  geom_point(data = filter(res, sc == "bm"), aes(x = sen + 2.5, y = val / 1e3, colour = bm), size = 1.2) +
  geom_line(data = res, aes(x = sen + 2.5, y = val / 1e3, colour = bm)) +
  geom_ribbon(data = res, aes(x = sen + 2.5, y = val / 1e3, ymin = lo / 1e3, ymax = hi / 1e3, fill = bm), alpha = 0.12) +
  geom_hline(data = filter(res, sc == "nobm"), aes(yintercept = val / 1e3), inherit.aes = FALSE, linetype = "solid", colour = "#D39DF9") +
  geom_rect(data = filter(res, sc == "nobm"), aes(xmin = 50, xmax = 100, ymin = lo / 1e3, ymax = hi / 1e3), inherit.aes = FALSE, fill = "#D39DF9", alpha = 0.12) +
  scale_y_continuous(labels = scales::percent_format(accuracy = 1), breaks = seq(0, 0.15, by = 0.01), limits = c(0, 0.15), expand = c(0, 0)) +
  scale_x_continuous(breaks = seq(50, 100, 10), labels = seq(50, 100, 10), limit = c(50, 100), expand = c(0, 0)) +
  coord_cartesian(xlim = c(50, 100), ylim = c(0, 0.15)) +
  facet_wrap(~ dist, ncol = 4,
             labeller = as_labeller(function(x) paste0("20:", 80 - as.numeric(x), ":", sprintf("%02d", as.numeric(x))))) +
  labs(title = "Treatment failures by BM sensitivity",
       subtitle = "Of a population of 1000; faceted by treatment-need distribution",
       x = "BM sensitivity (%)", y = "Treatment failures (%)", colour = NULL, fill = NULL) +
  theme_bw() +
  theme(text = element_text(family = "Open Sans"), panel.grid.minor = element_blank(), legend.position = "bottom")
dev.off()

# 2.2 Failures varying by phenotype distribution across BM sensitivities
# 2.2.1 Single selected BM sensitivity
sen_id <- sen_ids[8]

png(here("plots", "fail_sen.png"), width = 9, height = 6, units = "in", res = 500)
ggplot() +
  geom_point(data = filter(res, (sc == "bm" & sen == sen_id)), aes(x = dist, y = val / 1e3, colour = bm), size = 1.5) +
  geom_line(data = filter(res, (sc == "bm" & sen == sen_id) | (sc == "nobm" & sen == 50)), aes(x = dist, y = val / 1e3, colour = bm)) +
  geom_ribbon(data = filter(res, (sc == "bm" & sen == sen_id) | (sc == "nobm" & sen == 50)), aes(x = dist, y = val / 1e3, ymin = lo / 1e3, ymax = hi / 1e3, fill = bm), alpha = 0.15) +
  scale_y_continuous(labels = scales::percent_format(accuracy = 1), breaks = seq(0, 0.15, by = 0.01), limits = c(0, 0.15), expand = c(0, 0)) +
  scale_x_continuous(breaks = seq(5, 75, 10), labels = seq(5, 75, 10), limit = c(5, 75), expand = c(0, 0)) +
  coord_cartesian(xlim = c(5, 75), ylim = c(0, 0.15)) +
  labs(title = "Treatment failures by phenotype distribution",
       subtitle = paste0("Of a population of 1000; BM sensitivity = ", sen_id, "%"),
       x = "Distribution of 'easy' phenotype (%)", y = "Treatment failures (%)", colour = NULL, fill = NULL) +
  theme_bw() +
  theme(text = element_text(family = "Open Sans"), panel.grid.minor = element_blank(), legend.position = "bottom")
dev.off()

# 2.2.2 All BM sensitivities
df_sen_all <- filter(res, sc == "bm") %>% bind_rows(filter(res, sc == "nobm", sen == 50) %>% ungroup() %>% select(-sen) %>% tidyr::expand_grid(sen = sen_ids))

png(here("plots", "fail_sen_all.png"), width = 16, height = 8, units = "in", res = 500)
ggplot() +
  geom_point(data = filter(df_sen_all, sc == "bm"), aes(x = dist, y = val / 1e3, colour = bm), size = 1.2) +
  geom_line(data = df_sen_all, aes(x = dist, y = val / 1e3, colour = bm)) +
  geom_ribbon(data = df_sen_all, aes(x = dist, y = val / 1e3, ymin = lo / 1e3, ymax = hi / 1e3, fill = bm), alpha = 0.12) +
  scale_y_continuous(labels = scales::percent_format(accuracy = 1), breaks = seq(0, 0.15, by = 0.01), limits = c(0, 0.15), expand = c(0, 0)) +
  scale_x_continuous(breaks = seq(5, 75, 10), labels = seq(5, 75, 10), limit = c(5, 75), expand = c(0, 0)) +
  coord_cartesian(xlim = c(5, 75), ylim = c(0, 0.15)) +
  facet_wrap(~ sen, ncol = 5) +
  labs(title = "Treatment failures by phenotype distribution",
       subtitle = "Of a population of 1000; faceted by BM sensitivity",
       x = "Distribution of 'easy' phenotype (%)", y = "Treatment failures (%)", colour = NULL, fill = NULL) +
  theme_bw() +
  theme(text = element_text(family = "Open Sans"), panel.grid.minor = element_blank(), legend.position = "bottom")
dev.off()
