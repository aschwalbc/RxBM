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

pb_total <- length(dist_ids) * sum(ifelse(bm_ids == 0, 1, length(sen_ids)))
pb <- progress_bar$new(total = pb_total)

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

# 2. Plot ======
png(here("plots", "fail.png"), width = 9, height = 6, units = "in", res = 500)
ggplot() +
  geom_point(data = filter(res, sc == "bm"), aes(x = sen + 2.5, y = val, colour = bm), size = 1.5) +
  geom_line(data = res, aes(x = sen + 2.5, y = val, colour = bm)) +
  geom_ribbon(data = res, aes(x = sen + 2.5, y = val, ymin = lo, ymax = hi, fill = bm), alpha = 0.15) +
  geom_hline(data = filter(res, sc == "nobm"), aes(yintercept = val), inherit.aes = FALSE, linetype = "solid", colour = "#D39DF9") +
  geom_rect(data = filter(res, sc == "nobm"), aes(xmin = 50, xmax = 100, ymin = lo, ymax = hi), inherit.aes = FALSE, fill = "#D39DF9", alpha = 0.15) +
  scale_y_continuous(breaks = seq(0, 135, 10), limit = c(0, 135), expand = c(0, 0)) +
  scale_x_continuous(breaks = seq(50, 100, 5), labels = seq(50, 100, 5), limit = c(50, 100), expand = c(0, 0)) +
  coord_cartesian(xlim = c(50, 100), ylim = c(0, 135)) +
  labs(x = "BM sensitivity (%)", y = "Treatment failures", colour = NULL, fill = NULL) +
  theme_bw() +
  theme(text = element_text(family = "Open Sans"), panel.grid.minor = element_blank(), legend.position = "bottom")
dev.off()
