#----------------------------------------------------------------#
#  RxBM:                                                         #
#  Script: 05_trnd.R                                             #
#  One-way sensitivity analysis                                  #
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

# 0. Data and functions ======
source(here("scripts", "func", "00_tree.R"))

num <- 1000
run <- "fit" # CHANGE HERE TO "fit" OR "ucsf"
sfx <- if (run == "ucsf") "_ucsf" else "_fit"
tag <- if (run == "ucsf") "[UCSF]" else ""
bms <- c("BM.2.6", "BM..46", "BM.246")

# 1. One-way sensitivity analysis ======
# 1.1 Estimates and ranges
rxouts_names <- c("htt_rx6", "htt_rx4", "htt_rx2", "mtt_rx6", "mtt_rx4", "mtt_rx2", "ett_rx6", "ett_rx4", "ett_rx2")
rxouts_base <- import(here("data", paste0("runs_rlps_base", sfx, ".Rdata")), trust = TRUE)
params_base <- c(list(prop_htt = 0.244, prop_mtt = 0.522, sens = 0.80, rxuptk = NULL, rxcomp = 0.90), as.list(rxouts_base))

trnd_range <- list(sens = c(lo = 0.50, hi = 1.00),
                   rxuptk = c(lo = 0.95, hi = 1.00),
                   rxcomp = c(lo = 0.80, hi = 1.00),
                   prop_mtt = c(lo = 0.05, hi = 0.75))
rm(rxouts_base)

run_tree <- function(bm, pt) {
  prob <- tree(bm = bm, num = num, prop_htt = pt$prop_htt, prop_mtt = pt$prop_mtt, prop_ett = NULL,
               sens = pt$sens, rxuptk = c("4m" = pt$rxuptk, "2m" = pt$rxuptk), rxcomp = c("4m" = pt$rxcomp, "2m" = pt$rxcomp), rxouts = unlist(pt[rxouts_names]))

  tibble(bm = bm,
         fails = prob %>% filter(to %in% c("fail", "nocomp", "nouptk")) %>% pull(val) %>% sum(),
         rlps = prob %>% filter(to == "fail") %>% pull(val) %>% sum())
}

# 1.2 Baseline and one-way parameter swings
base <- map_dfr(bms, run_tree, pt = params_base) %>%
  pivot_longer(c(fails, rlps), names_to = "metric", values_to = "val_base")

trnd <- map_dfr(bms, function(bm) {
  map_dfr(names(trnd_range), function(param) {
    map_dfr(c("lo", "hi"), function(level) {
      pt <- params_base
      pt[[param]] <- trnd_range[[param]][[level]]

      run_tree(bm, pt) %>%
        mutate(param = param, level = level)
    })
  })
})

# 1.3 Outcome comparison against baseline
trnd <- trnd %>%
  pivot_longer(c(fails, rlps), names_to = "metric", values_to = "val") %>%
  left_join(base, by = c("bm", "metric")) %>%
  mutate(vs_base = (val - val_base) / val_base)

# 1.4 Tornado plots
param_names <- c(sens = "BM sensitivity", rxuptk = "Treatment uptake", rxcomp = "Treatment completion", prop_mtt = "MTT distribution")

param_labs <- imap_chr(trnd_range, function(rng, param) {
  base_val <- params_base[[param]] %||% 0.95 # rxuptk NULL -> tree() default
  sprintf("%s<br><span style='font-size:7pt'>Base: %s<br>Range: %s - %s</span>", param_names[[param]], scales::percent(base_val),
          scales::percent(rng[["lo"]]), scales::percent(rng[["hi"]]))
})

metric_labs <- c(fails = "unfavourable outcomes", rlps = "relapses")
metric_file <- c(fails = "unfav", rlps = "rlps")
rows <- list(fails = c("rxuptk", "prop_mtt", "sens", "rxcomp"), rlps = c("rxuptk", "rxcomp", "prop_mtt", "sens")) # Bottom to top

for (m in names(metric_labs)) {

  data_m <- trnd %>%
    filter(metric == m) %>%
    select(bm, param, level, vs_base) %>%
    pivot_wider(names_from = level, values_from = vs_base) %>%
    mutate(param = factor(param, levels = rows[[m]]))

  points_m <- data_m %>%
    pivot_longer(cols = c(lo, hi), names_to = "level", values_to = "val") %>%
    mutate(bm = factor(bm, levels = bms),
           level = factor(level, levels = c("lo", "hi"), labels = c("Low value", "High value")))

  png(here("plots", paste0("05_tornado_", metric_file[m], sfx, ".png")), width = 9, height = 3.5, units = "in", res = 500)
  print(ggplot() +
          facet_wrap(~bm) +
          geom_segment(data = points_m, aes(x = param, xend = param, y = 0, yend = val, colour = level),
                       linewidth = 7) +
          geom_hline(yintercept = 0, linetype = "dashed", colour = "#333333") +
          coord_flip() +
          scale_colour_manual(values = c(`Low value` = "#83C5BE", `High value` = "#E29578"), name = NULL) +
          scale_x_discrete(labels = param_labs[levels(data_m$param)]) +
          scale_y_continuous(breaks = scales::breaks_pretty(), labels = scales::percent) +
          guides(colour = guide_legend(override.aes = list(linewidth = 4))) +
          labs(x = NULL, y = sprintf("Proportional change in %s vs. baseline parameters", metric_labs[[m]]),
               subtitle = trimws(paste("One-way sensitivity analysis", tag))) +
          theme_light() +
          theme(text = element_text(family = "Open Sans"), plot.subtitle = element_text(size = 10), axis.title.x = element_text(size = 10), axis.text.y = ggtext::element_markdown(hjust = 1),
                legend.position = "bottom", panel.spacing.x = unit(1.5, "lines"), plot.margin = margin(5.5, 14, 5.5, 5.5)))
  dev.off()
}
