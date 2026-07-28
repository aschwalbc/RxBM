#----------------------------------------------------------------#
#  RxBM:                                                         #
#  Script: 01_probs.R                                            #
#  Defining decision tree structure and probabilities            #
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
set.seed(20260728)
rm(list = ls())

# 1. Probabilities ======
# 1.0 Node probabilities
# 1.0.1 Treatment need distribution
unc <- 0.05

rxn <- tibble(rxn = c("hard", "modt", "easy"), val = c(0.2, 0.6, 0.2)) %>%
  mutate(lo = val - unc, hi = val + unc) %>%
  mutate(lo = pmax(lo, 0), hi = pmin(hi, 1))

# 1.0.2 Sensitivity of the test
sens <- 0.8

# 1.0.3 Failure probabilities
fail <- import(here("data", "fail", "fail.csv")) %>%
  filter(dur != "0m")

# 1.1 Probability tables
prob <- tibble(from = character(), to = character()) %>%
  bind_rows(tibble(from = "root", to = "bms")) %>%
  bind_rows(tibble(from = "bms", to = unique(fail$rxn))) %>%
  bind_rows(expand_grid(from = unique(fail$rxn), to = unique(fail$dur))) %>%
  bind_rows(expand_grid(rxn = unique(fail$rxn), dur = unique(fail$dur), to  = c("succ", "fail")) %>%
              transmute(from = paste0(rxn, "_", dur), to))

# 1.2 Uncertainty draws
runs <- 100

for (run in seq_len(runs)) {
  run_id <- paste0("run", sprintf("%03d", run))
  prob[prob$from == "root" & prob$to == "bms", run_id] <- 1
  prob[prob$from == "bms" & prob$to == "hard", run_id] <- runif(1, min = rxn[rxn$rxn == "hard", ]$lo, max = rxn[rxn$rxn == "hard", ]$hi)
  prob[prob$from == "bms" & prob$to == "modt", run_id] <- runif(1, min = rxn[rxn$rxn == "modt", ]$lo, max = rxn[rxn$rxn == "modt", ]$hi)
  prob[prob$from == "bms" & prob$to == "easy", run_id] <- 1 - prob[prob$from == "bms" & prob$to == "hard", run_id] - prob[prob$from == "bms" & prob$to == "modt", run_id]
  prob[prob$from == "hard" & prob$to == "6m", run_id] <- runif(1, min = sens, max = sens + unc)
  prob[prob$from == "hard" & prob$to == "4m", run_id] <- (1 - prob[prob$from == "hard" & prob$to == "6m", run_id]) / 2
  prob[prob$from == "hard" & prob$to == "2m", run_id] <- (1 - prob[prob$from == "hard" & prob$to == "6m", run_id]) / 2
  prob[prob$from == "modt" & prob$to == "4m", run_id] <- runif(1, min = sens, max = sens + unc)
  prob[prob$from == "modt" & prob$to == "6m", run_id] <- (1 - prob[prob$from == "modt" & prob$to == "4m", run_id]) / 2
  prob[prob$from == "modt" & prob$to == "2m", run_id] <- (1 - prob[prob$from == "modt" & prob$to == "4m", run_id]) / 2
  prob[prob$from == "easy" & prob$to == "2m", run_id] <- runif(1, min = sens, max = sens + unc)
  prob[prob$from == "easy" & prob$to == "4m", run_id] <- (1 - prob[prob$from == "easy" & prob$to == "2m", run_id]) / 2
  prob[prob$from == "easy" & prob$to == "6m", run_id] <- (1 - prob[prob$from == "easy" & prob$to == "2m", run_id]) / 2
  prob[prob$from == "hard_2m" & prob$to == "fail", run_id] <- runif(1, min = fail[fail$rxn == "hard" & fail$dur == "2m", ]$lo, max = fail[fail$rxn == "hard" & fail$dur == "2m", ]$hi)
  prob[prob$from == "hard_2m" & prob$to == "succ", run_id] <- 1 - prob[prob$from == "hard_2m" & prob$to == "fail", run_id]
  prob[prob$from == "hard_4m" & prob$to == "fail", run_id] <- runif(1, min = fail[fail$rxn == "hard" & fail$dur == "4m", ]$lo, max = fail[fail$rxn == "hard" & fail$dur == "4m", ]$hi)
  prob[prob$from == "hard_4m" & prob$to == "succ", run_id] <- 1 - prob[prob$from == "hard_4m" & prob$to == "fail", run_id]
  prob[prob$from == "hard_6m" & prob$to == "fail", run_id] <- runif(1, min = fail[fail$rxn == "hard" & fail$dur == "6m", ]$lo, max = fail[fail$rxn == "hard" & fail$dur == "6m", ]$hi)
  prob[prob$from == "hard_6m" & prob$to == "succ", run_id] <- 1 - prob[prob$from == "hard_6m" & prob$to == "fail", run_id]
  prob[prob$from == "modt_2m" & prob$to == "fail", run_id] <- runif(1, min = fail[fail$rxn == "modt" & fail$dur == "2m", ]$lo, max = fail[fail$rxn == "modt" & fail$dur == "2m", ]$hi)
  prob[prob$from == "modt_2m" & prob$to == "succ", run_id] <- 1 - prob[prob$from == "modt_2m" & prob$to == "fail", run_id]
  prob[prob$from == "modt_4m" & prob$to == "fail", run_id] <- runif(1, min = fail[fail$rxn == "modt" & fail$dur == "4m", ]$lo, max = fail[fail$rxn == "modt" & fail$dur == "4m", ]$hi)
  prob[prob$from == "modt_4m" & prob$to == "succ", run_id] <- 1 - prob[prob$from == "modt_4m" & prob$to == "fail", run_id]
  prob[prob$from == "modt_6m" & prob$to == "fail", run_id] <- runif(1, min = fail[fail$rxn == "modt" & fail$dur == "6m", ]$lo, max = fail[fail$rxn == "modt" & fail$dur == "6m", ]$hi)
  prob[prob$from == "modt_6m" & prob$to == "succ", run_id] <- 1 - prob[prob$from == "modt_6m" & prob$to == "fail", run_id]
  prob[prob$from == "easy_2m" & prob$to == "fail", run_id] <- runif(1, min = fail[fail$rxn == "easy" & fail$dur == "2m", ]$lo, max = fail[fail$rxn == "easy" & fail$dur == "2m", ]$hi)
  prob[prob$from == "easy_2m" & prob$to == "succ", run_id] <- 1 - prob[prob$from == "easy_2m" & prob$to == "fail", run_id]
  prob[prob$from == "easy_4m" & prob$to == "fail", run_id] <- runif(1, min = fail[fail$rxn == "easy" & fail$dur == "4m", ]$lo, max = fail[fail$rxn == "easy" & fail$dur == "4m", ]$hi)
  prob[prob$from == "easy_4m" & prob$to == "succ", run_id] <- 1 - prob[prob$from == "easy_4m" & prob$to == "fail", run_id]
  prob[prob$from == "easy_6m" & prob$to == "fail", run_id] <- runif(1, min = fail[fail$rxn == "easy" & fail$dur == "6m", ]$lo, max = fail[fail$rxn == "easy" & fail$dur == "6m", ]$hi)
  prob[prob$from == "easy_6m" & prob$to == "succ", run_id] <- 1 - prob[prob$from == "easy_6m" & prob$to == "fail", run_id]
}
export(prob, here("data", "probs", "probs.Rdata"))