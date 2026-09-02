#----------------------------------------------------------------#
#  RxBM:                                                         #
#  Script: 00_tree.R                                             #
#  Decision tree model function                                  #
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

# 1. Decision tree function ======
tree <- function(bm, num, prop_htt, prop_mtt, prop_ett, sens, rxcomp, rxouts) {

  if (!bm %in% c("NoBM.6", "BM.2.6", "BM..46", "BM.246")) {
    stop("Invalid value for BM: must be one of 'NoBM.6', 'BM.2.6', 'BM..46', or 'BM.246'.")
  }

  if (bm != "NoBM.6" && is.null(sens)) {
    stop("Sensitivity must be provided when bm != 'NoBM.6'.")
  }

  if (!is.null(num) && (!is.numeric(num) || num <= 0)) {
    stop("Invalid value for num.")
  }

  if (is.null(prop_htt) || !is.numeric(prop_htt) || prop_htt <= 0 || prop_htt >= 1) {
    stop("Invalid value for prop_htt: must be between 0 and 1.")
  }

  if ((is.null(prop_mtt) && is.null(prop_ett)) || (!is.null(prop_mtt) && !is.null(prop_ett))) {
    stop("Exactly one of prop_mtt or prop_ett must be provided.")
  }

  if (!is.null(prop_mtt) && (!is.numeric(prop_mtt) || prop_mtt <= 0 || prop_mtt >= (1 - prop_htt))) {
    stop("Invalid value for prop_mtt: must be between 0 and 1 - prop_htt.")
  }

  if (!is.null(prop_ett) && (!is.numeric(prop_ett) || prop_ett <= 0 || prop_ett >= (1 - prop_htt))) {
    stop("Invalid value for prop_ett: must be between 0 and 1 - prop_htt.")
  }

  if (is.null(prop_ett) && !is.null(prop_mtt)) {
    prop_ett <- 1 - prop_htt - prop_mtt
  } else if (is.null(prop_mtt) && !is.null(prop_ett)) {
    prop_mtt <- 1 - prop_htt - prop_ett
  }

  if (abs((prop_htt + prop_mtt + prop_ett) - 1) > 1e-9) {
    stop("Distribution values must add up to 1.")
  }

  if (is.null(sens) || !is.numeric(sens) || sens <= 0 || sens > 1) {
    stop("Invalid value for sens: must be between 0 and 1.")
  }

  rxcomp_base <- 0.8

  if (is.null(rxcomp)) {
    rxcomp <- rxcomp_base
  } else if (!is.numeric(rxcomp) || rxcomp <= 0 || rxcomp > 1) {
    stop("Invalid value for rxcomp: must be between 0 and 1.")
  } else if (rxcomp < rxcomp_base) {
    warning(paste0("Provided rxcomp should be above ", rxcomp_base, "."))
  }

  rxouts_names <- c("htt_rx6", "htt_rx4", "htt_rx2", "mtt_rx6", "mtt_rx4", "mtt_rx2", "ett_rx6", "ett_rx4", "ett_rx2")

  if (!is.numeric(rxouts) || is.null(names(rxouts)) || !setequal(names(rxouts), rxouts_names)) {
    stop("rxouts must be a named numeric vector with elements: ", paste(rxouts_names, collapse = ", "), ".")
  }

  if (any(rxouts <= 0 | rxouts >= 1)) {
    stop("All relapse probabilities in rxouts must be between 0 and 1.")
  }

  # Decision tree
  prob <- tibble(from = character(), to = character()) %>%
    bind_rows(tibble(from = "root", to = "bms")) %>%
    bind_rows(tibble(from = "bms", to = c("htt", "mtt", "ett"))) %>%
    bind_rows(expand_grid(from = c("htt", "mtt", "ett"), to = c("6m", "4m", "2m"))) %>%
    bind_rows(expand_grid(ttt = c("htt", "mtt", "ett"), dur = c("6m", "4m", "2m"), to = c("succ", "fail", "norx")) %>%
                transmute(from = paste0(ttt, "_", dur), to)) %>%
    mutate(bm = bm, prop_htt = prop_htt, prop_mtt = prop_mtt, prop_ett = prop_ett, sens = sens, rxcomp = rxcomp, .before = from) %>%
    mutate(val = case_when(from == "root" & to == "bms" ~ 1,
                           from == "bms" & to == "htt" ~ prop_htt,
                           from == "bms" & to == "mtt" ~ prop_mtt,
                           from == "bms" & to == "ett" ~ prop_ett,
                           # NoBM.6 strategy
                           bm == "NoBM.6" & from == "htt" & to == "6m" ~ 1,
                           bm == "NoBM.6" & from == "htt" & to == "4m" ~ 0,
                           bm == "NoBM.6" & from == "htt" & to == "2m" ~ 0,
                           bm == "NoBM.6" & from == "mtt" & to == "6m" ~ 1,
                           bm == "NoBM.6" & from == "mtt" & to == "4m" ~ 0,
                           bm == "NoBM.6" & from == "mtt" & to == "2m" ~ 0,
                           bm == "NoBM.6" & from == "ett" & to == "6m" ~ 1,
                           bm == "NoBM.6" & from == "ett" & to == "4m" ~ 0,
                           bm == "NoBM.6" & from == "ett" & to == "2m" ~ 0,
                           # BM.2.6 strategy
                           bm == "BM.2.6" & from == "htt" & to == "6m" ~ sens,
                           bm == "BM.2.6" & from == "htt" & to == "4m" ~ 0,
                           bm == "BM.2.6" & from == "htt" & to == "2m" ~ 1 - sens,
                           bm == "BM.2.6" & from == "mtt" & to == "6m" ~ sens,
                           bm == "BM.2.6" & from == "mtt" & to == "4m" ~ 0,
                           bm == "BM.2.6" & from == "mtt" & to == "2m" ~ 1 - sens,
                           bm == "BM.2.6" & from == "ett" & to == "6m" ~ 1 - sens,
                           bm == "BM.2.6" & from == "ett" & to == "4m" ~ 0,
                           bm == "BM.2.6" & from == "ett" & to == "2m" ~ sens,
                           # BM..46 strategy
                           bm == "BM..46" & from == "htt" & to == "6m" ~ sens,
                           bm == "BM..46" & from == "htt" & to == "4m" ~ 1 - sens,
                           bm == "BM..46" & from == "htt" & to == "2m" ~ 0,
                           bm == "BM..46" & from == "mtt" & to == "6m" ~ 1 - sens,
                           bm == "BM..46" & from == "mtt" & to == "4m" ~ sens,
                           bm == "BM..46" & from == "mtt" & to == "2m" ~ 0,
                           bm == "BM..46" & from == "ett" & to == "6m" ~ 1 - sens,
                           bm == "BM..46" & from == "ett" & to == "4m" ~ sens,
                           bm == "BM..46" & from == "ett" & to == "2m" ~ 0,
                           # BM.246 strategy
                           bm == "BM.246" & from == "htt" & to == "6m" ~ sens,
                           bm == "BM.246" & from == "htt" & to == "4m" ~ (1 - sens) / 2,
                           bm == "BM.246" & from == "htt" & to == "2m" ~ (1 - sens) / 2,
                           bm == "BM.246" & from == "mtt" & to == "6m" ~ (1 - sens) / 2,
                           bm == "BM.246" & from == "mtt" & to == "4m" ~ sens,
                           bm == "BM.246" & from == "mtt" & to == "2m" ~ (1 - sens) / 2,
                           bm == "BM.246" & from == "ett" & to == "6m" ~ (1 - sens) / 2,
                           bm == "BM.246" & from == "ett" & to == "4m" ~ (1 - sens) / 2,
                           bm == "BM.246" & from == "ett" & to == "2m" ~ sens,
                           # Treatment outcomes
                           str_detect(from, "_6m$") & to == "succ" ~ (1 - rxouts[str_replace(from, "^([a-z]+)_([0-9]+)m$", "\\1_rx\\2")]) * rxcomp_base,
                           str_detect(from, "_6m$") & to == "fail" ~ rxouts[str_replace(from, "^([a-z]+)_([0-9]+)m$", "\\1_rx\\2")] * rxcomp_base,
                           str_detect(from, "_6m$") & to == "norx" ~ 1 - rxcomp_base,
                           str_detect(from, "_(4|2)m$") & to == "succ" ~ (1 - rxouts[str_replace(from, "^([a-z]+)_([0-9]+)m$", "\\1_rx\\2")]) * rxcomp,
                           str_detect(from, "_(4|2)m$") & to == "fail" ~ rxouts[str_replace(from, "^([a-z]+)_([0-9]+)m$", "\\1_rx\\2")] * rxcomp,
                           str_detect(from, "_(4|2)m$") & to == "norx" ~ 1 - rxcomp))

  for (i in seq_len(nrow(prob))) {
    if (prob$from[i] == "root") {
      prob[i, "val"] <- prob[i, "val"] * num
    }

    if (prob$from[i] == "bms") {
      prob[i, "val"] <- prob[i, "val"] * prob[which(prob$from == "root" & prob$to == "bms"), "val"]
    }

    if (prob$from[i] %in% c("htt", "mtt", "ett")) {
      prob[i, "val"] <- prob[i, "val"] * prob[which(prob$from == "bms" & prob$to == prob$from[i]), "val"]
    }

    if (str_detect(prob$from[i], "^(htt|mtt|ett)_[0-9]+m$")) {
      pfrom <- str_extract(prob$from[i], "^(htt|mtt|ett)")
      pto <- str_extract(prob$from[i], "[0-9]+m$")
      prob[i, "val"] <- prob[i, "val"] * prob[match(paste(pfrom, pto, sep = "_"), paste(prob$from, prob$to, sep = "_")), "val"]
    }
  }

  prob
}

# 2. DALY calculation function ======
daly <- function(prob, daly_rx, daly_outs) {

  if (!is.numeric(daly_rx) || is.null(names(daly_rx)) || !setequal(names(daly_rx), c("6m", "4m", "2m"))) {
    stop("daly_rx must be a named numeric vector with elements: 6m, 4m, 2m.")
  }

  if (!is.numeric(daly_outs) || is.null(names(daly_outs)) || !setequal(names(daly_outs), c("succ", "fail", "norx"))) {
    stop("daly_outs must be a named numeric vector with elements: succ, fail, norx.")
  }

  prob %>%
    filter((from %in% c("htt", "mtt", "ett") & to %in% names(daly_rx)) | to %in% names(daly_outs)) %>%
    mutate(dalys = if_else(to %in% names(daly_rx), val * daly_rx[to], val * daly_outs[to])) %>%
    pull(dalys) %>%
    sum()
}
