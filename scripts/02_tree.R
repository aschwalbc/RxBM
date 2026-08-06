#----------------------------------------------------------------#
#  RxBM:                                                         #
#  Script: 02_tree.R                                             #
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
tree <- function(prob, num, bm, sen, dist = NULL) {

  if (missing(prob) || is.null(prob) || !is.data.frame(prob)) {
    stop("No data frame provided")
  }

  if (!bm %in% c(0, 1, 2, 3)) {
    stop("Invalid value for BM: must be 0 (NoBM), 1 (BM.246), 2 (BM.2.6), or 3 (BM..46)")
  }

  if (bm != 0) {
    if (missing(sen) || !sen %in% seq(50, 95, by = 5)) {
      stop("Invalid value for BM sensitivity: must be between 50% and 95% (in 5% increments)")
    }
  }

  if (!is.null(dist)) {
    if (missing(dist) || !dist %in% seq(5, 75, by = 10)) {
      stop("Invalid value for distribution of 'easy' phenotype: must be between 5% and 75% (in 10% increments)")
    }
  }

  dist_adj <- if (is.null(dist)) NULL else (dist - 5) / 100

  cols <- grep("^run", names(prob))

  match_rx <- if (bm == 1) {
    c(hard = "6m", modt = "4m", easy = "2m")
  } else if (bm == 2) {
    c(hard = "6m", modt = "4m", easy = "4m")
  } else if (bm == 3) {
    c(hard = "6m", modt = "6m", easy = "2m")
  }

  strat_rx <- if (bm == 1) {
    c("2m", "4m", "6m")
  } else if (bm == 2) {
    c("4m", "6m")
  } else if (bm == 3) {
    c("2m", "6m")
  }

  base_rx <- c(hard = "6m", modt = "4m", easy = "2m")

  if (!is.null(dist_adj)) {
    id_modt <- which(prob$from == "bms" & prob$to == "modt")
    id_easy <- which(prob$from == "bms" & prob$to == "easy")

    prob[id_easy, cols] <- prob[id_easy, cols] + dist_adj
    prob[id_modt, cols] <- prob[id_modt, cols] - dist_adj
  }

  sen_adj <- if (bm == 0) 0 else (sen - 50) / 100

  if (bm != 0) {
    for (grp in names(match_rx)) {
      id_unmatch <- which(prob$from == grp & prob$to %in% setdiff(strat_rx, match_rx[[grp]]))
      id_notstrat <- which(prob$from == grp & prob$to %in% setdiff(c("2m", "4m", "6m"), strat_rx))

      if (length(id_unmatch) > 0) {
        target_id <- which(prob$from == grp & prob$to == match_rx[[grp]])
        source_id <- which(prob$from == grp & prob$to == base_rx[[grp]])
        if (length(target_id) > 0 && length(source_id) > 0) {
          for (col in cols) {
            matched_val <- prob[[col]][source_id]
            prob[[col]][target_id] <- matched_val
            prob[[col]][id_unmatch] <- pmax(1 - matched_val, 0)
          }
        }
      }

      if (length(id_notstrat) > 0) {
        prob[id_notstrat, cols] <- 0
      }
    }
  }

  if (bm == 1 && sen != 50) {
    for (grp in names(match_rx)) {
      id_match <- which(prob$from == grp & prob$to == match_rx[[grp]])
      id_unmatch <- which(prob$from == grp & prob$to %in% setdiff(strat_rx, match_rx[[grp]]))

      if (length(id_match) > 0) {
        prob[id_match, cols] <- prob[id_match, cols] + sen_adj
      }
      if (length(id_unmatch) > 0) {
        prob[id_unmatch, cols] <- pmax(prob[id_unmatch, cols] - (sen_adj / 2), 0)
      }
    }
  } else if (bm %in% c(2, 3) && sen != 50) {
    for (grp in names(match_rx)) {
      id_match <- which(prob$from == grp & prob$to == match_rx[[grp]])
      id_unmatch <- which(prob$from == grp & prob$to %in% setdiff(strat_rx, match_rx[[grp]]))

      if (length(id_match) > 0) {
        prob[id_match, cols] <- prob[id_match, cols] + sen_adj
      }
      if (length(id_unmatch) > 0) {
        prob[id_unmatch, cols] <- pmax(prob[id_unmatch, cols] - sen_adj, 0)
      }
    }
  }

  for (i in seq_len(nrow(prob))) {
    if (prob$from[i] == "root") {
      prob[i, cols] <- prob[i, cols] * num
    }

    if (prob$from[i] == "bms") {
      prob[i, cols] <- prob[i, cols] * prob[which(prob$from == "root" & prob$to == "bms"), cols]
    }

    if (bm == 0) {
      if (prob$from[i] %in% c("hard", "modt", "easy") && prob$to[i] == "6m") {
        prob[i, cols] <- 1
      }
      if (prob$from[i] %in% c("hard", "modt", "easy") && prob$to[i] %in% c("2m", "4m")) {
        prob[i, cols] <- 0
      }
    }

    if (prob$from[i] == "hard") {
      prob[i, cols] <- prob[i, cols] * prob[which(prob$from == "bms" & prob$to == "hard"), cols]
    }

    if (prob$from[i] == "modt") {
      prob[i, cols] <- prob[i, cols] * prob[which(prob$from == "bms" & prob$to == "modt"), cols]
    }

    if (prob$from[i] == "easy") {
      prob[i, cols] <- prob[i, cols] * prob[which(prob$from == "bms" & prob$to == "easy"), cols]
    }

    if (str_detect(prob$from[i], "^(hard|modt|easy)_[0-9]+m$")) {
      pfrom <- str_extract(prob$from[i], "^(hard|modt|easy)")
      pto <- str_extract(prob$from[i], "[0-9]+m$")
      prob[i, cols] <- prob[i, cols] * prob[match(paste(pfrom, pto, sep = "_"), paste(prob$from, prob$to, sep = "_")), cols]
    }
  }

  prob
}
