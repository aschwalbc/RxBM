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
tree <- function(prob, num, bm, sen) {

  if (missing(prob) || is.null(prob) || !is.data.frame(prob)) {
    stop("No data frame provided")
  }

  if (!bm %in% c(0, 1)) {
    stop("Invalid value for BM")
  }

  if (bm != 0) {
    if (missing(sen) || !sen %in% seq(50, 95, by = 5)) {
      stop("Invalid value for BM sensitivity")
    }
  }

  cols <- grep("^run", names(prob))
  match_rx <- c(hard = "6m", modt = "4m", easy = "2m")
  sen_adj <- if (bm == 0) 0 else (sen - 50) / 100

  if (bm == 1 && sen != 50) {
    for (grp in names(match_rx)) {
      id_match <- which(prob$from == grp & prob$to == match_rx[[grp]])
      id_unmatch <- which(prob$from == grp & prob$to %in% setdiff(c("2m", "4m", "6m"), match_rx[[grp]]))

      prob[id_match, cols] <- prob[id_match, cols] + sen_adj
      prob[id_unmatch, cols] <- pmax(prob[id_unmatch, cols] - (sen_adj / 2), 0)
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
