#----------------------------------------------------------------#
#  RxBM:                                                         #
#  Script: 00_daly.R                                             #
#  DALY calculation function                                     #
#  Code by Alvaro Schwalb (alvaro.schwalb@lshtm.ac.uk)           #
#----------------------------------------------------------------#

daly <- function(prob, daly_rx, daly_outs) {

  if (!is.numeric(daly_rx) || is.null(names(daly_rx)) || !setequal(names(daly_rx), c("6m", "4m", "2m"))) {
    stop("daly_rx must be a named numeric vector with elements: 6m, 4m, 2m.")
  }

  if (!is.numeric(daly_outs) || is.null(names(daly_outs)) || !setequal(names(daly_outs), c("succ", "fail", "nocomp", "nouptk"))) {
    stop("daly_outs must be a named numeric vector with elements: succ, fail, nocomp, nouptk.")
  }

  prob %>%
    filter((from %in% c("htt", "mtt", "ett") & to %in% names(daly_rx)) | to %in% names(daly_outs)) %>%
    mutate(dalys = if_else(to %in% names(daly_rx), val * daly_rx[to], val * daly_outs[to])) %>%
    pull(dalys) %>%
    sum()
}
