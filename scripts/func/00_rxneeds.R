#----------------------------------------------------------------#
#  RxBM:                                                         #
#  Script: 00_rxneeds.R                                          #
#  Function to calibrate relapse probabilities per group         #
#  Code by Alvaro Schwalb (alvaro.schwalb@lshtm.ac.uk)           #
#----------------------------------------------------------------#

rxneeds <- function(fit, prop_htt, prop_mtt, coefs = coef(fit)) {
  if (missing(fit) || !inherits(fit, "glm")) {
    stop("Must provide a fitted model object")
  }

  if (prop_htt < 0.15 || prop_htt > 0.30) {
    stop("Proportion of HTT must be between 0.15 and 0.30")
  }

  if (prop_mtt < 0.05 || prop_mtt > 0.75) {
    stop("Proportion of MTT must be between 0.05 and 0.75")
  }

  prop_ett <- 1 - (prop_htt + prop_mtt)

  weights <- c(htt = prop_htt, mtt = prop_mtt, ett = prop_ett)
  needs <- c(htt = 6, mtt = 4, ett = 2)
  alpha <- unname(coefs[1]) # Log-odds intercept (fitted or sampled)
  beta <- unname(coefs[2]) # Change in log-odds per treatment month (fitted or sampled)

  offset <- -beta * (needs - sum(weights * needs)) # Group offsets centred on weighted mean need

  durs <- seq(0, 7, by = 0.1)

  # Solver function to obtain the log-odds for each treatment duration and group
  solver <- function(dur) {
    target <- plogis(alpha + beta * dur)
    uniroot(function(eta) sum(weights * plogis(eta + offset)) - target, interval = qlogis(c(1e-10, 1 - 1e-10)))$root
  }

  # Relapse probabilities for each treatment duration and group
  curves <- tibble(dur = durs) %>%
    mutate(eta = vapply(dur, solver, numeric(1))) %>%
    crossing(group = factor(names(needs), levels = c("htt", "mtt", "ett"))) %>%
    mutate(weight = weights[group], fit = plogis(eta + offset[group])) %>%
    select(dur, group, fit)

  # Relapse probabilities for each treatment duration and group at 2, 4, and 6 months
  outcomes <- expand_grid(dur = c(2, 4, 6), group = names(needs)) %>%
    mutate(weight = weights[group], eta = vapply(dur, solver, numeric(1)), rlps = plogis(eta + offset[group])) %>%
    mutate(outs = paste0(group, "_rx", dur)) %>%
    select(outs, rlps) %>%
    pivot_wider(names_from = outs, values_from = rlps) %>%
    select(htt_rx6, htt_rx4, htt_rx2, mtt_rx6, mtt_rx4, mtt_rx2, ett_rx6, ett_rx4, ett_rx2)

  list(weights = weights, curves = curves, outcomes = outcomes)
}