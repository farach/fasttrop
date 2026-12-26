#' Simulated panel with a factor structure
#'
#' @description
#' `trop_simulate()` makes a balanced panel with unit effects, time effects, a
#' low-rank interactive term, and Gaussian noise. Each unit gets a score, which
#' is `selection` times its first factor loading plus random noise. The units
#' with the highest scores get the treatment.
#'
#' With a positive value of `selection`, a unit with a larger loading has a
#' higher probability of treatment. With a negative value, a unit with a smaller
#' loading has a higher probability. With zero, the loading has no effect on
#' the selection. Imputation with two-way fixed effects (TWFE imputation) does
#' not model this factor, so its estimate for one panel can have a large error.
#' TROP can reduce such errors, but some error can stay.
#'
#' @param n_units,n_periods The number of units and the number of periods.
#' @param n_treated The number of treated units.
#' @param n_post For a block design, the number of treated periods at the end of
#'   the panel. For a staggered design, the treatment starts in one of the last
#'   `n_post` periods.
#' @param effect The constant treatment effect on each treated cell.
#' @param rank The rank of the interactive term.
#' @param sigma The standard deviation of the noise.
#' @param selection The weight of the first factor loading in the selection of
#'   the treated units. With zero, the selection is random.
#' @param design Use `"block"` or `"staggered"`.
#' @param seed An optional seed. The function does not change the state of the
#'   random number generator in the R session.
#'
#' @return A data frame with the columns `unit`, `time`, `y`, `d`, and `y0`.
#'   The column `y0` contains the outcome without the treatment.
#' @examples
#' head(trop_simulate(seed = 1))
#' @export
trop_simulate <- function(n_units = 40L, n_periods = 30L, n_treated = 8L, n_post = 5L,
                          effect = 1, rank = 2L, sigma = 0.5, selection = 1,
                          design = c("block", "staggered"), seed = NULL) {
  design <- match.arg(design)
  check_count(n_units, "n_units")
  check_count(n_periods, "n_periods")
  check_count(n_treated, "n_treated")
  check_count(n_post, "n_post")
  if (n_treated >= n_units) stop("`n_treated` must be smaller than `n_units`.", call. = FALSE)
  if (n_post >= n_periods) stop("`n_post` must be smaller than `n_periods`.", call. = FALSE)
  rng <- seed_scope(seed)
  on.exit(rng$restore(), add = TRUE)
  N <- as.integer(n_units)
  TT <- as.integer(n_periods)
  a <- stats::rnorm(N)
  b <- cumsum(stats::rnorm(TT, 0, 0.3))
  G <- matrix(stats::rnorm(N * rank), N, rank)
  F <- matrix(stats::rnorm(TT * rank), TT, rank)
  Y0 <- outer(a, rep(1, TT)) + outer(rep(1, N), b) + G %*% t(F) +
    matrix(stats::rnorm(N * TT, 0, sigma), N, TT)
  score <- selection * G[, 1] + stats::rnorm(N)
  treated <- order(score, decreasing = TRUE)[seq_len(n_treated)]
  W <- matrix(0L, N, TT)
  if (design == "block") {
    W[treated, (TT - n_post + 1L):TT] <- 1L
  } else {
    starts <- sample((TT - n_post + 1L):TT, n_treated, replace = TRUE)
    for (m in seq_along(treated)) W[treated[m], starts[m]:TT] <- 1L
  }
  Y <- Y0 + effect * W
  data.frame(unit = rep(seq_len(N), times = TT), time = rep(seq_len(TT), each = N),
             y = as.vector(Y), d = as.vector(W), y0 = as.vector(Y0))
}

#' Simulate a staggered store rollout with changing treatment effects
#'
#' Three equally sized cohorts adopt in months 13, 16 and 19 of a two-year
#' panel. An equal number of stores never adopt. Untreated monthly sales
#' include store effects, a trend, annual seasonality and serially correlated
#' noise. Effects vary across stores and cohorts and rise over the first
#' six months of exposure. Use the known effects to check the composition
#' of an event study. This simulation is illustrative.
#'
#' @param size Number of stores in each adoption cohort. There are three
#'   times this many never-treated stores.
#' @inheritParams trop_simulate
#' @return A data frame with `store`, `month`, `start`, the columns from
#'   [trop_rollout()], observed `sales`, untreated `y0` and true `effect`.
#' @examples
#' d <- trop_simulate_rollout(seed = 26)
#' # Stores stop gaining after period 5. The mix changes at 6 and 9.
#' x <- subset(d, treated == 1 & event_time %in% c(5, 6, 9))
#' with(x, tapply(effect, event_time, length))
#' with(x, tapply(effect, event_time, mean))
#' with(subset(x, start == 13), tapply(effect, event_time, mean))
#' @export
trop_simulate_rollout <- function(size = 6L, seed = NULL) {
  check_count(size, "size")
  rng <- seed_scope(seed)
  on.exit(rng$restore(), add = TRUE)
  n <- 6L * size
  d <- expand.grid(store = seq_len(n), month = 1:24)
  d$start <- rep(c(13L, 16L, 19L, NA_integer_), c(size, size, size, 3L * size))[d$store]
  d <- cbind(d, trop_rollout(d$store, d$month, d$start))
  noise <- matrix(stats::rnorm(n * 24, sd = 2), n, 24)
  for (j in 2:24) noise[, j] <- noise[, j] + .55 * noise[, j - 1L]
  d$y0 <- 100 + stats::rnorm(n, sd = 10)[d$store] + .4 * d$month +
    8 * sin(2 * pi * d$month / 12) + c(noise)
  initial <- rep(c(2, 0, -2, 0, 0, 0), each = size) + stats::rnorm(n)
  d$effect <- ifelse(d$treated == 1, initial[d$store] + .5 * pmin(d$event_time, 5), 0)
  d$sales <- d$y0 + d$effect
  d
}
