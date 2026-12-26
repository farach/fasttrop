observed_matrix <- function(fit) {
  check_observed(fit)
  x <- matrix(NA_real_, nrow(fit$tau), ncol(fit$tau))
  x[is.finite(fit$tau)] <- fit$observed
  x
}

balance_weights <- function(wt, fit, balance, window, anticipation) {
  check_flag(balance, "balance")
  if (!balance) return(wt)
  if (!is.numeric(window) || length(window) != 2L || any(!is.finite(window)) ||
      any(window != floor(window)) || window[1] > window[2]) {
    stop("Balancing requires an ordered, finite integer event `window`.", call. = FALSE)
  }
  W <- fit$panel$W
  if (any(W[, -1, drop = FALSE] < W[, -ncol(W), drop = FALSE])) {
    stop("Balancing requires a single treatment start with no reversals.", call. = FALSE)
  }
  g <- effect_groups("event_time", W, fit$tau, window, fit$units, fit$times,
                     anticipation, event_given = fit$panel$event, allow_empty = TRUE)
  on <- !is.na(g$id)
  pairs <- unique(cbind(row(W)[on], g$id[on]))
  complete <- tabulate(pairs[, 1L], nrow(W)) == diff(window) + 1
  wt$keep <- wt$keep & complete
  if (!any(wt$keep)) stop("No positive-weight unit covers the full event window.", call. = FALSE)
  wt$balanced <- TRUE
  wt
}
