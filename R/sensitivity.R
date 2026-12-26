#' Compare study populations and model specifications
#'
#' Compare point estimates, holding penalties fixed unless a scenario changes
#' them. The first row is the reference for `difference`. Changes in the sample
#' or weights change the question. Model rows refit the estimator. Warnings
#' and errors stay in the result, including changes in numerical support.
#' These are descriptive comparisons, without tests or confidence intervals.
#'
#' @param fit A fasttrop fit. Refit with 0.6.0 for the original inputs.
#' @param window Optional local event window for every row. The balanced
#'   comparison uses this window or the full observed event range.
#' @param lambdas Named list of alternative penalty vectors. By default
#'   include the two-way fixed effects imputation limit. Use `list()` for none.
#' @param covariates If true, also omit the covariates when present.
#' @param omit Optional vector of unit labels to omit one at a time in
#'   separate refits. Without labels use row numbers.
#' @param cohorts Optional start period labels to omit one cohort at a time.
#'   Requires one start per unit. Uses the event times recorded in the fit.
#' @param anticipation Additional periods to withhold before the first
#'   marked treatment. Each positive integer gives a separate local refit
#'   for an absorbing design. The original target and event labels stay fixed.
#' @return A `trop_sensitivity` data frame with scenario, kind, estimate,
#'   difference, numbers of units and cells, status and detail. Check the
#'   status before comparing results. Global fits support model and omission
#'   refits but do not support event windows or anticipation.
#' @examples
#' d <- trop_simulate(15, 10, 5, 3, seed = 1)
#' f <- trop(d, "y", "d", "unit", "time", lambda = c(.2, .5, 1), se = "none")
#' trop_sensitivity(f, window = c(0, 1), anticipation = 1)
#' @export
trop_sensitivity <- function(fit, window = NULL,
                             lambdas = list("TWFE imputation" = c(0, 0, Inf)),
                             covariates = TRUE, omit = NULL, cohorts = NULL,
                             anticipation = NULL) {
  check_study(fit)
  if (is.null(fit$settings)) stop("Refit with fasttrop 0.6.0 or later.", call. = FALSE)
  check_flag(covariates, "covariates")
  local <- fit$method == "local"
  p <- fit$panel
  if (!local && (!is.null(window) || length(anticipation))) {
    stop("Windows and anticipation require a local fit.", call. = FALSE)
  }
  if ((length(cohorts) || length(anticipation)) && fit$design == "general") {
    stop("Cohort omissions and anticipation require one start per unit.", call. = FALSE)
  }
  if (!is.list(lambdas) || (length(lambdas) && (is.null(names(lambdas)) ||
      anyNA(names(lambdas)) || any(!nzchar(names(lambdas))) || anyDuplicated(names(lambdas))))) {
    stop("Supply a named list of alternative penalties.", call. = FALSE)
  }
  lambdas <- lapply(lambdas, as_lambda)
  units <- if (is.null(fit$units)) seq_len(fit$n_units) else fit$units
  times <- if (is.null(fit$times)) seq_len(fit$n_periods) else fit$times
  if (anyNA(match(omit, units))) stop("Unknown unit to omit.", call. = FALSE)
  result <- function(f, weights = "cell", balanced = FALSE, w = window) {
    if (!local) return(c(f$estimate, sum(rowSums(is.finite(f$tau)) > 0), sum(is.finite(f$tau))))
    z <- trop_effects(f, "overall", window = w, n_boot = 0, weights = weights,
                      balance = balanced)
    c(z$estimate, z$n_units, z$n_cells)
  }
  ref <- result(fit)
  scenario <- function(label, kind, expr) {
    notes <- character()
    status <- "ok"
    value <- tryCatch(withCallingHandlers(expr, warning = function(w) {
      notes <<- c(notes, conditionMessage(w))
      invokeRestart("muffleWarning")
    }), error = function(e) {
      status <<- "error"
      notes <<- c(notes, conditionMessage(e))
      rep(NA_real_, 3L)
    })
    if (status == "ok" && length(notes)) status <- "warning"
    data.frame(scenario = label, kind = kind, estimate = value[1L],
               difference = value[1L] - ref[1L], n_units = value[2L], n_cells = value[3L],
               status = status, detail = paste(unique(notes), collapse = " "), row.names = NULL)
  }
  rows <- list(scenario("Equal cells", "reference", ref))
  if (local) {
    rows[[2L]] <- scenario("Equal units", "weighting", result(fit, "unit"))
    if (fit$design != "general") {
      w <- if (is.null(window)) range(event_membership(fit), na.rm = TRUE) else window
      rows[[3L]] <- scenario("Balanced window", "population", result(fit, balanced = TRUE, w = w))
    }
  }
  # Reuse numeric matrices, never evaluate the original call in a new environment.
  refit <- function(lambda = fit$lambda, keep = rep(TRUE, nrow(p$W)), X = p$X, lead = 0L) {
    y <- if (fit$demean) p$original else p$Y
    W <- p$W
    target <- p$target
    event <- p$event
    if (lead > 0L) {
      target <- if (is.null(target)) W == 1L else target & W == 1L
      first <- max.col(W, ties.method = "first")
      first[rowSums(W) == 0] <- NA
      rel <- col(W) - first
      if (is.null(event)) event <- rel
      extra <- !is.na(rel) & rel < 0 & rel >= -lead
      W[extra] <- 1L
      for (i in which(rowSums(extra) > 0L)) {
        observed <- which(p$W[i, ] == 1L & is.finite(event[i, ]))
        offset <- if (length(observed)) event[i, observed[1L]] - rel[i, observed[1L]] else 0L
        event[i, extra[i, ]] <- rel[i, extra[i, ]] + offset
      }
    }
    sub <- function(m) if (!is.null(m)) m[keep, , drop = FALSE]
    f <- trop_matrix(sub(y), sub(W), method = fit$method, se = "none", lambda = lambda,
                     control = fit$control, demean = fit$demean,
                     X = if (!is.null(X)) X[keep, , , drop = FALSE],
                     covariate_method = if (p$resid) "residualize" else "joint",
                     event_time = sub(event), target = sub(target))
    result(f)
  }
  for (nm in names(lambdas)) {
    rows[[length(rows) + 1L]] <- scenario(nm, "model", refit(lambda = lambdas[[nm]]))
  }
  if (covariates && !is.null(p$X)) {
    rows[[length(rows) + 1L]] <- scenario("No covariates", "model", refit(X = NULL))
  }
  for (i in unique(match(omit, units))) {
    rows[[length(rows) + 1L]] <- scenario(paste("Omit unit", units[i]), "omission",
                                           refit(keep = seq_along(units) != i))
  }
  if (length(cohorts)) {
    start <- max.col(p$W, ties.method = "first")
    if (!is.null(p$event)) start <- start - p$event[cbind(seq_along(start), start)]
    start[rowSums(p$W) == 0] <- NA
    for (i in unique(match(cohorts, times))) {
      if (is.na(i) || !i %in% start) stop("Unknown cohort to omit.", call. = FALSE)
      rows[[length(rows) + 1L]] <- scenario(paste("Omit cohort", times[i]), "omission",
                                             refit(keep = is.na(start) | start != i))
    }
  }
  for (k in unique(anticipation)) {
    check_count(k, "anticipation")
    rows[[length(rows) + 1L]] <- scenario(paste("Extra lead periods", k), "timing", refit(lead = k))
  }
  out <- do.call(rbind, rows)
  if (anyDuplicated(out$scenario)) stop("Use distinct scenario labels.", call. = FALSE)
  attr(out, "window") <- window
  class(out) <- c("trop_sensitivity", "data.frame")
  out
}
