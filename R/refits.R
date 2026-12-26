# Refit from numeric inputs, repeating preprocessing within each sample.
refit_data <- function(fit) {
  check_study(fit)
  p <- fit$panel
  if (is.null(fit$settings) || (!is.null(fit$covariates) && is.null(p$raw_X))) {
    stop("Refit with fasttrop 0.7.0 to recover the original inputs.", call. = FALSE)
  }
  list(y = if (fit$demean) p$original else p$Y, X = p$raw_X,
       method = if (p$resid) "residualize" else "joint")
}

capture_study <- function(expr) {
  notes <- character()
  result <- tryCatch(withCallingHandlers(expr, warning = function(w) {
    notes <<- c(notes, conditionMessage(w))
    invokeRestart("muffleWarning")
  }), error = function(e) {
    notes <<- c(notes, conditionMessage(e))
    NULL
  })
  status <- if (is.null(result)) "error" else if (length(notes)) "warning" else "ok"
  list(result = result, status = status, detail = paste(unique(notes), collapse = " "))
}

#' Backtest predictions on the eventual adopters
#'
#' For each observed treatment start, simulate an earlier adoption by that
#' cohort. Hold out a contiguous untreated block. Drop all later periods and
#' units already exposed by the end of that block. Use contemporaneous
#' untreated outcomes of the remaining comparison units. This measures
#' historical prediction error, not the validity of causal identification.
#'
#' @param fit A fasttrop fit with one adoption per unit. The check uses all
#'   eventual adopters by start in the treatment matrix, independently of
#'   the post-treatment target filter. Include anticipation in that matrix.
#' @param horizon Positive number of consecutive periods to hold out.
#' @param gaps Nonnegative integer distances from the end of the holdout to
#'   the first marked treatment. Zero means immediately before treatment.
#' @param seed Seed for tuning in each fold. The default is reproducible.
#' @details Fixed penalties stay fixed. Choose these independently of future
#'   outcomes. If the fit used cross-validation, each fold tunes again on
#'   its own untreated data, including recomputing an automatic grid.
#'   Standard errors are not computed. Gaps may give overlapping folds.
#'   Inspect missing outcomes, coverage and warnings before interpreting a
#'   placebo. Do not subtract it from the treatment effect.
#' @return One row per start and gap, including panel column positions,
#'   planned, observed and scored cells, the mean signed placebo, root
#'   mean squared cell error, tuning parameters, status and details.
#'   Unsupported folds remain in the output with missing scores.
#' @examples
#' d <- trop_simulate(16, 10, 6, 3, seed = 26)
#' f <- trop(d, "y", "d", "unit", "time", lambda = c(0, 0, Inf), se = "none")
#' trop_backtest(f, horizon = 2, gaps = 0:1)
#' @export
trop_backtest <- function(fit, horizon = 1L, gaps = 0L, seed = 1L) {
  raw <- refit_data(fit)
  check_count(horizon, "horizon")
  if (!is.numeric(gaps) || !length(gaps) || any(!is.finite(gaps)) ||
      any(gaps < 0 | gaps != floor(gaps) | gaps > .Machine$integer.max) || anyDuplicated(gaps)) {
    stop("Use distinct nonnegative integer gaps.", call. = FALSE)
  }
  if (!is.numeric(seed) || length(seed) != 1L || !is.finite(seed) ||
      seed < 0 || seed > .Machine$integer.max || seed != floor(seed)) {
    stop("Supply one nonnegative integer seed.", call. = FALSE)
  }
  if (fit$design == "general") stop("Backtesting requires one adoption per unit.", call. = FALSE)
  W <- fit$panel$W
  start <- max.col(W, ties.method = "first")
  start[rowSums(W) == 0] <- Inf
  folds <- expand.grid(start = sort(unique(start[is.finite(start)])), gap = gaps)
  s <- fit$settings
  cv <- fit$cv
  run <- function(i) {
    k <- folds$start[i]
    last <- k - 1 - folds$gap[i]
    first <- last - as.double(horizon) + 1
    cohort <- start == k
    keep <- start > last
    out <- data.frame(start = k, gap = folds$gap[i], first = first, last = last,
                      n_units = sum(cohort), n_donors = sum(keep & !cohort),
                      planned = sum(cohort) * as.double(horizon), observed = 0L, scored = 0L,
                      placebo = NA_real_, rmse = NA_real_,
                      tuning = if (is.null(cv)) "fixed" else "retuned",
                      lambda_time = NA_real_, lambda_unit = NA_real_, lambda_nn = NA_real_,
                      status = "error", detail = "")
    if (first < 2 || !out$n_donors) {
      out$detail <- "Need earlier training periods and untreated comparison units."
      return(out)
    }
    periods <- seq_len(last)
    y <- raw$y[keep, periods, drop = FALSE]
    w <- matrix(0L, nrow(y), ncol(y))
    w[cohort[keep], first:last] <- 1L
    out$observed <- sum(is.finite(y) & w == 1L)
    checked <- capture_study({
      model <- trop_matrix(y, w, method = fit$method, se = "none", seed = seed,
                           lambda = if (is.null(cv)) fit$lambda,
                           grid = if (s$auto_grid) "auto" else s$grid,
                           cv_cells = cv$n_cells, n_placebo = cv$n_sets,
                           placebo_size = cv$set_size, max_cycles = s$max_cycles,
                           X = if (!is.null(raw$X)) raw$X[keep, periods, , drop = FALSE],
                           covariate_method = raw$method, demean = fit$demean,
                           control = fit$control)
      if (!any(is.finite(model$tau))) stop("No held-out cell could be scored.")
      if (sum(is.finite(model$tau)) < out$planned) warning("Incomplete holdout coverage.")
      model
    })
    out$status <- checked$status
    out$detail <- checked$detail
    z <- checked$result
    if (!is.null(z)) {
      err <- z$tau[is.finite(z$tau)]
      out$scored <- length(err)
      out$placebo <- mean(err)
      out$rmse <- sqrt(mean(err^2))
      out[1, c("lambda_time", "lambda_unit", "lambda_nn")] <- as.list(unname(z$lambda))
    }
    out
  }
  do.call(rbind, lapply(seq_len(nrow(folds)), run))
}

#' Measure the influence of never-treated comparison units
#'
#' Omit one donor at a time, holding the original penalties, treated
#' observations and weights fixed. No bootstrap is run. Losing support for
#' any selected cell makes the change unavailable. These are descriptive
#' refits, not jackknife standard errors.
#'
#' @param fit A fasttrop fit or a [trop_explain()] result.
#' @param donors Optional vector of never-treated unit labels. Without
#'   labels use row numbers. The default checks all never-treated units.
#' @return A data frame ordered by absolute change. `row` is the original
#'   panel row and `donor` is its label. `supported` counts selected cells
#'   with a finite estimate after omission. Inspect `status` and `detail`.
#' @examples
#' d <- trop_simulate(16, 10, 6, 3, seed = 26)
#' f <- trop(d, "y", "d", "unit", "time", lambda = c(0, 0, Inf), se = "none")
#' trop_influence(f)
#' @export
trop_influence <- function(fit, donors = NULL) {
  f <- study_fit(fit)
  raw <- refit_data(f)
  p <- f$panel
  labels <- if (is.null(f$units)) seq_len(f$n_units) else f$units
  never <- rowSums(p$W) == 0
  rows <- if (is.null(donors)) which(never) else match(donors, labels)
  if (!length(rows) || anyNA(rows) || anyDuplicated(rows) || !all(never[rows])) {
    stop("Choose distinct never-treated comparison units.", call. = FALSE)
  }
  weight <- study_weights(fit)
  ref <- study_estimate(fit)$estimate
  run <- function(i) {
    keep <- seq_along(labels) != i
    sub <- function(m) if (!is.null(m)) m[keep, , drop = FALSE]
    w <- sub(weight)
    checked <- capture_study(
      trop_matrix(sub(raw$y), sub(p$W), method = f$method, se = "none",
                  control = f$control, lambda = f$lambda, target = sub(p$target),
                  event_time = sub(p$event), demean = f$demean,
                  X = if (!is.null(raw$X)) raw$X[keep, , , drop = FALSE],
                  covariate_method = raw$method)
    )
    val <- NA_real_
    supported <- NA_integer_
    if (!is.null(checked$result)) {
      tau <- checked$result$tau
      supported <- sum(is.finite(tau) & w > 0)
      if (supported == sum(w > 0)) {
        val <- sum(tau[w > 0] * w[w > 0])
      } else {
        checked$status <- "error"
        checked$detail <- trimws(paste(checked$detail, "Selected cells lost support."))
      }
    }
    data.frame(row = i, donor = as.character(labels[i]), reference = ref,
               estimate = val, change = val - ref, selected = sum(w > 0),
               supported = supported, status = checked$status, detail = checked$detail)
  }
  d <- do.call(rbind, lapply(rows, run))
  d <- d[order(-abs(d$change), d$row, na.last = TRUE), ]
  rownames(d) <- NULL
  d
}
