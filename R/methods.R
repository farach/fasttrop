#' Extract estimates and uncertainty from a fasttrop fit
#'
#' These methods show the results of a [trop()] fit and get parts of the
#' results.
#'
#' @param x,object A `trop` object.
#' @param digits The number of significant digits to show.
#' @param parm Not used. The model has only one parameter, the ATT.
#' @param level The confidence level. Only the level of the fit is available,
#'   because the fit contains the interval.
#' @param ... Not used.
#' @name trop-methods
#' @return `coef()` returns the ATT with the name `ATT`. `confint()` returns a
#'   matrix with 1 row and 2 columns. `vcov()` returns a matrix with 1 row and 1
#'   column. `as.data.frame()` returns a data frame with one row for each
#'   treated cell with a finite effect estimate. See [trop_cells()] for
#'   counts of excluded and skipped cells. `print()` returns `x` invisibly, and
#'   `summary()` returns a summary object.
NULL

#' @rdname trop-methods
#' @export
print.fasttrop <- function(x, digits = 4L, ...) {
  cat("Triply Robust Panel (TROP) estimate\n")
  cat(sprintf("  Method: %s | Design: %s | Units: %d | Periods: %d | Treated cells: %d\n",
              x$method, x$design, x$n_units, x$n_periods, x$n_treated_cells))
  if (isTRUE(x$n_excluded_cells > 0L)) {
    cat(sprintf("  Cells outside of `target`: %d (not in the estimate)\n", x$n_excluded_cells))
  }
  cat(sprintf("  ATT: %s", format(signif(x$estimate, digits))))
  if (is.finite(x$conf.low)) {
    cat(sprintf("  (SE %s, %g%% CI %s to %s)", format(signif(x$std.error, digits)),
                100 * x$conf.level, format(signif(x$conf.low, digits)),
                format(signif(x$conf.high, digits))))
  } else if (is.finite(x$std.error)) {
    cat("  (degenerate bootstrap, interval unavailable)")
  }
  cat("\n")
  cat(sprintf("  lambda: time = %s, unit = %s, nn = %s\n",
              format(x$lambda[["time"]]), format(x$lambda[["unit"]]), format(x$lambda[["nn"]])))
  if (!is.null(x$covariates)) {
    cat(sprintf("  Covariates (%s): %s\n", x$covariates$method,
                if (length(x$covariates$used)) paste(x$covariates$used, collapse = ", ") else "none used"))
  }
  invisible(x)
}

#' @rdname trop-methods
#' @export
summary.fasttrop <- function(object, ...) {
  structure(object, class = c("summary.fasttrop", "fasttrop", "trop"))
}

#' @rdname trop-methods
#' @export
print.summary.fasttrop <- function(x, digits = 4L, ...) {
  print.fasttrop(x, digits = digits)
  if (!is.null(x$cv)) {
    cat(sprintf("  Tuning: %s, score %s, %d grid evaluations\n", x$cv$criterion,
                format(signif(x$cv$score, digits)), x$cv$n_evals))
    total <- x$cv$n_cells
    if (!is.null(x$cv$n_valid_chosen) && !is.na(x$cv$n_valid_chosen) && !is.null(total)) {
      cat(sprintf("  Tuning score: uses %d of %d %s\n", x$cv$n_valid_chosen, total,
                  if (identical(x$cv$criterion, "loocv")) "cells" else "placebo cells"))
    }
    if (isTRUE(x$cv$n_nonconverged > 0L) || isTRUE(x$cv$n_failed > 0L)) {
      cat(sprintf("  Tuning fits: %d did not converge, %d failed\n", x$cv$n_nonconverged,
                  x$cv$n_failed))
    }
  } else {
    cat("  Tuning: set by the user\n")
  }
  cvx <- x$covariates
  if (!is.null(cvx) && length(cvx$coef)) {
    lab <- if (cvx$method == "joint" && x$method == "local") {
      "mean over the treated cells"
    } else {
      "one value for all cells"
    }
    cat(sprintf("  Covariate coefficients (%s):\n", lab))
    cat(paste0("    ", names(cvx$coef), " = ", format(signif(cvx$coef, digits)), collapse = "\n"), "\n")
  }
  if (!is.null(cvx) && length(cvx$dropped)) {
    cat(sprintf("  Covariates not used: %s\n", paste(cvx$dropped, collapse = ", ")))
  }
  if (!is.null(x$boot)) {
    label <- if (isTRUE(x$boot$strata)) paste(x$boot$resample, "within strata") else x$boot$resample
    cat(sprintf("  Bootstrap: %d draws (%s), %d without an estimate, %s interval\n",
                length(x$boot$draws), label, x$boot$n_failed, x$ci_type))
    lines <- diag_lines(x$boot$diagnostics)
    if (length(lines) > 0L) {
      cat(paste0("  Bootstrap fits: ", lines, "\n"), sep = "")
    } else if (!is.null(x$boot$diagnostics)) {
      cat("  Bootstrap fits: all converged, and no fit failed\n")
    }
  }
  n_failed <- if (is.null(x$n_failed)) 0L else x$n_failed
  cat(sprintf("  Treated units: %d | Skipped cells: %d | Non-converged fits: %d | Failed fits: %d\n",
              x$n_treated_units, x$n_skipped, x$n_nonconverged, n_failed))
  cat(sprintf("  Time: %.3f s in total, %.3f s in the C code (%d threads)\n",
              x$timing$total_seconds, x$timing$kernel_seconds, x$control$threads))
  if (!is.null(x$timing$estimate_seconds)) {
    cat(sprintf("  C time by step: tuning %.3f s, estimate %.3f s, bootstrap %.3f s\n",
                x$timing$cv_seconds, x$timing$estimate_seconds, x$timing$bootstrap_seconds))
  }
  if (!is.null(x$package) && !is.na(x$package$version)) {
    cat(sprintf("  fasttrop %s%s\n", x$package$version,
                if (is.na(x$package$sha)) "" else paste0(" (commit ", substr(x$package$sha, 1L, 7L), ")")))
  }
  if (x$design != "block") {
    cat("  Note: Theorem 5.1 (triple robustness) has a proof only for a block design.\n")
  }
  invisible(x)
}

#' @rdname trop-methods
#' @export
coef.fasttrop <- function(object, ...) c(ATT = object$estimate)

#' @rdname trop-methods
#' @export
confint.fasttrop <- function(object, parm, level = object$conf.level, ...) {
  if (!isTRUE(all.equal(level, object$conf.level))) {
    stop("Only the interval at the `conf_level` of the fit is available. To change the level, calculate the fit again.",
         call. = FALSE)
  }
  a <- (1 - level) / 2
  matrix(c(object$conf.low, object$conf.high), 1L, 2L,
         dimnames = list("ATT", sprintf("%g %%", 100 * c(a, 1 - a))))
}

#' @rdname trop-methods
#' @export
vcov.fasttrop <- function(object, ...) matrix(object$std.error^2, 1L, 1L, dimnames = list("ATT", "ATT"))

#' @rdname trop-methods
#' @param row.names,optional Not used.
#' @export
as.data.frame.fasttrop <- function(x, row.names = NULL, optional = FALSE, ...) {
  trop_cell_frame(x, FALSE)
}

trop_cell_frame <- function(x, counterfactual) {
  idx <- which(is.finite(x$tau), arr.ind = TRUE)
  ord <- order(idx[, 1], idx[, 2])
  idx <- idx[ord, , drop = FALSE]
  units <- if (!is.null(x$units)) x$units[idx[, 1]] else idx[, 1]
  times <- if (!is.null(x$times)) x$times[idx[, 2]] else idx[, 2]
  out <- data.frame(unit = units, time = times, tau = x$tau[idx], row.names = NULL)
  if (counterfactual) {
    out$observed <- x$observed[ord]
    out$counterfactual <- out$observed - out$tau
  }
  out
}
