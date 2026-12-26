#' Extract estimates and fit information for tables
#'
#' Use `broom::tidy()` for the overall effect or a table of grouped effects,
#' and `broom::glance()` for study information. The methods use the generics
#' package and work with modelsummary. Confidence intervals use the
#' bootstrap settings of the input. No p-values are inferred.
#' @param x A fasttrop fit or a [trop_effects()] table.
#' @param conf.int Include pointwise intervals.
#' @param conf.level Must match the level used for the fit or table.
#' @param ... Additional arguments from the generic, unused.
#' @return A data frame with one row per effect or one row for the study.
#' @examples
#' d <- trop_simulate(16, 10, 6, 3, seed = 42)
#' f <- trop(d, "y", "d", "unit", "time", lambda = c(.2, .5, 1), se = "none")
#' generics::tidy(f)
#' generics::glance(f)
#' @importFrom generics tidy glance
#' @export
tidy.fasttrop <- function(x, conf.int = FALSE, conf.level = x$conf.level, ...) {
  tidy_rows(x, "ATT", conf.int, conf.level, x$conf.level)
}

#' @rdname tidy.fasttrop
#' @export
tidy.trop_effects <- function(x, conf.int = FALSE, conf.level = attr(x, "conf.level"), ...) {
  tidy_rows(x, effect_labels(x), conf.int, conf.level, attr(x, "conf.level"))
}

tidy_rows <- function(x, terms, interval, level, original) {
  check_flag(interval, "conf.int")
  out <- data.frame(term = terms, estimate = x$estimate,
                    std.error = if (is.null(x$std.error)) NA_real_ else x$std.error)
  if (interval) {
    if (!isTRUE(all.equal(level, original))) {
      stop("Use the confidence level of the original fit or table.", call. = FALSE)
    }
    out$conf.low <- if (is.null(x$conf.low)) NA_real_ else x$conf.low
    out$conf.high <- if (is.null(x$conf.high)) NA_real_ else x$conf.high
  }
  out
}

#' @rdname tidy.fasttrop
#' @export
glance.fasttrop <- function(x, ...) {
  data.frame(method = x$method, design = x$design, n_units = x$n_units,
             n_periods = x$n_periods, n_treated_units = x$n_treated_units,
             n_cells = sum(is.finite(x$tau)), n_draws = sum(is.finite(x$boot$draws)),
             n_failed = x$n_failed, n_nonconverged = x$n_nonconverged)
}

#' @rdname tidy.fasttrop
#' @export
glance.trop_effects <- function(x, ...) {
  data.frame(grouping = attr(x, "by"), n_groups = nrow(x),
             n_complete = if (is.null(attr(x, "n_complete"))) 0L else attr(x, "n_complete"))
}
