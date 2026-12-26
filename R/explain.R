#' Explain a change in the treatment effect
#'
#' Choose the question before inspecting the estimates. Starting from the
#' original local fit, first restrict the event window and eligible units,
#' then change how the remaining cells count. The changes are descriptive,
#' depend on this order and do not have separate confidence intervals.
#' The headline reuses stored bootstrap rows for the selected target.
#'
#' @param fit A local fasttrop fit.
#' @param weights Choose explicitly between `"cell"` (each treated observation)
#'   and `"unit"` (each unit contributes the same total weight).
#' @inheritParams trop_cells
#' @param x A result of `trop_explain()`.
#' @param ... Reserved for methods.
#' @return A `trop_explanation` with the selected `estimate` table, descriptive
#'   `steps`, sample `counts`, `coverage`, `target` and original `fit`. It contains
#'   private data. Pass it directly to [trop_report()], [trop_audit()],
#'   [trop_compare()] or [trop_influence()]. Plotting needs ggplot2.
#' @examples
#' d <- trop_simulate(18, 12, 6, 4, seed = 26)
#' f <- trop(d, "y", "d", "unit", "time", lambda = c(0, 0, Inf), se = "none")
#' study <- trop_explain(f, "unit", window = c(0, 1), balance = TRUE)
#' study$steps
#' trop_report(study)$estimate
#' @export
trop_explain <- function(fit, weights, window = NULL, balance = FALSE) {
  check_study(fit)
  if (fit$method != "local") stop("Explaining a target requires a local fit.", call. = FALSE)
  if (missing(weights) || !is.character(weights) || length(weights) != 1L ||
      !weights %in% c("cell", "unit")) {
    stop("Choose weights explicitly, either 'cell' or 'unit'.", call. = FALSE)
  }
  if (!is.null(window) && (!is.numeric(window) || length(window) != 2L ||
      any(!is.finite(window)) || window[1] > window[2])) {
    stop("Supply two ordered finite event times for window.", call. = FALSE)
  }
  restricted <- trop_effects(fit, "overall", window = window, balance = balance, n_boot = 0)
  selected <- trop_effects(fit, "overall", window = window, balance = balance,
                           weights = weights, ci = fit$ci_type)
  coverage <- trop_cells(fit, "event_time", window = window, balance = balance, weights = weights)
  original <- is.finite(fit$tau)
  values <- c(fit$estimate, restricted$estimate, selected$estimate)
  label <- if (weights == "unit") "Equal units" else "Equal cells"
  steps <- data.frame(step = c("Original cells", "Selected cells", label),
                      n_units = c(sum(rowSums(original) > 0), restricted$n_units, selected$n_units),
                      n_cells = c(sum(original), restricted$n_cells, selected$n_cells),
                      estimate = values, change = c(NA_real_, diff(values)))
  estimate <- tidy.trop_effects(selected, conf.int = TRUE)
  estimate$term <- label
  structure(list(estimate = estimate, steps = steps, counts = as.list(attr(coverage, "totals")),
                 inference = selected$inference,
                 coverage = coverage, usable = if (is.null(fit$boot)) 0L else selected$n_draws,
                 target = list(weights = weights, window = window, balance = balance), fit = fit),
            class = "trop_explanation")
}

#' @rdname trop_explain
#' @export
print.trop_explanation <- function(x, ...) {
  print(x$estimate, row.names = FALSE)
  cat("Descriptive changes in order of application\n")
  print(x$steps, row.names = FALSE)
  invisible(x)
}

#' @rdname trop_explain
#' @export
plot.trop_explanation <- function(x, ...) {
  need_plot()
  .data <- NULL
  d <- x$steps
  d$step <- factor(d$step, levels = rev(d$step))
  d$low <- c(NA, NA, x$estimate$conf.low)
  d$high <- c(NA, NA, x$estimate$conf.high)
  has_ci <- is.finite(d$low[3])
  p <- ggplot2::ggplot(d, ggplot2::aes(.data$estimate, .data$step)) +
    ggplot2::geom_vline(xintercept = 0, linetype = 2, colour = "#677983")
  if (has_ci) {
    p <- p + ggplot2::geom_linerange(ggplot2::aes(xmin = .data$low, xmax = .data$high),
                                      colour = "#0B6E79", na.rm = TRUE)
  }
  p + ggplot2::geom_point(colour = "#075B67", size = 3) +
    ggplot2::labs(x = "Estimated effect", y = NULL,
                  caption = if (has_ci) sprintf("%g%% interval for the selected target only",
                                                100 * x$fit$conf.level) else "Point estimates only") +
    study_theme()
}

study_fit <- function(x) {
  if (inherits(x, "trop_explanation")) x <- x$fit
  check_study(x)
  x
}

# Return the normalized weight of each cell in the headline. The custom
# grouping uses the same eligibility and weighting code as trop_effects().
study_weights <- function(x) {
  f <- study_fit(x)
  ok <- is.finite(f$tau)
  if (!any(ok)) stop("No treated cell has an estimate.", call. = FALSE)
  if (!inherits(x, "trop_explanation")) return(ok / sum(ok))
  spec <- x$target
  ids <- matrix(seq_along(ok), nrow(ok))
  shares <- trop_cells(f, ids, window = spec$window, weights = spec$weights,
                       balance = spec$balance)
  w <- matrix(0, nrow(ok), ncol(ok))
  w[shares$group] <- shares$share
  w
}

study_estimate <- function(x) {
  if (inherits(x, "trop_explanation")) x$estimate else tidy.fasttrop(x, conf.int = TRUE)
}
