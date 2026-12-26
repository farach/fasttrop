#' Plot a TROP fit, a group table or a sensitivity comparison
#'
#' These methods return editable ggplot2 figures. Event studies show point
#' estimates with a simultaneous band when available, or pointwise intervals
#' when no band can be calculated. A point without a bar has no interval
#' of the displayed kind. Check the group's inference status and limits in
#' [trop_effects()]. A coverage plot counts contributing units. Equal
#' counts can hide changes in which units contribute.
#' A counterfactual plot averages over the same treated cells in each calendar
#' period. Its composition can change. Adoption displays the treatment flag
#' even when the outcome is missing. Check exclusions with [trop_cells()].
#'
#' For a single adoption per unit, `type = "rollout"` aligns cohort averages,
#' the equal-cell average, the average for units observed throughout the
#' window, and contributing unit counts. It shows point estimates only.
#' Choose a shorter window if no unit covers the entire range. Estimates
#' without a contributing cell are shown as a dash.
#'
#' @param x A fasttrop fit, a [trop_effects()] table or a [trop_sensitivity()] table.
#' @param type Figure to produce. The default is an event study for a local fit
#'   and observed versus untreated outcomes for a global fit.
#' @param ... For event studies, arguments to [trop_effects()], for example
#'   `window`, `balance` or `n_boot = 0` for a quick plot. Otherwise arguments
#'   to [trop_cells()] for coverage or [trop_sensitivity()] for sensitivity.
#'   For a rollout, supply an optional finite integer `window` (default
#'   range of estimated event times).
#'   Use `plot(table)` to reuse an existing table without refitting.
#'   `ggplot2::autoplot()` uses the same defaults as `plot()` for fasttrop
#'   fits and [trop_explain()] results, including when cfcompare is loaded.
#' @return A ggplot object. Requires the suggested package ggplot2.
#' @examples
#' if (requireNamespace("ggplot2", quietly = TRUE)) {
#'   # True effects flatten after period 5. The sample shrinks at 6 and 9.
#'   d <- trop_simulate_rollout(size = 3, seed = 26)
#'   # The staggered-design warning is expected. The block proof does
#'   # not cover this example.
#'   fit <- trop(d, "sales", "treated", "store", "month",
#'               event_time = "event_time", lambda = c(.1, .5, 1),
#'               se = "none", control = trop_control(threads = 1))
#'   # Compare all available stores with the same three early adopters.
#'   print(plot(fit, type = "rollout", window = c(4, 10)))
#' }
#' @importFrom graphics plot
#' @export
plot.fasttrop <- function(x, type = c("event_study", "counterfactual", "adoption",
                                      "coverage", "sensitivity", "rollout"), ...) {
  check_study(x)
  need_plot()
  .data <- NULL
  if (missing(type) && x$method == "global") type <- "counterfactual"
  type <- match.arg(type)
  if (type == "event_study") {
    args <- list(...)
    if (is.null(args$ci)) args$ci <- x$ci_type
    return(plot(do.call(trop_effects, c(list(fit = x, by = "event_time"), args))))
  }
  if (type == "sensitivity") return(plot(trop_sensitivity(x, ...)))
  if (type == "rollout") return(rollout_plot(x, ...))
  if (type == "coverage") {
    d <- trop_cells(x, by = "event_time", ...)
    class(d) <- "data.frame"
    return(ggplot2::ggplot(d, ggplot2::aes(.data$event_time, .data$n_units)) +
             ggplot2::geom_col(fill = "#0B6E79", width = .78) +
             ggplot2::scale_y_continuous(breaks = count_ticks) +
             ggplot2::labs(x = "Periods since adoption", y = "Contributing units") + study_theme())
  }
  times <- if (is.null(x$times)) seq_len(x$n_periods) else x$times
  if (type == "adoption") {
    W <- x$panel$W
    start <- max.col(W, ties.method = "first")
    start[rowSums(W) == 0] <- Inf
    ord <- order(start)
    d <- data.frame(period = as.vector(col(W)), rank = as.vector(row(W)),
                    status = factor(as.vector(W[ord, ]), levels = 0:1,
                                    labels = c("Untreated", "Treated")))
    return(ggplot2::ggplot(d, ggplot2::aes(.data$period, .data$rank, fill = .data$status)) +
             ggplot2::geom_tile() + ggplot2::scale_y_reverse(breaks = count_ticks) + period_axis(times) +
             ggplot2::scale_fill_manual(values = c(Untreated = "#DCE8E7", Treated = "#075B67")) +
             ggplot2::labs(x = "Period", y = "Unit rank by adoption", fill = NULL) + study_theme())
  }
  obs <- observed_matrix(x)
  m <- colMeans(obs, na.rm = TRUE)
  u <- colMeans(obs - x$tau, na.rm = TRUE)
  d <- data.frame(period = rep(seq_along(m), 2), outcome = c(m, u),
                  series = rep(c("Observed", "Estimated untreated"), each = length(m)))
  d$outcome[!is.finite(d$outcome)] <- NA_real_
  d <- d[d$period >= min(which(is.finite(m))) & d$period <= max(which(is.finite(m))), ]
  p <- ggplot2::ggplot(d, ggplot2::aes(.data$period, .data$outcome, colour = .data$series,
                                       linetype = .data$series))
  if (sum(is.finite(m)) > 1L) p <- p + ggplot2::geom_line(linewidth = .8, na.rm = TRUE)
  p + ggplot2::geom_point(size = 2, na.rm = TRUE) +
    ggplot2::scale_colour_manual(values = c("#B84829", "#075B67")) +
    period_axis(times, range(d$period)) +
    ggplot2::labs(x = "Period", y = "Mean treated outcome", colour = NULL,
                  linetype = NULL) + study_theme()
}

count_ticks <- function(limits) {
  x <- pretty(limits)
  x[x == round(x) & x >= 0]
}

period_axis <- function(times, limits = c(1L, length(times))) {
  ix <- unique(round(seq(limits[1], limits[2], length.out = min(7L, length(times)))))
  ggplot2::scale_x_continuous(breaks = ix, labels = as.character(times[ix]))
}

need_plot <- function() {
  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    stop("Install ggplot2 to plot fasttrop results.", call. = FALSE)
  }
}

study_theme <- function() {
  ggplot2::theme_minimal(base_size = 12) +
    ggplot2::theme(panel.grid.minor = ggplot2::element_blank(), legend.position = "bottom")
}

#' @rdname plot.fasttrop
#' @export
plot.trop_effects <- function(x, ...) {
  need_plot()
  .data <- NULL
  d <- as.data.frame(x)
  d$key <- d[[1L]]
  event <- identical(attr(x, "by"), "event_time")
  label <- if (event) "Periods since adoption" else names(d)[1L]
  scale <- if (identical(attr(x, "scale"), "relative")) "Relative effect (fraction)" else "Effect"
  p <- ggplot2::ggplot(d, ggplot2::aes(.data$key, .data$estimate)) +
    ggplot2::geom_hline(yintercept = 0, colour = "#677983", linetype = 2)
  note <- "Point estimates only"
  if (any(is.finite(d$conf.low))) {
    simultaneous <- any(is.finite(d$band.low))
    interval <- if (simultaneous) "simultaneous band" else "pointwise intervals"
    note <- sprintf("%g%% %s", 100 * attr(x, "conf.level"), interval)
    if (simultaneous) {
      p <- p + ggplot2::geom_linerange(ggplot2::aes(ymin = .data$band.low, ymax = .data$band.high),
                                         colour = "#0B6E79", linewidth = 1, na.rm = TRUE)
    } else {
      p <- p + ggplot2::geom_linerange(ggplot2::aes(ymin = .data$conf.low, ymax = .data$conf.high),
                                         colour = "#0B6E79", linewidth = 1, na.rm = TRUE)
    }
  }
  if (!is.null(d$inference)) {
    shown <- if (any(is.finite(d$band.low))) d$band.low else d$conf.low
    missing <- sum(!is.finite(shown))
    if (missing) note <- sprintf("%s. Intervals unavailable for %d of %d groups.",
                                 note, missing, nrow(d))
    if (nrow(d) > 1L && !any(is.finite(d$band.low))) {
      note <- paste(note, "Simultaneous band unavailable.")
    }
  }
  p + ggplot2::geom_point(colour = "#103C48", size = 2.6) +
    ggplot2::labs(x = label, y = scale, caption = note) + study_theme()
}

#' @rdname plot.fasttrop
#' @export
plot.trop_sensitivity <- function(x, ...) {
  need_plot()
  .data <- NULL
  d <- as.data.frame(x)
  d$label <- factor(d$scenario, levels = rev(d$scenario))
  ggplot2::ggplot(d, ggplot2::aes(.data$estimate, .data$label)) +
    ggplot2::geom_vline(xintercept = x$estimate[1L], linetype = 2, colour = "#677983") +
    ggplot2::geom_point(ggplot2::aes(shape = .data$status), colour = "#075B67",
                        size = 3, na.rm = TRUE) +
    ggplot2::scale_y_discrete(drop = FALSE) +
    ggplot2::labs(x = "Estimated effect", y = NULL, shape = "Status",
                  caption = sprintf("Dashed line shows the original estimate. Failed scenarios: %d.",
                                    sum(d$status == "error"))) + study_theme()
}

#' @exportS3Method ggplot2::autoplot
autoplot.fasttrop <- function(object, ...) plot.fasttrop(object, ...)

#' @exportS3Method ggplot2::autoplot
autoplot.trop_explanation <- function(object, ...) plot.trop_explanation(object, ...)
