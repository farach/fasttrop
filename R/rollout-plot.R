rollout_plot <- function(fit, window = NULL) {
  .data <- NULL
  if (fit$method != "local") stop("Rollout plots require a local fit.", call. = FALSE)
  ev <- event_membership(fit)
  if (!any(is.finite(ev))) stop("No event estimates to plot.", call. = FALSE)
  if (is.null(window)) window <- range(ev, na.rm = TRUE)
  same <- trop_effects(fit, window = window, balance = TRUE, n_boot = 0)
  pool <- trop_effects(fit, window = window, n_boot = 0)
  at <- pool$event_time
  start <- col(ev) - ev
  in_window <- ev %in% at
  cohorts <- sort(unique(start[in_window]))
  if (any(cohorts < 1 | cohorts > ncol(ev)) ||
      any(vapply(seq_len(nrow(ev)), function(i) {
        length(unique(start[i, is.finite(start[i, ])])) > 1L
      }, logical(1)))) {
    stop("Use a single adoption date in the panel for each unit.", call. = FALSE)
  }
  labels <- paste("Start", (fit$times %||% seq_len(ncol(ev)))[cohorts])
  grid <- expand.grid(event_time = at, cohort = cohorts)
  # Aggregate cells once, retaining explicit blanks beyond a cohort's follow-up.
  key <- match(ev[in_window], at) + length(at) * (match(start[in_window], cohorts) - 1L)
  means <- tapply(fit$tau[in_window], factor(key, levels = seq_len(nrow(grid))), mean)
  ordered <- c(labels, "All available", "Same units", "Units available")
  d <- data.frame(event_time = rep(at, length(ordered)),
                  series = factor(rep(ordered, each = length(at)), levels = rev(ordered)),
                  estimate = c(as.numeric(means), pool$estimate, same$estimate, rep(NA_real_, length(at))))
  count <- d$series == "Units available"
  d$label <- ifelse(is.na(d$estimate), "-", sprintf("%+.2g", d$estimate))
  d$label[count] <- as.character(pool$n_units)
  ggplot2::ggplot(d, ggplot2::aes(factor(.data$event_time), .data$series)) +
    ggplot2::geom_tile(ggplot2::aes(fill = .data$estimate), width = .96, height = .94) +
    ggplot2::scale_fill_gradient2(low = "#EAA98D", mid = "#F8F7EF", high = "#78C4C3",
                                  midpoint = 0, na.value = "#EDF0F2", guide = "none") +
    ggplot2::geom_text(ggplot2::aes(label = .data$label), colour = "#102F3C", size = 3.6) +
    ggplot2::labs(x = "Periods since adoption", y = NULL,
                  caption = sprintf("Point estimates only. %d units contribute throughout. A dash means no data.",
                                    same$n_units[1L])) +
    study_theme() + ggplot2::theme(panel.grid = ggplot2::element_blank())
}
