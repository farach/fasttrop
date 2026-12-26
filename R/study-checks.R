#' Check a panel before fitting and diagnose a fitted study
#'
#' `trop_check()` examines the design without fitting an outcome model.
#' `trop_diagnose()` adds support, weighting, tuning and bootstrap checks.
#' Treat errors as reasons to stop and warnings as questions to investigate.
#' A clean check cannot establish identification or rule out anticipation.
#' The design screen checks row and period coverage. The fitted model also
#' checks whether the untreated observations connect each target unit to
#' its period. The block-design theorem assumes fixed weights.
#'
#' @inheritParams trop
#' @param fit A fasttrop fit.
#' @return A data frame with stable `code`, `severity` (info, warning or
#'   error), numeric `value`, `evidence` and suggested `action`. Counts refer
#'   to the input panel or the fit named by each row. A malformed panel
#'   returns an error row. No rows contain unit identifiers for valid inputs.
#' @examples
#' d <- trop_simulate(16, 10, 6, 3, seed = 42)
#' trop_check(d, "y", "d", "unit", "time")
#' f <- trop(d, "y", "d", "unit", "time", lambda = c(.2, .5, 1), se = "none")
#' trop_diagnose(f)
#' @export
trop_check <- function(data, outcome, treatment, unit, time, target = NULL,
                       event_time = NULL, covariates = NULL, method = c("local", "global"),
                       strata = NULL) {
  tryCatch({
    method <- match.arg(method)
    p <- panel_matrices(data, outcome, treatment, unit, time, covariates,
                        target = target, event_time = event_time, strata = strata)
    z <- as_panel_inputs(p$Y, p$W)
    p$event <- as_event_time(p$event, z$W, z$obs, p$units)
    if (!is.null(p$target)) p$target <- as_target(p$target, z$W)
    out <- screen_panel(z$W, z$Y, p$target, p$event,
                        if (is.null(p$event)) length(p$ambiguous) else 0L)
    if (method == "global") {
      design <- trop_design(z$W, z$obs)
      never <- nrow(z$W) - design$n_treated_units
      if (design$type != "block" || never < 2L || !is.null(p$target)) {
        out <- rbind(out, finding("global_design", "error", never,
                                 "The requested global fit is incompatible with this panel.",
                                 "Global requires a block, two never-treated units and no target filter."))
      }
    }
    out
  }, error = function(e) {
    finding("invalid_panel", "error", NA_real_, conditionMessage(e),
            "Correct the input and repeat the check.")
  })
}

finding <- function(code, severity, value, evidence, action) {
  data.frame(code = code, severity = severity, value = as.numeric(value),
             evidence = evidence, action = action, stringsAsFactors = FALSE)
}

screen_panel <- function(W, Y, target, event, ambiguous) {
  on <- W == 1L
  active <- on & is.finite(Y)
  if (!is.null(target)) active <- active & target
  controls <- !on & is.finite(Y)
  units <- sum(rowSums(active) > 0)
  rev <- sum(rowSums(W[, -1, drop = FALSE] < W[, -ncol(W), drop = FALSE]) > 0)
  starts <- max.col(on, ties.method = "first")[rowSums(on) > 0]
  design <- if (!length(starts)) "untreated" else if (rev) "general" else if (
    length(unique(starts)) > 1L) "staggered" else "block"
  unsupported <- sum(active & (rowSums(controls)[row(W)] == 0L |
                               colSums(controls)[col(W)] == 0L))
  n <- sum(active)
  missing <- sum(!is.finite(Y))
  pre <- if (is.null(event)) 0L else sum(on & event < 0, na.rm = TRUE)
  rbind(
    finding("design", if (design == "block") "info" else "warning",
            length(unique(starts)), paste(design, "design. Value counts distinct starts."),
            "The triple robustness proof covers a block design with fixed weights."),
    finding("target_cells", if (n) "info" else "error", n,
            "Treated cells with an outcome in the target.", "Confirm the intended population."),
    finding("treated_units", if (units < 5L) "warning" else "info", units,
            "Units contributing target outcomes.", "Unit bootstrap inference needs many treated units."),
    if (rev) finding("reversals", "warning", rev, "Units that stop treatment.",
                     "Check carryover and dynamic effects before using later controls."),
    if (ambiguous > 0) finding("ambiguous_start", "warning", ambiguous,
                              "Units missing rows before adoption.", "Supply true event times."),
    if (missing) finding("missing_outcomes", "warning", missing,
                         "Missing outcomes, including absent rows.", "Check why observations are missing."),
    if (!any(controls)) finding("no_controls", "error", 0, "No observed untreated cells.",
                                "Check treatment coding and comparison periods."),
    if (unsupported) finding("unsupported_cells", if (unsupported == n) "error" else "warning",
                             unsupported, "Target cells without unit or period controls.",
                             "Review coverage and the population left in the estimate."),
    finding("anticipation", if (pre && any(active & event < 0, na.rm = TRUE)) "warning" else "info",
            pre, "Marked treated cells before event time zero. Timing needs external evidence.",
            "Use trop_rollout() to keep anticipated exposure out of controls and specify a target.")
  )
}

check_study <- function(fit) {
  if (!inherits(fit, "fasttrop") || is.null(fit$panel) || is.null(fit$tau)) {
    stop("Supply a fit from fasttrop::trop() or fasttrop::trop_matrix().", call. = FALSE)
  }
}

#' @rdname trop_check
#' @export
trop_diagnose <- function(fit) {
  check_study(fit)
  p <- fit$panel
  y <- p$Y
  # Excluded observed cells are known to be present, but their outcomes
  # were withheld from the fit. They never qualify as controls.
  if (!is.null(p$excluded)) y[p$excluded] <- 0
  a <- fit$settings$ambiguous_starts
  base <- screen_panel(p$W, y, if (!is.null(p$excluded)) !p$excluded, p$event,
                       if (is.null(a)) 0L else a)
  cv <- fit$cv
  b <- fit$boot
  n <- sum(is.finite(fit$tau))
  issues <- function(code, count, evidence, action) {
    if (isTRUE(count > 0)) finding(code, "warning", count, evidence, action)
  }
  groups <- NULL
  if (fit$method == "local" && n) {
    e <- event_membership(fit)
    membership <- unique(cbind(row(e)[!is.na(e)], e[!is.na(e)]))
    k <- length(unique(membership[, 2L]))
    varying <- sum(tabulate(membership[, 1L], nrow(e)) < k & rowSums(!is.na(e)) > 0)
    unit <- trop_effects(fit, "overall", n_boot = 0, weights = "unit")$estimate
    groups <- rbind(
      issues("composition", varying, "Units missing at least one observed event time.",
             "Compare the same units over a common window with balance = TRUE."),
      finding("unit_weighted", if (sign(unit) * sign(fit$estimate) < 0) "warning" else "info", unit,
              sprintf("Equal-unit estimate. Equal-cell estimate is %.8g.", fit$estimate),
              "Choose the population and weights from the research question.")
    )
  }
  rbind(base, groups,
        finding("estimated_cells", if (n) "info" else "error", n,
                "Treated cells with finite estimates.", "Compare with the target count."),
        issues("skipped", fit$n_skipped, "Target cells without support.", "Inspect trop_cells() for local fits."),
        issues("nonconvergence", fit$n_nonconverged, "Point fits did not converge.", "Increase max_iter and compare."),
        issues("failed", fit$n_failed, "Point fits failed.", "Review the data and numerical scale."),
        issues("dropped_covariates", length(fit$covariates$dropped), "Covariates dropped.", "Check collinearity."),
        issues("cv_boundary", length(cv$boundary), paste(cv$boundary, collapse = ", "), "Widen the tuning grid."),
        issues("cv_cycles", as.integer(identical(cv$fixed_point, FALSE)),
               "Placebo tuning did not reach a fixed point.", "Review max_cycles and the tuning grid."),
        issues("cv_incomplete", cv$n_cells - cv$n_valid_chosen, "Missing scores at selected penalties.",
               "Review the tuning sample and grid."),
        issues("cv_fit", cv$n_nonconverged + cv$n_failed, "Tuning fits failed or did not converge.",
               "Inspect the search trace and solver limits."),
        issues("cv_selected", cv$n_nonconverged_chosen + cv$n_failed_chosen,
               "Tuning fits failed or did not converge at the selected penalties.",
               "Inspect the chosen score and repeat tuning with stricter solver controls."),
        if (is.null(b)) finding("no_bootstrap", "info", 0, "Point estimate only.",
                                "Do not report uncertainty from this fit.") else
          finding("usable_draws", if (sum(is.finite(b$draws)) < 2) "error" else if (b$n_failed) "warning" else "info",
                  sum(is.finite(b$draws)), sprintf("Usable draws out of %d.", length(b$draws)),
                  "Check the number and composition of draws before inference."),
        if (!is.null(b) && sum(is.finite(b$draws)) < 200L)
          finding("few_draws", "warning", sum(is.finite(b$draws)),
                  "Fewer than 200 usable draws. Tail estimates may be unstable.",
                  "Increase n_boot and check stability across seeds."),
        if (!is.null(b) && negligible_spread(fit$std.error,
            max(outcome_scale(fit$estimate, fit$observed), abs(b$draws[is.finite(b$draws)]))))
          finding("degenerate", "warning", fit$std.error,
                  "No resolvable bootstrap variation in the overall estimate.",
                  "Withhold intervals and tests. Check the design and resampling units."),
        issues("bootstrap_support", sum(b$diagnostics$n_dropped > 0),
               "Draws losing target cells.", "Check support and resampling strata."),
        issues("bootstrap_fit", sum(b$diagnostics$n_nonconverged + b$diagnostics$n_failed > 0),
               "Draws with failed or unconverged fits.", "Inspect fit$boot$diagnostics and refit."))
}

event_membership <- function(fit) {
  p <- fit$panel
  g <- effect_groups("event_time", p$W, fit$tau, NULL, fit$units, fit$times,
                     event_given = p$event, allow_empty = TRUE)
  e <- g$event
  e[is.na(g$id)] <- NA
  e
}
