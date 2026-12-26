# Add the selected estimate without leaking the fitted object or its rows.
selected_report <- function(r, x) {
  t <- x$target
  n <- x$steps$n_units[3L]
  r$schema_version <- 2L
  r$target <- t
  r$counts <- x$counts
  r$steps <- x$steps
  r$estimate <- x$estimate
  r$coverage <- x$coverage
  class(r$coverage) <- "data.frame"
  r$study$n_cells <- x$steps$n_cells[3L]
  r$study$n_treated_units <- n
  r$study$n_draws <- r$inference$usable <- x$usable
  r$sample$weighting <- t$weights
  r$limitations[1L] <- sprintf("Equal weight per %s across %d units. %s",
                               if (t$weights == "unit") "unit" else "treated cell", n,
                               if (is.null(t$window)) "All eligible periods." else
                                 sprintf("Event times %g through %g, %s.", t$window[1L],
                                         t$window[2L], if (t$balance) "balanced" else "unbalanced"))
  r$limitations <- c(r$limitations,
                     "The steps change the sample before the weights. Their differences are descriptive.",
                     "Original fit diagnostics precede selected target checks.")
  sign_change <- x$steps$estimate[1L] * x$steps$estimate[3L] < 0
  r$diagnostics <- rbind(r$diagnostics,
    if (identical(x$inference, "degenerate"))
      finding("selected_degenerate", "warning", x$estimate$std.error,
              "No resolvable bootstrap variation in the selected estimate.",
              "Withhold intervals and tests for this target."),
    finding("selected_units", if (n < 5L) "warning" else "info", n,
            "Contributing units after all restrictions.", "Review the sample for inference."),
    finding("selected_change", if (sign_change) "warning" else "info",
            sum(x$steps$change[-1L]), "Change from the original equal-cell estimate.",
            "Confirm the weighting rule and target before interpreting this change."),
    if (r$inference$draws > 0L) {
      finding("selected_draws", if (x$usable < 2L) "error" else if (
        x$usable < r$inference$draws) "warning" else "info", x$usable,
        "Usable bootstrap draws for the selected estimate.", "Review support in the selected sample.")
    })
  r$reproduce <- paste(r$reproduce,
                       paste0("study <- ", deparse1(as.call(c(list(quote(fasttrop::trop_explain),
                                                                  quote(fit)), t)))), sep = "\n")
  r
}

#' Review a study and its optional refits
#'
#' Run the diagnostics for a fit or a selected target. Local bootstrap fits
#' replay grouped draws by default to check event-time uncertainty. The
#' warning for fewer than 200 usable draws is a screening heuristic. More
#' draws do not guarantee valid inference. Check the design and repeat with
#' different seeds. The same object supplies the reference for all comparisons.
#' The backtest always checks the original adoption cohorts. It never
#' conditions on which units had successful post-treatment estimates.
#'
#' @param fit A fasttrop fit or [trop_explain()] result.
#' @param horizon Set a positive horizon to run [trop_backtest()].
#' @inheritParams trop_backtest
#' @param donors Set to TRUE for all never-treated units, or supply unit
#'   labels to [trop_influence()]. FALSE skips donor refits. The report
#'   keeps panel row positions instead of donor labels.
#' @param models Optional named list of models for [trop_compare()].
#' @param check_events Set FALSE to skip replaying event-time draws.
#' @inheritParams trop_compare
#' @return A schema 2 [trop_report()] with a `review` field and optional
#'   `event_inference`, `backtest`, `influence` and `comparison` tables.
#'   The event table excludes unit labels and bootstrap samples.
#'   Stop on `"stop"`, inspect
#'   warnings on `"review"`, and check assumptions even on `"no_flags"`.
#'   This is a review of diagnostics, not a test of causality. The report
#'   includes model labels, column names and warning text. Review before sharing.
#' @examples
#' d <- trop_simulate(16, 10, 6, 3, seed = 26)
#' f <- trop(d, "y", "d", "unit", "time", lambda = c(0, 0, Inf), se = "none")
#' a <- trop_audit(trop_explain(f, "unit"), horizon = 2)
#' a$review
#' a$backtest
#' @export
trop_audit <- function(fit, horizon = NULL, gaps = 0L, seed = 1L,
                       donors = FALSE, models = list(), term = NULL, check_events = TRUE) {
  f <- study_fit(fit)
  r <- trop_report(fit)
  r$schema_version <- 2L
  args <- list(quote(fasttrop::trop_audit),
               if (inherits(fit, "trop_explanation")) quote(study) else quote(fit))
  if (!is.list(models) || is.data.frame(models)) stop("Supply a list of models.", call. = FALSE)
  if (is.logical(donors)) check_flag(donors, "donors")
  if (is.null(donors)) stop("Use FALSE to skip donor checks.", call. = FALSE)
  check_flag(check_events, "check_events")
  if (!check_events) args$check_events <- FALSE
  if (check_events && f$method == "local" && !is.null(f$boot) && any(is.finite(f$tau))) {
    spec <- if (inherits(fit, "trop_explanation")) fit$target else list()
    z <- do.call(trop_effects, c(list(fit = f, by = "event_time", ci = f$ci_type), spec))
    r$event_inference <- as.data.frame(z)
    complete <- attr(z, "n_complete")
    flat <- sum(z$inference == "degenerate")
    missing <- sum(z$inference == "insufficient")
    r$diagnostics <- rbind(r$diagnostics,
      if (flat) finding("event_degenerate", "warning", flat,
                        "Periods with no resolvable bootstrap variation.",
                        "Report estimates only for these periods. Check resampling support."),
      if (missing) finding("event_insufficient", "warning", missing,
                           "Periods with fewer than two usable draws.",
                           "Withhold intervals and inspect coverage."),
      if (nrow(z) > 1L) finding("event_band",
        if (complete < length(f$boot$draws) || any(!is.finite(z$band.low))) "warning" else "info",
        complete, sprintf("Complete draws. Bands available for %d of %d periods.",
                          sum(is.finite(z$band.low)), nrow(z)),
        "Restrict simultaneous claims to supported periods. Check missing draws."))
  }
  if (!is.null(horizon)) {
    r$backtest <- trop_backtest(f, horizon, gaps, seed)
    b <- r$backtest
    r$diagnostics <- rbind(r$diagnostics,
      refit_finding("backtest", b, "Backtest folds with warnings or errors.",
                    "Inspect prediction errors, missing cells and fold tuning."),
      if (any(is.finite(b$placebo))) {
        finding("placebo_max", "info", max(abs(b$placebo), na.rm = TRUE),
                "Largest absolute mean placebo among scored folds.",
                "Interpret in outcome units. Avoid treating a small error as proof.")
      })
    r$limitations <- c(r$limitations,
      "Placebos describe the original adoption cohorts. Small errors do not establish identification.")
    args$horizon <- horizon
    args$gaps <- gaps
    args$seed <- seed
  }
  if (!identical(donors, FALSE)) {
    r$influence <- trop_influence(fit, if (!isTRUE(donors)) donors)
    r$influence$donor <- NULL
    reversed <- sum(r$influence$estimate * r$influence$reference < 0, na.rm = TRUE)
    r$diagnostics <- rbind(r$diagnostics,
      refit_finding("influence", r$influence, "Donor refits with warnings or errors.",
                    "Inspect the largest changes and losses of support."),
      finding("donor_reversals", if (reversed) "warning" else "info", reversed,
              "Omissions that reverse the sign of the estimate.",
              "Review the influence of these units and the magnitude of the changes."))
    r$limitations <- c(r$limitations, "Donor omissions hold penalties and target weights fixed.")
    if (isTRUE(donors)) args$donors <- TRUE else {
      ids <- sort(r$influence$row)
      args$donors <- if (is.null(f$units)) ids else call("[", quote(fit$units), ids)
    }
  }
  if (length(models)) {
    r$comparison <- compare_models(fit, models, term)
    k <- sum(r$comparison$target %in% c("unknown", "different"))
    r$diagnostics <- rbind(r$diagnostics,
      finding("comparison", if (k) "warning" else "info", k,
              "Comparisons with different or unverified targets.",
              "Review units, timing, outcomes, controls, weights and inference."))
    r$limitations <- c(r$limitations,
      "A target match does not check identifying assumptions. Supply the original models list to replay.")
    args$models <- quote(models)
    args$term <- term
  }
  flags <- r$diagnostics$severity
  r$review <- if ("error" %in% flags) "stop" else if ("warning" %in% flags) "review" else "no_flags"
  r$reproduce <- paste(r$reproduce, paste0("report <- ", deparse1(as.call(args))), sep = "\n")
  r
}

refit_finding <- function(code, d, evidence, action) {
  severity <- if (any(d$status == "error")) "error" else if (any(d$status == "warning")) "warning" else "info"
  finding(code, severity, sum(d$status != "ok"), evidence, action)
}

#' Write an offline study bundle
#'
#' Write the same headline to Markdown, Quarto and JSON alongside an R
#' recipe and session information. No network connection is used. The
#' bundle omits raw observations, individual effects, bootstrap rows and
#' external model objects. The recipe expects the original input objects
#' (and `models` for external comparisons). Supply custom diagnostics or
#' sensitivity tables separately. Keep the originals in a secure location.
#'
#' @param x A fit, [trop_explain()] result, [trop_report()] or [trop_audit()].
#' @param path New directory under an existing writable parent. Existing
#'   directories and files are never replaced. Requires jsonlite.
#' @return Character vector of written paths, invisibly. Review labels,
#'   column names, session details and messages before sharing.
#' @examples
#' if (requireNamespace("jsonlite", quietly = TRUE)) {
#'   d <- trop_simulate(16, 10, 6, 3, seed = 26)
#'   f <- trop(d, "y", "d", "unit", "time", lambda = c(0, 0, Inf), se = "none")
#'   paths <- trop_bundle(trop_audit(f), tempfile())
#' }
#' @export
trop_bundle <- function(x, path) {
  if (inherits(x, c("fasttrop", "trop_explanation"))) x <- trop_report(x)
  if (!inherits(x, "trop_report")) stop("Supply a study or report.", call. = FALSE)
  if (!is.character(path) || length(path) != 1L || is.na(path) || !nzchar(path) ||
      file.exists(path) || !dir.exists(dirname(path))) {
    stop("Choose a new directory under an existing parent.", call. = FALSE)
  }
  stage <- tempfile("fasttrop-", tmpdir = dirname(path))
  if (!dir.create(stage)) stop("Unable to stage the bundle.", call. = FALSE)
  on.exit(unlink(stage, recursive = TRUE), add = TRUE)
  files <- c("report.json", "report.md", "report.qmd", "reproduce.R", "session.txt")
  for (name in files[1:3]) trop_export(x, file.path(stage, name))
  recipe <- c("# Supply the original inputs. Review labels and code before running.",
              "# For external comparisons supply the original list named models.",
              x$reproduce)
  if (is.null(x$review)) {
    recipe <- c(recipe, if (!is.null(x$sensitivity)) "# Restore the original sensitivity table separately.",
                if (is.null(x$steps)) "report <- fasttrop::trop_report(fit)" else
                  "report <- fasttrop::trop_report(study)")
  }
  writeLines(enc2utf8(recipe), file.path(stage, files[4L]), useBytes = TRUE)
  writeLines(enc2utf8(utils::capture.output(utils::sessionInfo())), file.path(stage, files[5L]),
             useBytes = TRUE)
  if (file.exists(path) || !file.rename(stage, path)) stop("Could not save the bundle.", call. = FALSE)
  invisible(file.path(path, files))
}
