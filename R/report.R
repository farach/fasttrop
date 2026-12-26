#' Prepare a study report and export it for people or software
#'
#' A fit reports the overall equal-cell effect. A [trop_explain()] result
#' reports the chosen population, weights and interval. It records sample
#' restrictions, support, tuning, inference, warnings and code to rerun
#' the fit. Supply the original data as `panel` (or the original matrices
#' and any optional inputs named in the code). Custom bootstrap rows must
#' be supplied separately. Randomized runs without a seed may differ.
#' Keep the input data and the fitted R object for full reproducibility.
#' Review column names, scenario labels and diagnostics before sharing.
#' The export omits the raw panel, individual effects and bootstrap rows.
#'
#' @param fit A fit from fasttrop 0.6.0 or later or a [trop_explain()] result.
#' @param diagnostics A table from [trop_diagnose()] for this fit.
#' @param sensitivity Optional table from [trop_sensitivity()] for this fit.
#' @param file Optional output path ending in `.json`, `.md` or `.qmd`.
#'   JSON requires jsonlite. Quarto can render the self-contained text of
#'   a QMD report without executing the reproduction code.
#' @param x A report, audit, explanation or fit to export.
#' @param ... Unused.
#' @return `trop_report()` returns a printable list. `trop_export()`
#'   writes the file and returns its path invisibly. JSON schema 1 uses
#'   arrays of records for tables, null for missing values and strings
#'   for infinite penalties. Schema 2 adds selected targets or an audit.
#'   The estimate is in outcome units. See [trop_bundle()] for multiple files.
#' @examples
#' panel <- trop_simulate(16, 10, 6, 3, seed = 11)
#' fit <- trop(panel, "y", "d", "unit", "time", lambda = c(.2, .5, 1), se = "none")
#' report <- trop_report(fit, sensitivity = trop_sensitivity(fit))
#' report$estimate
#' trop_export(report, tempfile(fileext = ".md"))
#' @export
trop_report <- function(fit, diagnostics = trop_diagnose(fit), sensitivity = NULL, file = NULL) {
  selected <- if (inherits(fit, "trop_explanation")) fit
  fit <- study_fit(fit)
  check_study(fit)
  if (is.null(fit$settings)) stop("Refit with fasttrop 0.6.0 or later.", call. = FALSE)
  if (!is.data.frame(diagnostics) ||
      !all(c("code", "severity", "value", "evidence", "action") %in% names(diagnostics))) {
    stop("Use diagnostics from trop_diagnose().", call. = FALSE)
  }
  if (!is.null(sensitivity) && !inherits(sensitivity, "trop_sensitivity")) {
    stop("Use a table from trop_sensitivity().", call. = FALSE)
  }
  cv <- fit$cv
  b <- fit$boot
  coverage <- NULL
  if (fit$method == "local") {
    coverage <- trop_cells(fit)
    class(coverage) <- "data.frame"
  }
  control <- study_control(fit)
  note <- c("The ATT gives equal weight to each treated cell with an estimate.",
            "Checks cannot establish causal identification. Review timing and untreated comparisons.",
            if (fit$design != "block") "The block-design guarantee does not cover this design.",
            if (fit$design == "general") "Check for carryover after treatment stops.",
            if (is.null(b)) "No bootstrap. The fit provides point estimates only." else
              "The bootstrap holds selected penalties fixed and needs many treated units.",
            if (!is.null(sensitivity)) "Scenario differences are descriptive. Changing weights or samples changes the question.",
            if (is.null(fit$settings$seed)) "No seed recorded. Random draws may differ on replay.")
  report <- list(
    schema_version = 1L, package = fit$package, runtime = fit$settings$runtime,
    study = glance.fasttrop(fit), estimate = tidy.fasttrop(fit, conf.int = TRUE),
    parameters = as.list(fit$lambda), control = control, settings = fit$settings,
    sample = list(weighting = "cell", treated = sum(fit$panel$W == 1L),
                  excluded = fit$n_excluded_cells, skipped = fit$n_skipped,
                  missing = sum(fit$panel$W == 1L & !is.finite(fit$panel$Y)) - fit$n_excluded_cells,
                  demean = fit$demean, covariates = fit$covariates$used,
                  covariate_method = fit$covariates$method),
    tuning = if (is.null(cv)) list(criterion = "fixed") else
      cv[intersect(names(cv), c("criterion", "n_cells", "score", "n_sets", "set_size",
                                "n_valid_chosen", "n_evals", "boundary", "fixed_point",
                                "n_nonconverged_chosen", "n_failed_chosen"))],
    inference = list(method = if (is.null(b)) "none" else "bootstrap",
                     resample = b$resample, stratified = b$strata, draws = length(b$draws),
                     usable = sum(is.finite(b$draws)), interval = fit$ci_type, level = fit$conf.level),
    diagnostics = diagnostics, coverage = coverage, sensitivity = sensitivity,
    sensitivity_window = attr(sensitivity, "window"), limitations = note,
    reproduce = study_code(fit, control)
  )
  if (!is.null(selected)) report <- selected_report(report, selected)
  class(report) <- "trop_report"
  if (!is.null(file)) trop_export(report, file)
  report
}

study_control <- function(fit) {
  a <- unclass(fit$control)
  a$warm <- as.logical(a$warm)
  a$throttle <- as.logical(a$throttle)
  a$solver <- if (a$solver == 1L) "block" else "prox"
  a$svd <- if (a$svd == 1L) "full" else "auto"
  a$time_center <- if (a$time_center == 1L) "midpoint" else "python"
  a
}

study_code <- function(f, control) {
  s <- f$settings
  cv <- f$cv
  b <- f$boot
  long <- !is.null(s$columns)
  args <- if (long) c(list(quote(fasttrop::trop), data = quote(panel)), s$columns) else
    list(quote(fasttrop::trop_matrix), Y = quote(Y), W = quote(W),
         X = if (!is.null(f$covariates)) quote(X),
         target = if (s$target) quote(target),
         event_time = if (!is.null(f$panel$event)) quote(event_time),
         strata = if (isTRUE(b$strata)) quote(strata))
  args$method <- f$method
  if (is.null(cv)) {
    args$lambda <- f$lambda
  } else {
    args$grid <- if (s$auto_grid) "auto" else s$grid
    args$max_cycles <- s$max_cycles
    if (f$method == "local") args$cv_cells <- cv$n_cells else {
      args$n_placebo <- cv$n_sets
      args$placebo_size <- cv$set_size
    }
  }
  args$covariate_method <- f$covariates$method
  args$demean <- f$demean
  args$seed <- s$seed
  args$se <- if (is.null(b)) "none" else "bootstrap"
  if (!is.null(b)) {
    if (b$resample == "custom") args$boot_rows <- quote(boot_rows) else {
      args$resample <- b$resample
      args$n_boot <- length(b$draws)
    }
  }
  args$ci <- f$ci_type
  args$conf_level <- f$conf.level
  args$control <- as.call(c(list(quote(fasttrop::trop_control)), control))
  code <- as.call(c(args[1L], Filter(Negate(is.null), args[-1L])))
  opts <- c("keepInteger", "keepNA", "niceNames", "showAttributes", "digits17")
  paste0("fit <- ", paste(trimws(deparse(code, width.cutoff = 85L, control = opts),
                                 which = "right"), collapse = "\n"))
}

#' @rdname trop_report
#' @export
print.trop_report <- function(x, ...) {
  cat(paste(report_text(x), collapse = "\n"), "\n")
  invisible(x)
}

# User labels stay inside literal code blocks in Markdown and Quarto.
literal_block <- function(lines, language = "") {
  lines <- enc2utf8(lines)
  fence <- strrep("`", 1L + max(2L, nchar(gsub("[^`]", "", lines))))
  c(paste0(fence, language), lines, fence, "")
}

# Escape markup and Quarto shortcodes in user-supplied labels.
report_cell <- function(x) {
  if (is.numeric(x)) x <- as.character(signif(x, 6L))
  x <- as.character(x)
  x[is.na(x)] <- "NA"
  x <- gsub("[\r\n\t]+", " ", x)
  for (ch in c("&", "<", ">", "|", "`", "\\", "[", "]", "*", "_", "{", "}", "$", "@", "!")) {
    x <- gsub(ch, paste0("&#", utf8ToInt(ch), ";"), x, fixed = TRUE)
  }
  x
}

table_block <- function(d) {
  line <- function(x) paste0("| ", paste(x, collapse = " | "), " |")
  header <- line(gsub("_", " ", names(d), fixed = TRUE))
  cells <- lapply(d, report_cell)
  records <- vapply(seq_len(nrow(d)), function(i) line(vapply(cells, `[`, "", i)), "")
  c(header, line(rep("---", ncol(d))), records, "")
}

# Keep refit tables narrow and retain the link from each row to its warnings.
refit_table <- function(d) {
  notes <- unique(d$detail[nzchar(d$detail)])
  id <- match(d$detail, notes)
  d$status <- ifelse(is.na(id), d$status, paste(d$status, id))
  d$detail <- NULL
  c(table_block(d), if (length(notes)) c(paste0("- Note ", seq_along(notes), ". ",
                                                report_cell(notes)), ""))
}

backtest_table <- function(d) {
  d$holdout <- paste(d$first, d$last, sep = " to ")
  d$coverage <- paste(d$scored, d$planned, sep = "/")
  refit_table(d[c("start", "holdout", "coverage", "placebo", "rmse", "tuning", "status", "detail")])
}

influence_table <- function(d) {
  d$support <- paste(d$supported, d$selected, sep = "/")
  refit_table(d[c("row", "estimate", "change", "support", "status", "detail")])
}

report_text <- function(r) {
  s <- r$study
  e <- r$estimate
  i <- r$inference
  diag <- r$diagnostics
  diag$check <- paste(diag$severity, gsub("_", " ", diag$code, fixed = TRUE))
  diag <- diag[c("check", "value", "evidence", "action")]
  sens <- r$sensitivity
  if (!is.null(sens)) {
    flagged <- nzchar(sens$detail)
    notes <- if (any(flagged)) paste0(sens$scenario[flagged], ". ", sens$detail[flagged])
    sens$detail <- NULL
  }
  c("# Treatment effects", "",
    if (!is.null(r$review)) c(switch(r$review,
      stop = "**Stop and resolve the errors below before reporting the estimate.**",
      review = "**Review the flagged checks before interpreting the estimate.**",
      no_flags = "No checks raised a flag. Review the assumptions before interpreting the estimate."), ""),
    if (!is.null(r$steps)) sprintf("The selected target gives equal weight to each %s across %d units.",
                                  if (r$sample$weighting == "unit") "unit" else "treated cell",
                                  s$n_treated_units),
    sprintf("The %s estimate for this %s design is %.6g outcome units across %d treated cells.",
            s$method, s$design, e$estimate, s$n_cells),
    if (is.finite(e$conf.low)) sprintf("The %g%% %s interval is [%.6g, %.6g].",
                                         100 * i$level, i$interval, e$conf.low, e$conf.high),
    sprintf("The panel has %d units and %d periods. The original target excludes %d observed treated cells.",
            s$n_units, s$n_periods, r$sample$excluded),
    if (i$draws) sprintf("The fit used %d of %d bootstrap draws.", i$usable, i$draws),
    if (!is.null(r$steps)) c("", "## Selected target", "", table_block(r$steps)),
    "", "## Interpretation", "", paste("-", r$limitations),
    "", "## Diagnostics", "", table_block(diag),
    if (!is.null(r$event_inference)) c("## Event-time inference", "",
      table_block(r$event_inference[c("event_time", "estimate", "inference", "n_draws",
                                      "band.low", "band.high")])),
    if (!is.null(r$backtest)) c("## Pre-treatment backtest", "",
      "Start and holdout refer to panel columns. Coverage counts scored cells out of those planned.",
      "", backtest_table(r$backtest)),
    if (!is.null(r$influence)) c("## Donor influence", "",
      "Row identifies the omitted donor in the original panel. Support counts retained target cells.",
      "", influence_table(r$influence)),
    if (!is.null(r$comparison)) c("## Model comparison", "",
      table_block(r$comparison[c("model", "engine", "effect", "estimate", "std.error",
                                "target", "difference")]),
      paste0("- ", report_cell(r$comparison$model), ". ", report_cell(r$comparison$reason)), ""),
    if (!is.null(r$coverage)) c("## Event coverage", "", table_block(r$coverage)),
    if (!is.null(r$sensitivity)) c("## Sensitivity", "",
      if (!is.null(r$sensitivity_window)) sprintf("Event window from %g through %g.",
                                                  r$sensitivity_window[1], r$sensitivity_window[2]),
      "", table_block(sens), if (length(notes)) c(paste("-", report_cell(notes)), "")),
    "## Reproduce the fit", "",
    sprintf("Use fasttrop %s and the original inputs. Supply custom draws separately.", r$package$version),
    sprintf("Selected penalties were %g for time, %g for units and %g for the low-rank term.",
            r$parameters$time, r$parameters$unit, r$parameters$nn),
    "", literal_block(r$reproduce, "r"))
}

#' @rdname trop_report
#' @export
trop_export <- function(x, file) {
  if (inherits(x, c("fasttrop", "trop_explanation"))) x <- trop_report(x)
  if (!inherits(x, "trop_report")) stop("Supply a fit or report.", call. = FALSE)
  if (!is.character(file) || length(file) != 1L || is.na(file) || !nzchar(file)) {
    stop("Supply a single file path.", call. = FALSE)
  }
  ext <- tolower(tools::file_ext(file))
  if (ext == "json") {
    if (!requireNamespace("jsonlite", quietly = TRUE)) stop("Install jsonlite for JSON output.", call. = FALSE)
    obj <- unclass(x)
    if (!is.null(obj$backtest)) {
      obj$backtest$lambda_nn <- I(lapply(obj$backtest$lambda_nn, function(z) {
        if (is.infinite(z)) "Inf" else z
      }))
    }
    if (!is.null(obj$sensitivity)) obj$sensitivity <- as.data.frame(obj$sensitivity)
    obj$parameters <- lapply(obj$parameters, function(v) if (is.infinite(v)) "Inf" else v)
    if (!is.null(obj$settings$grid)) {
      obj$settings$grid <- lapply(obj$settings$grid, function(v) {
        I(lapply(v, function(z) if (is.infinite(z)) "Inf" else z))
      })
    }
    jsonlite::write_json(obj, file, auto_unbox = TRUE, pretty = TRUE, digits = NA,
                         na = "null", null = "null", dataframe = "rows")
  } else if (ext %in% c("md", "qmd")) {
    header <- if (ext == "qmd") c("---", "format: html", "execute:", "  enabled: false", "---", "")
    writeLines(enc2utf8(c(header, report_text(x))), file, useBytes = TRUE)
  } else stop("Choose a .json, .md or .qmd file.", call. = FALSE)
  invisible(file)
}
