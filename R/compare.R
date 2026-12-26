#' Compare fitted effects and check their treated observations
#'
#' Combine results without refitting. Only a match on unit and period
#' labels, normalized target weights, outcome name and treated outcomes
#' earns `"matched"`. This checks the target, not identification, controls,
#' treatment coding, tuning or inference. Verify the panel and meaning of
#' identifiers yourself. Coefficients from other estimators need not be ATTs.
#'
#' @param fit A fasttrop fit or [trop_explain()] result as reference.
#' @param ... Additional fitted objects, optionally named. Supports fasttrop,
#'   cfcompare TROP or a single row from `bind_att()`, a did aggregate from
#'   `aggte()`, a fixest model, a fect fit or a synthdid estimate.
#' @param term Exact coefficient name for fixest. Required for multiple
#'   coefficients. Supply a named character vector for multiple models.
#' @details No optional package is attached. Use `did::aggte()` to select an
#'   aggregation explicitly. A fixest coefficient uses its stored table.
#'   The fect adapter reads the overall ATT. The synthdid adapter reports
#'   the point estimate without launching a resampling job. Missing fields
#'   remain missing. Scalar summaries without a cell map are unverified.
#'   With cfcompare installed, `cfcompare::bind_att(fit, other)` also accepts
#'   fasttrop fits and explanations. That table alone cannot check targets.
#'   `cfcompare::counterfactual_matrix()` returns the selected treated
#'   predictions only, with missing values elsewhere. It never imputes
#'   predictions for comparison cells or refits the model.
#' @return A data frame with source estimates and available uncertainty,
#'   target status, explanation and descriptive difference from the
#'   reference. Differences are withheld for unknown or different targets.
#' @examples
#' d <- trop_simulate(16, 10, 6, 3, seed = 42)
#' f <- trop(d, "y", "d", "unit", "time", lambda = c(.2, .5, 1), se = "none")
#' trop_compare(f, short = trop_explain(f, "unit", c(0, 1)))
#' @export
trop_compare <- function(fit, ..., term = NULL) {
  compare_models(fit, list(...), term)
}

compare_models <- function(fit, models, term) {
  if (!is.list(models) || is.data.frame(models) || !length(models)) {
    stop("Supply at least one model to compare.", call. = FALSE)
  }
  labels <- names(models)
  if (is.null(labels)) labels <- rep("", length(models))
  blank <- !nzchar(labels)
  if (any(blank)) labels[blank] <- paste("Model", which(blank))
  if (anyNA(labels) || anyDuplicated(c("Reference", labels))) {
    stop("Use distinct model names other than Reference.", call. = FALSE)
  }
  if (!is.null(term) && (!is.character(term) || !length(term) || anyNA(term) ||
      any(!nzchar(term)) || (is.null(names(term)) && length(term) != 1L) ||
      anyDuplicated(names(term)) || !all(names(term) %in% labels))) {
    stop("Use one coefficient name or a vector named by model.", call. = FALSE)
  }
  ref <- native_result(fit)
  ref$row$model <- "Reference"
  ref$row$target <- "reference"
  ref$row$reason <- "Original target for this comparison."
  ref$row$difference <- 0
  rows <- lapply(seq_along(models), function(i) {
    key <- labels[i]
    select <- if (is.null(names(term))) term else if (key %in% names(term)) term[[key]]
    z <- model_result(models[[i]], select)
    check <- check_target(ref, z)
    z$row$model <- key
    z$row$target <- check[1L]
    z$row$reason <- check[2L]
    z$row$difference <- if (check[1L] == "matched") z$row$estimate - ref$row$estimate else NA_real_
    z$row
  })
  out <- do.call(rbind, c(list(ref$row), rows))
  rownames(out) <- NULL
  out[c("model", "engine", "effect", "estimate", "std.error", "conf.low", "conf.high",
        "outcome", "n_units", "n_cells", "target", "reason", "difference")]
}

effect_result <- function(engine, effect, estimate, se = NULL, low = NULL, high = NULL,
                          outcome = NULL, units = NULL, cells = NULL, map = NULL) {
  scalar <- function(x) if (is.numeric(x) && length(x) == 1L && is.finite(x)) as.numeric(x) else NA_real_
  if (is.na(scalar(estimate))) stop("Expected one finite effect from ", engine, ".", call. = FALSE)
  if (!is.character(outcome) || length(outcome) != 1L || !nzchar(outcome)) outcome <- NA_character_
  row <- data.frame(engine = engine, effect = as.character(effect), estimate = scalar(estimate),
                    std.error = scalar(se), conf.low = scalar(low), conf.high = scalar(high),
                    outcome = outcome, n_units = scalar(units), n_cells = scalar(cells),
                    stringsAsFactors = FALSE)
  list(row = row, map = map)
}

cell_map <- function(unit, time, weight, y) {
  if (is.null(unit) || is.null(time) || !is.numeric(y) || !length(y) ||
      any(!is.finite(y)) || anyNA(unit) || anyNA(time)) return(NULL)
  d <- data.frame(unit = as.character(unit), time = as.character(time), weight = weight, y = y)
  if (anyDuplicated(d[c("unit", "time")]) || any(!nzchar(d$unit)) || any(!nzchar(d$time))) {
    return(NULL)
  }
  d[order(d$unit, d$time, method = "radix"), ]
}

native_result <- function(x) {
  f <- study_fit(x)
  w <- study_weights(x)
  pos <- which(w > 0, arr.ind = TRUE)
  map <- cell_map(f$units[pos[, 1L]], f$times[pos[, 2L]], w[w > 0], observed_matrix(f)[w > 0])
  e <- study_estimate(x)
  effect <- if (inherits(x, "trop_explanation")) e$term else paste("TROP", f$method)
  effect_result("fasttrop", effect, e$estimate, e$std.error, e$conf.low, e$conf.high,
                f$settings$columns$outcome, sum(rowSums(w) > 0), nrow(pos), map)
}

check_target <- function(a, b) {
  if (all(!is.na(c(a$row$outcome, b$row$outcome))) && a$row$outcome != b$row$outcome) {
    return(c("different", "Outcome names differ."))
  }
  if (is.null(a$map) || is.null(b$map)) {
    return(c("unknown", "Cell identities, observed outcomes or weights unavailable."))
  }
  x <- a$map
  y <- b$map
  if (!identical(x$unit, y$unit) || !identical(x$time, y$time)) {
    return(c("different", "Treated units or periods differ."))
  }
  if (any(abs(x$weight - y$weight) > 1e-12)) return(c("different", "Treated cell weights differ."))
  if (!all(x$y == y$y)) return(c("different", "Observed treated outcomes differ."))
  if (anyNA(c(a$row$outcome, b$row$outcome))) return(c("unknown", "Outcome name unavailable."))
  c("matched", "Same named outcome, treated observations and weights.")
}

model_result <- function(x, term) {
  if (inherits(x, c("fasttrop", "trop_explanation"))) return(native_result(x))
  if (inherits(x, "cf_att_tbl")) {
    if (nrow(x) != 1L) stop("Select one comparison row at a time.", call. = FALSE)
    return(effect_result("cfcompare", x$method, x$estimate, x$std.error, x$conf.low,
                         x$conf.high, x$outcome, x$n_treated_units, x$n_treated_cells))
  }
  if (inherits(x, "trop") && is.data.frame(x$tau_cells)) {
    d <- x$tau_cells
    map <- NULL
    if (nrow(d) > 0L && all(c("unit", "time", "tau", "y") %in% names(d)) &&
        all(is.finite(d$tau)) && isTRUE(all.equal(mean(d$tau), as.numeric(x$estimate)))) {
      map <- cell_map(d$unit, d$time, rep(1 / nrow(d), nrow(d)), d$y)
    }
    return(effect_result("cfcompare", "TROP", x$estimate, x$std.error, x$conf.low, x$conf.high,
                         x$outcome, x$pattern$n_treated_units, x$pattern$n_treated_cells, map))
  }
  if (inherits(x, "MP")) stop("Choose an aggregation with did::aggte() first.", call. = FALSE)
  if (inherits(x, "AGGTEobj")) {
    return(effect_result("did", paste("ATT", x$type), x$overall.att, x$overall.se,
                         outcome = x$DIDparams$yname))
  }
  if (inherits(x, "fixest")) {
    tab <- x$coeftable
    if (is.null(term) && NROW(tab) == 1L) term <- rownames(tab)[1L]
    if (is.null(term) || !term %in% rownames(tab)) {
      stop("Choose an exact fixest coefficient with term.", call. = FALSE)
    }
    return(effect_result("fixest", term, tab[term, 1L], tab[term, 2L],
                         outcome = if (is.name(x$fml[[2L]])) as.character(x$fml[[2L]])))
  }
  if (inherits(x, "fect")) {
    tab <- x[["est.avg"]]
    get_col <- function(key) if (key %in% colnames(tab)) tab[1L, key]
    return(effect_result("fect", "ATT", x[["att.avg"]], get_col("S.E."),
                         get_col("CI.lower"), get_col("CI.upper"), x[["Y"]], x$Ntr))
  }
  if (inherits(x, "synthdid_estimate")) {
    setup <- attr(x, "setup")
    n <- nrow(setup$Y) - setup$N0
    return(effect_result("synthdid", "Block ATT", as.numeric(x), units = n,
                         cells = n * (ncol(setup$Y) - setup$T0)))
  }
  stop("Unsupported model. See help('trop_compare').", call. = FALSE)
}

# Use delayed registration so loading fasttrop never loads cfcompare.
#' @exportS3Method cfcompare::as_att
as_att.fasttrop <- function(x, method = NULL, ...) {
  r <- native_result(x)$row
  f <- study_fit(x)
  if (is.null(method)) method <- r$effect
  if (!is.character(method) || length(method) != 1L || is.na(method) || !nzchar(method)) {
    stop("Supply a single method name.", call. = FALSE)
  }
  diag <- trop_diagnose(f)
  note <- c(if (inherits(x, "trop_explanation")) r$effect else "Equal cells",
            if (is.null(f$boot)) "point estimate only" else if (!is.finite(r$conf.low))
              "interval unavailable" else
              sprintf("%g%% %s CI", 100 * f$conf.level, f$ci_type),
            diag$code[diag$severity != "info"])
  d <- data.frame(method = method, estimate = r$estimate, std.error = r$std.error,
                  conf.low = r$conf.low, conf.high = r$conf.high,
                  n_treated_cells = as.integer(r$n_cells), n_treated_units = as.integer(r$n_units),
                  outcome = r$outcome, engine = "fasttrop", rank = NA_integer_,
                  note = paste(note, collapse = " / "))
  class(d) <- c("cf_att_tbl", "data.frame")
  d
}

#' @exportS3Method cfcompare::as_att
as_att.trop_explanation <- as_att.fasttrop

#' @exportS3Method cfcompare::counterfactual_matrix
counterfactual_matrix.fasttrop <- function(object, ...) {
  f <- study_fit(object)
  pred <- observed_matrix(f) - f$tau
  if (inherits(object, "trop_explanation")) pred[study_weights(object) == 0] <- NA_real_
  dimnames(pred) <- list(f$units, f$times)
  pred
}

#' @exportS3Method cfcompare::counterfactual_matrix
counterfactual_matrix.trop_explanation <- counterfactual_matrix.fasttrop
