#' Outcomes without treatment and relative effects
#'
#' `trop_counterfactual()` subtracts each estimated effect from the observed
#' outcome. `trop_relative()` divides the ATT by the mean of these estimated
#' outcomes without treatment. Multiply the result by 100 for a percentage.
#' Both functions use the original outcome units, even with `demean = TRUE`
#' or residualized covariates. The unweighted overall result reuses existing draws.
#'
#' Only treated cells with an estimated effect contribute. The relative
#' estimate is a ratio of means. Averaging individual percentage changes
#' generally gives a different answer. A percentage change is meaningful
#' only on a scale with a meaningful zero and a baseline well away from zero.
#'
#' Each bootstrap draw uses its own ATT and the mean observed outcome over
#' exactly the same cells, including repeated units. The denominator is
#' undefined for inference if it is zero or within the square root of machine
#' precision of zero relative to the larger of the observed mean and the ATT.
#' The function stops for an undefined point estimate and warns about omitted
#' draws or a change of sign in the denominator. In these cases, prefer the
#' ATT in outcome units. The usual bootstrap intervals for a ratio can be
#' unreliable near zero.
#'
#' @param fit A [trop()] or [trop_matrix()] fit from fasttrop 0.5.0 or later.
#' @inheritParams trop_effects
#' @param by Leave `NULL` for the original overall list. A group name such as
#'   `"overall"`, `"event_time"` or `"cohort"`, a weight or a window requests
#'   a local [trop_effects()] table on the relative scale. The table includes
#'   both means. This path refits the bootstrap using the fit's draw rows.
#' @param conf_level Confidence level. Defaults to the level of the fit.
#' @param ci Either `"normal"` or `"percentile"`. Defaults to the interval
#'   type of the fit.
#' @details If the bootstrap variation is indistinguishable from numerical
#'   noise, the relative interval is missing. See [trop_effects()].
#' @return `trop_counterfactual()` returns a data frame with `unit`, `time`,
#'   `tau`, `observed`, and `counterfactual` in the order of `as.data.frame(fit)`.
#'   `trop_relative()` returns a list with the relative `estimate`, `std.error`,
#'   `conf.low`, `conf.high`, `conf.level`, `ci_type`, `observed_mean`,
#'   `counterfactual_mean`, `n_cells`, `n_draws` (usable draws), and relative
#'   `draws` in their original order. Without a bootstrap the draws are empty.
#'   With fewer than two usable draws the standard error and interval are missing.
#' @examples
#' # Small bootstrap for demonstration only. Check stability in a study.
#' panel <- trop_simulate(14, 10, 5, 3, seed = 1)
#' panel$sales <- 100 + panel$y
#' fit <- trop(panel, "sales", "d", "unit", "time",
#'             lambda = c(time = 0.2, unit = 0.5, nn = 1), n_boot = 20, seed = 2)
#' head(trop_counterfactual(fit))
#' change <- trop_relative(fit, ci = "percentile")
#' 100 * change$estimate
#' @export
trop_counterfactual <- function(fit) {
  check_observed(fit)
  trop_cell_frame(fit, TRUE)
}

check_observed <- function(fit) {
  if (!inherits(fit, "trop") || is.null(fit$observed) ||
      length(fit$observed) != sum(is.finite(fit$tau))) {
    stop("Use a fit from fasttrop 0.5.0 or later with the original outcomes.", call. = FALSE)
  }
}

relative_value <- function(att, observed) {
  baseline <- observed - att
  value <- att / baseline
  small <- abs(baseline) <= sqrt(.Machine$double.eps) * pmax(abs(observed), abs(att))
  value[!is.finite(value) | !is.finite(baseline) | small] <- NA_real_
  value
}

#' @rdname trop_counterfactual
#' @export
trop_relative <- function(fit, conf_level = fit$conf.level, ci = fit$ci_type,
                          by = NULL, weights = c("cell", "unit"), unit_weights = NULL,
                          window = NULL, balance = FALSE, anticipation = 0L) {
  check_observed(fit)
  weights <- match.arg(weights)
  check_flag(balance, "balance")
  anticipation <- check_anticipation(anticipation)
  if (!is.null(by) || weights == "unit" || !is.null(unit_weights) ||
      !is.null(window) || balance || anticipation > 0L) {
    if (is.null(by)) by <- "overall"
    return(trop_effects(fit, by = by, weights = weights, unit_weights = unit_weights,
                        window = window, balance = balance, anticipation = anticipation,
                        conf_level = conf_level, ci = ci, scale = "relative"))
  }
  ci <- match.arg(ci, c("normal", "percentile"))
  if (!is.numeric(conf_level) || length(conf_level) != 1L || !is.finite(conf_level) ||
      conf_level <= 0 || conf_level >= 1) {
    stop("`conf_level` must be more than 0 and less than 1.", call. = FALSE)
  }
  observed <- mean(fit$observed)
  baseline <- observed - fit$estimate
  estimate <- relative_value(fit$estimate, observed)
  if (!is.finite(estimate)) {
    stop("No finite relative effect. The counterfactual mean is missing or too close to zero.",
         call. = FALSE)
  }
  draws <- numeric()
  se <- NA_real_
  interval <- c(NA_real_, NA_real_)
  if (!is.null(fit$boot)) {
    b <- fit$boot
    if (length(b$observed) != length(b$draws)) {
      stop("The fit is missing the observed means for the bootstrap draws.", call. = FALSE)
    }
    draws <- relative_value(b$draws, b$observed)
    ok <- is.finite(draws)
    if (any(!ok)) {
      warning(sum(!ok), " bootstrap draw(s) have no finite relative effect and were omitted.",
              call. = FALSE)
    }
    if (any(sign(b$observed[ok] - b$draws[ok]) != sign(baseline))) {
      warning("The counterfactual mean changes sign in the bootstrap. ",
              "The relative interval may be unreliable.", call. = FALSE)
    }
    if (sum(ok) >= 2L) {
      se <- stats::sd(draws[ok])
      scale <- outcome_scale(fit$estimate, fit$observed) / abs(baseline)
      if (!negligible_spread(se, max(scale, abs(draws[ok])))) {
        interval <- att_interval(estimate, draws[ok], se, conf_level, ci)
      }
    } else {
      warning("Fewer than 2 usable relative draws. No standard error or interval.", call. = FALSE)
    }
  }
  list(estimate = estimate, std.error = se, conf.low = interval[1L], conf.high = interval[2L],
       conf.level = conf_level, ci_type = ci, observed_mean = observed,
       counterfactual_mean = baseline, n_cells = length(fit$observed),
       n_draws = sum(is.finite(draws)), draws = draws)
}
