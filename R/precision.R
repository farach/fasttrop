# A relative screen for unresolved bootstrap variation. Work column by
# column so a large effect cannot erase variation on a different scale.
negligible_spread <- function(se, scale) {
  is.finite(se) & is.finite(scale) & se <= (256 * .Machine$double.eps) * scale
}

draw_scale <- function(draws, scale) {
  peak <- apply(draws, 2L, function(x) max(c(0, abs(x[is.finite(x)]))))
  unname(pmax(scale, peak, na.rm = TRUE))
}

outcome_scale <- function(est, observed) {
  max(0, abs(est), mean(abs(observed)), na.rm = TRUE)
}
