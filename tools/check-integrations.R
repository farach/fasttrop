# Run from the checkout with an installed candidate and the five optional
# packages. Use separate R sessions with and without the cf-first argument.
if ("cf-first" %in% commandArgs(TRUE)) invisible(loadNamespace("cfcompare"))
library(fasttrop)
stopifnot(as.character(packageVersion("fasttrop")) == read.dcf("DESCRIPTION")[1, "Version"])
set.seed(100)
panel <- expand.grid(unit = 1:36, time = 1:10)
panel$g <- ifelse(panel$unit > 24, 8, 0)
panel$d <- as.integer(panel$g > 0 & panel$time >= panel$g)
panel$y <- with(panel, unit / 5 + time / 2 + 2 * d + rnorm(nrow(panel)))
Y <- matrix(panel$y, 36)
lam <- c(time = 0, unit = 0, nn = Inf)
g <- cfcompare::trop(panel, "y", "d", "unit", "time", convention = "paper",
                     lambda = as.list(lam), se = "none")
fx <- fixest::feols(y ~ d | unit + time, data = panel, nthreads = 1)
mp <- did::att_gt(yname = "y", tname = "time", idname = "unit", gname = "g",
                  data = panel, bstrap = FALSE, cband = FALSE, est_method = "reg")
ag <- did::aggte(mp, type = "simple")
sdid <- synthdid::synthdid_estimate(Y, 24, 7)
fe <- fect::fect(y ~ d, data = panel, index = c("unit", "time"), method = "fe",
                 parallel = FALSE, se = FALSE)
f <- fasttrop::trop(panel, "y", "d", "unit", "time", lambda = lam, n_boot = 30,
                    control = fasttrop::trop_control(threads = 1), seed = 42)
x <- trop_explain(f, "unit")
models <- list(TROP = g, DID = ag, TWFE = fx, FECT = fe, SDID = sdid)
audit <- trop_audit(x, models = models, term = "d", horizon = 2, donors = 1:2)
z <- audit$comparison
print(z)
stopifnot(nrow(z) == 6L, z$target[2] == "matched", abs(z$difference[2]) < 1e-5,
          all(z$target[3:6] == "unknown"), all(is.na(z$difference[3:6])),
          isTRUE(all.equal(z$estimate, unname(c(f$estimate, g$estimate, ag$overall.att,
                                               coef(fx)["d"], fe$att.avg, as.numeric(sdid))))),
          z$std.error[3] == ag$overall.se, z$std.error[4] == fx$coeftable["d", 2],
          is.na(z$std.error[6]), is.finite(audit$backtest$placebo),
          all(is.finite(audit$influence$change)))
tab <- cfcompare::bind_att(native = f, selected = x, other = g)
stopifnot(nrow(tab) == 3, all(tab$n_treated_cells == 36L), all(tab$n_treated_units == 12L),
          all(tab$outcome == "y"), tab$conf.low[1] == f$conf.low,
          tab$std.error[2] == x$estimate$std.error,
          identical(tab$method, c("native", "selected", "other")))
txt <- capture.output(print(g))
stopifnot(length(txt) > 0)
pred <- cfcompare::counterfactual_matrix(f)
cells <- trop_counterfactual(f)
short <- trop_explain(f, "cell", c(0, 1), TRUE)
stopifnot(sum(is.finite(pred)) == 36L,
          sum(is.finite(cfcompare::counterfactual_matrix(short))) == 24L,
          all(is.na(pred[1:24, ])),
          max(abs(pred[cbind(cells$unit, cells$time)] - cells$counterfactual)) < 1e-8,
          inherits(ggplot2::autoplot(f, type = "coverage"), "ggplot"),
          inherits(ggplot2::autoplot(x), "ggplot"),
          !inherits(summary(g), "summary.fasttrop"))
fe_boot <- fect::fect(y ~ d, data = panel, index = c("unit", "time"), method = "fe",
                       parallel = FALSE, se = TRUE, nboots = 30, seed = 20)
boot <- trop_compare(f, external = fe_boot)
stopifnot(boot$conf.low[2] == fe_boot$est.avg[1, "CI.lower"],
          boot$std.error[2] == fe_boot$est.avg[1, "S.E."])
message("Integration checks passed")
print(vapply(c("fasttrop", "cfcompare", "did", "fixest", "fect", "synthdid"),
             function(p) as.character(packageVersion(p)), ""))
