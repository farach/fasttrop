# Run from the checkout after installing fasttrop, synthdid, did and fixest.
# Pass the local njmin.zip as the first argument for an offline run.
# The optional second argument is a destination for the aggregate results.
library(fasttrop)
stopifnot(as.character(packageVersion("fasttrop")) == read.dcf("DESCRIPTION")[1, "Version"])
args <- commandArgs(TRUE)
path <- if (length(args)) args[1] else {
  dest <- tempfile(fileext = ".zip")
  download.file("https://davidcard.berkeley.edu/data_sets/njmin.zip", dest, mode = "wb")
  dest
}

# All units in each study have the same pre and post periods in this check.
# With no balancing weights or low-rank term the comparison is ordinary DID.
compare_did <- function(Y, W) {
  post <- colSums(W) > 0
  treated <- rowSums(W) > 0
  change <- rowMeans(Y[, post, drop = FALSE]) - rowMeans(Y[, !post, drop = FALSE])
  manual <- mean(change[treated]) - mean(change[!treated])
  d <- data.frame(y = c(Y), d = c(W), id = c(row(Y)), period = c(col(Y)))
  fx <- fixest::feols(y ~ d | id + period, data = d, nthreads = 1)
  stopifnot(abs(coef(fx)["d"] - manual) < 1e-7)
  values <- c(manual = manual, fixest = unname(coef(fx)["d"]))
  # fasttrop requires three periods. Do not manufacture a third wave.
  if (ncol(Y) < 3L) return(c(values, fasttrop = NA_real_))
  twfe <- trop_matrix(Y, W, lambda = c(0, 0, Inf), se = "none",
                      control = trop_control(threads = 1, tol = 1e-10))
  stopifnot(abs(twfe$estimate - manual) < 1e-7, !twfe$n_failed, !twfe$n_nonconverged)
  c(values, fasttrop = twfe$estimate)
}

# Arkhangelsky et al., Synthetic Difference-in-Differences, Table 1.
data("california_prop99", package = "synthdid")
ca <- synthdid::panel.matrices(california_prop99)
Y <- ca$Y
W <- 1L * (row(Y) > ca$N0 & col(Y) > ca$T0)
did <- compare_did(Y, W)
sdid <- as.numeric(synthdid::synthdid_estimate(Y, ca$N0, ca$T0))
# A separate illustrative local fit uses fixed penalties chosen in advance.
local_fit <- trop_matrix(Y, W, lambda = c(.1, .1, 1), se = "none",
                         control = trop_control(threads = 1, max_iter = 5000, tol = 1e-8))
stopifnot(!local_fit$n_failed, !local_fit$n_nonconverged, !local_fit$n_skipped)
print(c(did, sdid = sdid, local = local_fit$estimate))
stopifnot(round(did[1], 1) == -27.3, round(sdid, 1) == -15.6)

# Card and Krueger, Minimum Wages and Employment, Table 3, column iii.
# Fixed-width positions follow the codebook in the authors' archive.
con <- unz(path, "public.dat")
lines <- readLines(con, warn = FALSE)
close(con)
field <- function(i, j = i) {
  x <- trimws(substr(lines, i, j))
  x[x %in% c("", ".")] <- NA_character_
  as.numeric(x)
}
nj <- field(9)
stopifnot(length(nj) == 410, sum(nj) == 331)
before <- field(26, 30) + .5 * field(32, 36) + field(38, 42)
after <- field(122, 126) + .5 * field(128, 132) + field(134, 138)
after[field(110) == 3] <- 0 # permanently closed
gap <- function(x) mean(x[nj == 1], na.rm = TRUE) - mean(x[nj == 0], na.rm = TRUE)
available <- gap(after) - gap(before)
both <- complete.cases(before, after)
balanced <- compare_did(cbind(before, after)[both, ], cbind(0, nj)[both, ])
print(c(available = available, n = sum(both), balanced))
print(rbind(before = tapply(before, nj, mean, na.rm = TRUE),
            after = tapply(after, nj, mean, na.rm = TRUE)))
# Keep the small discrepancy with the printed 2.76 visible.
stopifnot(round(available, 6) == 2.753606, sum(both) == 384, round(balanced[1], 2) == 2.75)

# Callaway and Sant'Anna's did example, unadjusted 2004 cohort, never-treated
# controls. One pre period means the TWFE limit uses the same baseline.
data("mpdta", package = "did")
gt <- did::att_gt(yname = "lemp", gname = "first.treat", idname = "countyreal",
                  tname = "year", xformla = ~1, data = mpdta, bstrap = FALSE, cband = FALSE)
sub <- subset(mpdta, first.treat %in% c(0, 2004))
sub$d <- as.integer(sub$first.treat == 2004 & sub$year >= 2004)
f <- trop(sub, "lemp", "d", "countyreal", "year", lambda = c(0, 0, Inf), se = "none",
          control = trop_control(threads = 1, tol = 1e-10))
by_year <- trop_effects(f, by = "time")
att <- gt$att[gt$group == 2004 & gt$t %in% 2004:2007]
ref <- c(-.0105, -.0704, -.1373, -.1008)
print(by_year)
stopifnot(length(att) == 4, all(round(att, 4) == ref),
          all(by_year$time == 2004:2007), max(abs(by_year$estimate - att)) < 1e-7)

results <- data.frame(
  study = c(rep("California", 3), rep("New Jersey", 2)),
  comparison = c("DID", "Synthetic DID", "Local TROP", "Available waves", "Balanced DID"),
  published = c(-27.3, -15.6, NA, 2.76, 2.75),
  reproduced = round(c(did[1], sdid, NA, available, balanced[1]), 6),
  fixest = round(c(did[2], NA, NA, NA, balanced[2]), 6),
  fasttrop = round(c(did[3], NA, local_fit$estimate, NA, balanced[3]), 6),
  row.names = NULL
)
results <- rbind(results, data.frame(study = "Youth employment",
  comparison = paste("2004 cohort in", 2004:2007), published = ref, reproduced = round(att, 6),
  fixest = NA_real_, fasttrop = round(by_year$estimate, 6)))
print(results)
if (length(args) >= 2L) {
  write.csv(results, args[2L], row.names = FALSE, na = "")
} else {
  stopifnot(isTRUE(all.equal(results, read.csv("inst/validation/empirical.csv"))))
}
for (pkg in c("fasttrop", "synthdid", "fixest", "did")) cat(pkg, as.character(packageVersion(pkg)), "\n")
