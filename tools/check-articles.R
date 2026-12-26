# Run from the checkout. These checks need only the CSV files in the repo.
# Verify recorded experiments without rerunning the simulations or timers.
read_val <- function(file) read.csv(file.path("inst", "validation", paste0(file, ".csv")))
read_bench <- function(file) read.csv(file.path("inst", "bench", paste0(file, ".csv")))
same <- function(x, y, tol = 1e-10) {
  stopifnot(length(x) > 0, length(x) == length(y), all(is.na(x) == is.na(y)),
            all(abs(x - y) < tol, na.rm = TRUE))
}

# Each method has one estimate per panel. Coverage uses the known ATT.
check_sim <- function(prefix, suffix, reps) {
  draws <- read_val(paste0(prefix, "-draws", suffix))
  results <- read_val(paste0(prefix, "-summary", suffix))
  stopifnot(setequal(draws$method, results$method), !anyDuplicated(results$method))
  for (i in seq_len(nrow(results))) {
    s <- results[i, ]
    d <- draws[draws$method == s$method, ]
    stopifnot(s$reps == reps, nrow(d) == reps, !anyDuplicated(d$rep),
              all(is.finite(d$estimate)), all(is.finite(d$se)))
    if ("truth" %in% names(d)) same(d$truth, rep(1, reps))
    err <- d$estimate - 1
    normal <- mean(abs(err) <= qnorm(.975) * d$se)
    percentile <- mean(d$lo <= 1 & 1 <= d$hi)
    mc <- function(p) sqrt(p * (1 - p) / reps)
    same(c(s$bias, s$mc_se_bias, s$sd, s$mean_se, s$rmse, s$coverage_normal,
           s$mc_se_normal, s$coverage_percentile, s$mc_se_percentile, s$median_seconds),
         c(mean(err), sd(err) / sqrt(reps), sd(err), mean(d$se), sqrt(mean(err^2)),
           normal, mc(normal), percentile, mc(percentile), median(d$seconds)))
    if ("phi" %in% names(d)) same(s$mean_phi, mean(d$phi, na.rm = TRUE))
  }
  cat(prefix, suffix, nrow(draws), "estimates checked\n")
  invisible(draws)
}
a <- check_sim("known-truth", "-A", 200)
check_sim("known-truth", "-A2", 100)
check_sim("known-truth", "-B", 200)
for (d in c("-C", "-D", "-E")) check_sim("staggered", d, 200)
check_sim("covariates", "", 200)
errors <- xtabs(abs(estimate - 1) ~ rep + method, data = a)
stopifnot(sum(errors[, "local"] < errors[, "twfe"]) == 170)

# Reconstruct normalized regression weights from the treatment matrix.
g <- rep(c(5, 8, 11, 14, Inf), each = 12)
W <- 1 * outer(g, 1:16, "<=")
resid <- sweep(sweep(W, 1, rowMeans(W)), 2, colMeans(W)) + mean(W)
weights <- resid / mean(resid[W == 1])
w <- read_val("staggered-twfe-weights")
same(w$weight, weights[cbind(match(w$cohort_start, g), w$period)])
stopifnot(sum(W) == 360, nrow(w) == 30, sum(w$weight < 0) == 3)
same(mean(w$weight), 1)
effect <- 0.8 - (w$cohort_start - 5) / 15 + .1 * (w$period - w$cohort_start)
same(mean(effect), 1)
cat("Equal-cell mean and TWFE target", mean(effect), mean(effect * w$weight), "\n")

att <- read_val("oracle-att-comparison")
same(att$diff, abs(att$fasttrop - att$att), tol = 1e-13)
print(aggregate(abs(diff) ~ reference + method, att, max))
obj <- read_val("oracle-objective-comparison")
same(obj$rel_diff, (obj$fasttrop - obj$objective) / obj$objective, tol = 1e-13)
cat("Maximum absolute relative objective difference", max(abs(obj$rel_diff)), "\n")

# Timings and the pooled, paired ratios use different denominators.
times <- read_bench("reference-timings")
same(times$time_ratio, times$seconds / times$fasttrop_1thread_s, tol = 1e-6)
same(times$abs_difference, abs(times$value - times$fasttrop_value), tol = 1e-8)
local_times <- subset(times, panel == "panel_40x20" & task == "local ATT, fixed lambda")
which_build <- match(c("fasttrop 0.4.0 (C, 1 thread)", "fasttrop (C, 1 thread)",
                       "fasttrop (C, 4 threads)"), local_times$implementation)
same(round(1000 * local_times$seconds[which_build]), c(306, 146, 44))
rounds <- read_bench("results-rounds")
results <- read_bench("results")
stopifnot(all(results$identical_lambda), all(results$att_diff_vs_c == 0),
          all(results$draw_diff_vs_c == 0))
workloads <- c(A = "local, fixed lambda, no SE, 20x12",
               B = "local, fixed lambda + bootstrap (B=100), 30x20",
               C = "local, LOOCV (60 cells) + bootstrap (B=50), 30x20",
               D = "global, placebo CV (50 sets) + bootstrap (B=200), 50x30")
for (nt in c(1, 4)) {
  by_task <- rounds[rounds$threads == nt, ]
  med <- aggregate(cbind(c_s, run_s, full_s) ~ config, by_task, median)
  saved <- results[results$threads == nt, ]
  ix <- match(workloads[med$config], saved$config)
  stopifnot(nrow(med) == 4, !anyNA(ix))
  same(med$c_s, saved$c_driver_s[ix])
  same(med$run_s, saved$r_trop_run_s[ix])
  same(med$full_s, saved$r_trop_matrix_s[ix])
}
r <- subset(rounds, c_s >= 1)
pool <- read_bench("results-pooled")
for (path in pool$path) {
  x <- pool[pool$path == path, ]
  log_ratio <- log((if (path == "trop_run") r$run_s else r$full_s) / r$c_s)
  h <- qt(.975, nrow(r) - 1) * sd(log_ratio) / sqrt(nrow(r))
  same(c(x$n_pairs, x$geo_mean_ratio, x$ci_low, x$ci_high),
       c(nrow(r), exp(mean(log_ratio) + c(0, -h, h))))
}
cat("Checked", nrow(times), "reference timing rows and both paired intervals\n")
