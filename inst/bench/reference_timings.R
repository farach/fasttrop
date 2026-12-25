# Run from the source checkout. See inst/bench/README.md for the two R
# libraries and Python environment. Each mode runs in a fresh R process.
args <- commandArgs(trailingOnly = TRUE)
mode <- if (length(args)) match.arg(args[1], c("current", "baseline", "combine")) else "current"
folder <- file.path("inst", "bench")
file_for <- function(name) file.path(folder, paste0("reference-timings-", name, ".csv"))
panels <- c("panel_20x15", "panel_40x20")
lam <- c(time = 0.3, unit = 0.8, nn = 0.5)
tasks <- c(local = "local ATT, fixed lambda", global = "global ATT, fixed lambda",
           cv = "LOOCV Q(lambda), all untreated cells")

if (mode == "combine") {
  r <- read.csv(file_for("r"))
  old <- read.csv(file_for("baseline"))
  py <- read.csv(file_for("python"))
  stopifnot(nrow(r) == 14L, nrow(old) == 9L, nrow(py) == 7L)
  ref <- r[r$implementation == "fasttrop (C, 1 thread)", ]
  stopifnot(nrow(ref) == 5L, !anyDuplicated(ref[c("panel", "task")]))
  ref <- ref[c("panel", "task", "seconds", "value")]
  names(ref)[3:4] <- c("fasttrop_1thread_s", "fasttrop_value")
  all <- merge(rbind(r, old, py), ref, by = c("panel", "task"), all.x = TRUE)
  stopifnot(all(is.finite(all$seconds)), all(all$seconds > 0),
            all(is.finite(all$value)), all(is.finite(all$fasttrop_value)),
            !anyDuplicated(all[c("panel", "task", "implementation")]))
  all$time_ratio <- all$seconds / all$fasttrop_1thread_s
  all$abs_difference <- abs(all$value - all$fasttrop_value)
  # The CV criterion is a sum across 284 cells, on a different scale from ATT.
  tol <- ifelse(all$task == tasks["cv"], 1e-2, 1e-4)
  stopifnot(all(all$abs_difference <= tol),
            all(all$abs_difference[all$implementation == "fasttrop (C, 4 threads)"] == 0))
  write.csv(all, file.path(folder, "reference-timings.csv"), row.names = FALSE)
  print(all[c("panel", "task", "implementation", "seconds", "abs_difference")],
        digits = 4, row.names = FALSE)
} else {
  library(fasttrop)
  stopifnot(requireNamespace("bench"), requireNamespace("cfcompare"))
  baseline <- mode == "baseline"
  stopifnot(packageVersion("fasttrop") == if (baseline) "0.4.0" else "0.5.0",
            packageVersion("cfcompare") == if (baseline) "0.2.2" else "0.2.2.9000")
  cf <- paste("cfcompare", packageVersion("cfcompare"), "(C++)")
  ft <- if (baseline) "fasttrop 0.4.0 (C, 1 thread)" else "fasttrop (C, 1 thread)"
  options(warn = 2)
  rows <- list()
  measure <- function(name, task, calls) {
    values <- vapply(calls, function(f) f(), numeric(1))
    stopifnot(all(is.finite(values)))
    times <- matrix(NA_real_, 5L, length(calls))
    # Rotate the order to reduce the effect of changes in machine load.
    for (i in seq_len(nrow(times))) {
      for (j in (seq_along(calls) + i - 2L) %% length(calls) + 1L) {
        f <- calls[[j]]
        start <- bench::hires_time()
        value <- f()
        times[i, j] <- as.numeric(bench::hires_time() - start)
        stopifnot(isTRUE(all.equal(value, unname(values[j]), tolerance = 1e-10)))
      }
    }
    data.frame(panel = name, task = task, implementation = names(calls),
               seconds = apply(times, 2, median), value = unname(values), row.names = NULL)
  }
  for (nm in panels) {
    d <- read.csv(file.path(folder, paste0(nm, ".csv")))
    for (method in c("local", "global", if (nm == panels[1]) "cv")) {
      if (method == "cv") {
        pm <- fasttrop:::panel_matrices(d, "y", "d", "unit", "time")
        p <- fasttrop:::as_panel_inputs(pm$Y, pm$W)
      }
      make_call <- function(threads) {
        ctl <- trop_control(threads = threads)
        if (method == "cv") {
          return(function() {
            z <- .Call(fasttrop:::C_local_loocv, p$Y, p$W, p$obs, NULL, lam, NULL, unclass(ctl))
            stopifnot(z$n_valid == 284L, z$n_nonconverged == 0L, z$n_failed == 0L)
            z$Q
          })
        }
        function() {
          fasttrop::trop(d, "y", "d", "unit", "time", method = method, lambda = lam,
                         se = "none", control = ctl)$estimate
        }
      }
      calls <- setNames(list(make_call(1L)), ft)
      if (!baseline) calls[["fasttrop (C, 4 threads)"]] <- make_call(4L)
      if (method != "cv") {
        convention <- if (method == "local") "paper" else "python"
        calls[[cf]] <- function() {
          cfcompare::trop(d, "y", "d", "unit", "time", lambda = as.list(lam),
                          convention = convention, se = "none")$estimate
        }
      }
      rows[[length(rows) + 1L]] <- measure(nm, tasks[[method]], calls)
      message(nm, " ", method, " done")
    }
  }
  res <- do.call(rbind, rows)
  write.csv(res, file_for(if (baseline) "baseline" else "r"), row.names = FALSE)
  print(res, digits = 6)
}
