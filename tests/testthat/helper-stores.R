store_panel <- function() {
  d <- expand.grid(store = 1:24, month = 1:16)
  d$start <- c(rep(9L, 6), rep(15L, 6), rep(NA_integer_, 12))[d$store]
  d <- cbind(d, trop_rollout(d$store, d$month, d$start))
  d$orders <- 100 + d$store + d$month + d$treated * ifelse(d$store <= 6, 4, -6)
  d
}

store_fit <- function(d = store_panel(), ...) {
  suppressWarnings(trop(d, "orders", "treated", "store", "month", target = "target",
                        event_time = "event_time", lambda = c(0, 0, Inf),
                        control = trop_control(threads = 1, tol = 1e-10), ...))
}
