
## require(admove); require(testthat)


make_dat <- function(ncov = 2, period = 12) {
  dat <- list(
    tags = NULL,
    cov = rep(list(array(1, dim = c(2, 2, 1))), ncov),
    time_spline = rep(list(0), ncov),
    period = period
  )
  names(dat$cov) <- paste0("cov", seq_len(ncov))
  dat
}


test_that("default_conf carries a non-seasonal n_seasons by default", {

  conf <- default_conf(make_dat(), verbose = FALSE)

  expect_equal(conf$n_seasons, c(1L, 1L))
  expect_equal(conf$seasonal_spline, c(FALSE, FALSE))
})


test_that("n_seasons drives seasonal_spline and the derived breakpoints", {

  dat <- make_dat()
  conf <- default_conf(dat, n_seasons = 4, verbose = FALSE)

  expect_equal(conf$n_seasons, c(4L, 4L))
  expect_equal(conf$seasonal_spline, c(TRUE, TRUE))

  res <- admove:::.resolve_seasons(dat, conf)

  expect_equal(as.numeric(res$dat$time_spline[[1]]), c(0, 3, 6, 9))
  expect_true(isTRUE(attr(res$dat$time_spline[[1]], "seasonal")))
})


test_that("seasonality can differ between covariates", {

  dat <- make_dat()
  conf <- default_conf(dat, n_seasons = c(2, 1), verbose = FALSE)
  res <- admove:::.resolve_seasons(dat, conf)

  expect_equal(as.numeric(res$dat$time_spline[[1]]), c(0, 6))
  expect_equal(as.numeric(res$dat$time_spline[[2]]), 0)
  expect_equal(res$conf$seasonal_spline, c(TRUE, FALSE))
})


test_that("resolving seasons leaves the data list alone and is idempotent", {

  dat <- make_dat()
  conf <- default_conf(dat, n_seasons = 3, verbose = FALSE)

  res <- admove:::.resolve_seasons(dat, conf)

  ## the caller's data list is untouched: seasonality lives in conf
  expect_equal(as.numeric(dat$time_spline[[1]]), 0)

  res2 <- admove:::.resolve_seasons(res$dat, res$conf)
  expect_equal(res2$dat$time_spline, res$dat$time_spline)
  expect_equal(res2$conf$n_seasons, res$conf$n_seasons)
})


test_that("parameter dimensions follow conf$n_seasons", {

  dat <- make_dat()
  conf <- default_conf(dat, n_seasons = 4, verbose = FALSE)
  par <- default_par(dat, conf, verbose = FALSE)

  expect_equal(dim(par$alpha)[3L], 4L)
  expect_equal(dim(par$beta)[3L], 4L)
  ## transport seasons are set separately (conf$n_seasons_transport), and there is no
  ## gamma without a flow field
  expect_null(par$gamma)
  expect_equal(dim(par$drift_const), c(2L, 1L))

  map <- default_map(dat, conf, par)
  expect_length(map$alpha, length(par$alpha))
  expect_length(map$beta, length(par$beta))
})


test_that("a seasonal model without a period fails with an actionable error", {

  dat <- make_dat()
  dat$period <- NULL

  expect_error(default_conf(dat, n_seasons = 4, verbose = FALSE),
               "no seasonal cycle length is defined")
  expect_error(check_conf(list(n_seasons = 4), dat, verbose = FALSE),
               "no seasonal cycle length is defined")
})


test_that("n_seasons is validated", {

  dat <- make_dat()

  expect_error(default_conf(dat, n_seasons = 0, verbose = FALSE), "whole numbers")
  expect_error(default_conf(dat, n_seasons = 2.5, verbose = FALSE), "whole numbers")
  expect_error(default_conf(dat, n_seasons = c(2, 2, 2), verbose = FALSE),
               "one value per covariate")
})


test_that("set_seasons targets fields by name and switches off again", {

  dat <- make_dat()
  conf <- default_conf(dat, verbose = FALSE)

  conf <- set_seasons(conf, dat, n = 4, fields = "cov2", verbose = FALSE)
  expect_equal(conf$n_seasons, c(1L, 4L))
  expect_equal(conf$seasonal_spline, c(FALSE, TRUE))

  conf <- set_seasons(conf, dat, n = 1, verbose = FALSE)
  expect_equal(conf$n_seasons, c(1L, 1L))
  expect_equal(conf$seasonal_spline, c(FALSE, FALSE))

  expect_error(set_seasons(conf, dat, n = 2, fields = "sst", verbose = FALSE),
               "Unknown covariate")
})


test_that("manual breakpoints still work and conf takes precedence", {

  dat <- make_dat()
  conf <- default_conf(dat, verbose = FALSE)

  ## manual specification: breakpoints in dat, flag in conf
  dat$time_spline[[1]] <- c(0, 6)
  conf$seasonal_spline[1] <- TRUE

  res <- admove:::.resolve_seasons(dat, conf)
  expect_equal(as.numeric(res$dat$time_spline[[1]]), c(0, 6))
  ## marked as phases, so shifting the origin cannot rotate them
  expect_true(isTRUE(attr(res$dat$time_spline[[1]], "seasonal")))

  conf$n_seasons <- c(4L, 1L)
  expect_warning(res2 <- admove:::.resolve_seasons(dat, conf),
                 "configuration takes precedence")
  expect_equal(as.numeric(res2$dat$time_spline[[1]]), c(0, 3, 6, 9))
})


test_that("setting a period keeps the rest of the time reference intact", {

  dat <- skjepo$sim$dat
  tr0 <- tref(dat)

  period(dat) <- 6

  expect_equal(period(dat), 6)
  expect_s3_class(tref(dat), "admove_tref")
  expect_equal(origin(dat), tr0$origin)
  expect_equal(units_time(dat), tr0$units)

  ## and the spatial reference is untouched
  expect_equal(sref(dat), sref(skjepo$sim$dat))

  ## an object without a time reference is refused, not given a broken one
  expect_error(`period<-`(list(a = 1), 12), "tref")
})


test_that("shift_tref does not rotate seasonal breakpoints", {

  dat <- skjepo$sim$dat
  conf <- default_conf(dat, n_seasons = 4, verbose = FALSE)
  dat <- admove:::.resolve_seasons(dat, conf)$dat

  breaks0 <- as.numeric(dat$time_spline[[1]])
  trange0 <- dat$trange

  shifted <- suppressMessages(
    shift_tref(dat, origin = as.POSIXct("2000-06-15", tz = "UTC"),
               verbose = FALSE)
  )

  ## seasonal phases are anchored on the origin and stay put ...
  expect_equal(as.numeric(shifted$time_spline[[1]]), breaks0)
  expect_equal(as.numeric(shifted$time_spline[[1]])[1L], 0)

  ## ... while absolute times do move
  expect_false(isTRUE(all.equal(shifted$trange, trange0)))

  ## and the marker survives, so a second shift is safe too
  expect_true(isTRUE(attr(shifted$time_spline[[1]], "seasonal")))
})


test_that("scale_tref rescales seasonal breakpoints with the period", {

  dat <- skjepo$sim$dat
  conf <- default_conf(dat, n_seasons = 4, verbose = FALSE)
  dat <- admove:::.resolve_seasons(dat, conf)$dat

  breaks0 <- as.numeric(dat$time_spline[[1]])
  per0 <- period(dat)

  scaled <- scale_tref(dat, scale = 2, verbose = FALSE)

  expect_equal(as.numeric(scaled$time_spline[[1]]), breaks0 * 2)
  expect_equal(period(scaled), per0 * 2)
  expect_true(isTRUE(attr(scaled$time_spline[[1]], "seasonal")))
})


## Smooth season basis (conf$season_basis) ------------------------------------

test_that("season weights are cyclic, non-negative and sum to one", {

  sw <- admove:::.season_weight_matrix
  tt <- c(-5, 0, 1.5, 3, 6, 11.9, 12, 30)

  for (b in c("block", "linear", "cubic")) {
    w <- sw(tt, 12, 4, b)
    expect_equal(rowSums(w), rep(1, length(tt)))
    expect_true(all(w >= 0))
    ## cyclic: t and t + period give the same weights
    expect_equal(sw(tt + 12, 12, 4, b), w)
  }

  ## block is the season t2index() selects
  w <- sw(tt, 12, 4, "block")
  idx <- t2index(tt, c(0, 3, 6, 9), period = 12, seasonal = TRUE)
  expect_equal(max.col(w), idx)

  ## linear: 1 at a season mid, half-half at a season start
  expect_equal(sw(c(1.5, 3), 12, 4, "linear"),
               rbind(c(1, 0, 0, 0), c(0.5, 0.5, 0, 0)))
  ## cubic B-spline: 2/3 at a mid, 1/6 at the neighbours
  expect_equal(sw(1.5, 12, 4, "cubic"), rbind(c(4, 1, 0, 1) / 6))
})


test_that("smooth bases with equal seasonal coefficients reproduce one season", {
  skip_on_cran()

  sim <- tiny_sim()
  dat <- sim$dat

  nll_at <- function(n, basis, vary = FALSE) {
    conf <- default_conf(dat, n_seasons = n, verbose = FALSE)
    conf$season_basis <- basis
    conf$obs_var_type <- sim$conf$obs_var_type
    conf <- check_conf(conf, dat, verbose = FALSE)
    par <- default_par(dat, conf, verbose = FALSE)
    for (m in seq_len(dim(par$alpha)[3])) {
      par$alpha[, , m] <- sim$par_true$alpha[, , 1] * (if (vary) 1 + 0.3 * m else 1)
    }
    par$beta[] <- sim$par_true$beta[1]
    map <- default_map(dat, conf, par)
    obj <- suppressWarnings(admove(dat, conf, par, map, run = FALSE,
                                   verbose = FALSE))$obj
    c(fn = obj$fn(obj$par), gr = max(abs(obj$gr(obj$par))))
  }

  ref <- nll_at(1, "block")
  for (b in c("block", "linear", "cubic")) {
    expect_equal(nll_at(4, b)[["fn"]], ref[["fn"]], tolerance = 1e-10)
  }
  ## differing seasons: the bases differ, and the gradient is finite
  v <- sapply(c("block", "linear", "cubic"), function(b) nll_at(4, b, TRUE))
  expect_true(all(is.finite(v)))
  expect_false(isTRUE(all.equal(v["fn", "block"], v["fn", "linear"])))
})


test_that("a smooth seasonal constant diffusion interpolates log D", {

  beta <- array(log(c(1, 4, 16, 4)), c(1, 1, 4))
  ts <- list(admove:::.season_breaks(12, 4))
  h_block <- admove:::.make_habi_const(beta, ts, 12, TRUE, "block")
  h_lin <- admove:::.make_habi_const(beta, ts, 12, TRUE, "linear")
  xy <- matrix(0, 1, 2)

  ## at a season mid both agree; at a season start linear is the midpoint
  expect_equal(h_lin$val(xy, 4.5), h_block$val(xy, 4.5))
  expect_equal(h_lin$val(xy, 3), mean(log(c(1, 4))))
  expect_equal(h_block$val(xy, 3), log(4))
})


test_that("season_basis is validated", {

  dat <- make_dat()
  conf <- default_conf(dat, n_seasons = 4, verbose = FALSE)
  expect_equal(conf$season_basis, "block")

  conf$season_basis <- "spline"
  expect_error(check_conf(conf, dat, verbose = FALSE), "season_basis")

  conf$season_basis <- "cubic"
  conf$n_seasons <- 3
  expect_error(check_conf(conf, dat, verbose = FALSE), "at least 4")

  conf$n_seasons <- 4
  conf$engine <- "ctmc"
  expect_error(check_conf(conf, dat, verbose = FALSE), "KF")
})


test_that("plot_pref_season draws block and smooth surfaces", {

  sim <- tiny_sim()
  fit <- small_fit()

  pdf(NULL)
  on.exit(dev.off())

  s <- plot_pref_season(fit)
  expect_length(s$panels, dim(fit$pl$alpha)[2])
  expect_equal(dim(s$panels[[1]]$value), c(200L, 100L))

  ## a simulation with a smooth basis: the surface is continuous in time
  conf <- default_conf(sim$dat, n_seasons = 4, verbose = FALSE)
  conf$season_basis <- "linear"
  sim2 <- sim
  sim2$conf <- conf
  sim2$par_true <- default_par(sim$dat, conf, verbose = FALSE)
  for (m in 1:4) sim2$par_true$alpha[, , m] <- sim$par_true$alpha[, , 1] * m
  s2 <- plot_pref_season(sim2, what = "slope")
  v <- s2$panels[[1]]$value
  expect_lt(max(abs(diff(v[, 50]))), 0.1 * diff(range(v[, 50])))

  ## seasonal constant diffusion: a curve over the cycle, exp of the
  ## interpolated log D
  sim3 <- sim2
  sim3$conf$diffusion <- character(0)
  sim3$conf$seasonal_dif <- TRUE
  sim3$par_true <- default_par(sim$dat, sim3$conf, verbose = FALSE)
  sim3$par_true$beta[1, 1, ] <- log(c(1, 4, 16, 4))
  d <- plot_pref_season(sim3, type = "diffusion", n_t = 25)  ## hits the mids
  expect_true(isTRUE(d$const))
  expect_equal(max(d$value), 16)
  expect_equal(min(d$value), 1)
})
