## Time grid and steps: conf$min_dt, .time_grid(), the Heun KF step and its
## check. See R/step.R and dev/code_notes.org, "Time steps".

.step_sim <- function(nt = 1, cellsize = 0.1) {
  grid <- create_grid(xrange = c(0, 1), yrange = c(0, 1), cellsize = cellsize,
                      verbose = FALSE)
  withr::with_seed(1, suppressMessages(suppressWarnings(
    sim_data(grid = grid, n_ctags = 30, n_dtags = 2, nt = nt, trange = c(0, 1),
             verbose = FALSE))))
}

.step_obj <- function(sim, min_dt, engine = "kf") {
  conf <- sim$conf
  conf$engine <- engine
  conf$min_dt <- min_dt
  suppressWarnings(suppressMessages(
    admove(sim$dat, conf, sim$par, sim$map, run = FALSE, verbose = FALSE)))$obj
}


## ---------------------------------------------------------------- the grid

test_that(".time_grid() cuts at observations and breaks and splits evenly", {

  g <- .time_grid(c(10.3, 13.8), 0.125, breaks = c(10, 11, 12, 13, 14))
  ## segments 0.7, 1, 1, 0.8 -> 6, 8, 8, 7 steps
  expect_equal(g$nts - 1L, 6 + 8 + 8 + 7)
  expect_true(all(c(11, 12, 13) %in% g$ts))
  expect_lte(max(g$dts), 0.125 + 1e-12)
  ## equal steps within each segment
  seg <- findInterval(g$ts[-g$nts], c(10.3, 11, 12, 13))
  expect_true(all(tapply(g$dts, seg, function(x) diff(range(x))) < 1e-12))
  expect_equal(g$ts[g$observed], 13.8)

  ## no sub-steps: one step per segment
  g0 <- .time_grid(c(10.3, 13.8), Inf, breaks = c(11, 12, 13))
  expect_equal(g0$ts, c(10.3, 11, 12, 13, 13.8))

  ## repeated times (candidate positions) map to the same index, and a break
  ## within round-off of an observation leaves no ~0 step
  g2 <- .time_grid(c(0, 1, 1, 2), 0.3, breaks = 1 + 1e-12)
  expect_equal(g2$observed[1], g2$observed[2])
  expect_gt(min(g2$dts), 0.2)
})


## ------------------------------------------------------------- resolution

test_that("min_dt: conf number, then dat number, then automatic", {

  sim <- .step_sim()
  dat <- sim$dat
  conf <- sim$conf
  expect_true("min_dt" %in% names(default_conf(dat, verbose = FALSE)))
  expect_null(conf$min_dt)
  expect_null(dat$min_dt)

  dat$min_dt <- 0.4
  expect_equal(as.numeric(.resolve_min_dt(dat, conf)), 0.4)
  conf$min_dt <- 0.05
  expect_equal(as.numeric(.resolve_min_dt(dat, conf)), 0.05)
  ## what nll() sees, once
  expect_equal(.nll_data(dat, conf)$min_dt, 0.05)
  expect_equal(sum(names(.nll_data(dat, conf)) == "min_dt"), 1L)
})


test_that("automatic min_dt: slices, static fields, no drift, CTMC", {

  ## time-varying fields: 1/8 of the shortest slice
  dat <- list(cov = list(a = 1), time_cov = list(c(0, 1, 2, 3)),
              flow = list(cur = NULL),
              time_flow = list(c(0, 0.5, 1), c(0, 0.5, 1)), use_transport = TRUE)
  conf <- list(engine = "kf", taxis = "a")
  expect_equal(as.numeric(.resolve_min_dt(dat, conf)), 0.5 / 8)

  ## static fields: h^2 / (8 D0)
  sim <- .step_sim(nt = 1)
  r <- .resolve_min_dt(sim$dat, sim$conf)
  how <- attr(r, "how")
  expect_identical(how$source, "space")
  expect_equal(as.numeric(r), 0.1^2 / (8 * how$d0))

  ## no drift: no sub-steps; CTMC: none either
  expect_equal(as.numeric(.resolve_min_dt(sim$dat,
    utils::modifyList(sim$conf, list(taxis = character(0))))), Inf)
  expect_equal(as.numeric(.resolve_min_dt(sim$dat,
    utils::modifyList(sim$conf, list(engine = "ctmc")))), Inf)

  ## nothing to go by (a constant drift, no fields)
  expect_equal(as.numeric(.resolve_min_dt(list(), list(engine = "kf",
                                                       drift_const = TRUE))), 0.1)
})


test_that("invalid min_dt and the retired dat$dt are rejected", {

  sim <- .step_sim()
  conf <- sim$conf
  for (bad in list(0, -1, NA_real_, c(0.1, 0.2), "fine")) {
    conf$min_dt <- bad
    expect_error(.resolve_min_dt(sim$dat, conf), "min_dt")
    expect_error(check_conf(conf, sim$dat, verbose = FALSE), "min_dt")
  }
  dat <- sim$dat
  dat$dt <- 0.1
  expect_error(.nll_data(dat, sim$conf), "no longer supported")
})


## ------------------------------------------------------------ the engines

test_that("the KF converges at second order in the step", {
  skip_on_cran()

  sim <- .step_sim(nt = 4)
  p <- .step_obj(sim, 0.05)$par
  p[names(p) == "alpha"] <- c(0.6, -0.5)[seq_len(sum(names(p) == "alpha"))]

  ref <- .step_obj(sim, 0.0025)$fn(p)
  err <- vapply(c(0.04, 0.02, 0.01), function(m) .step_obj(sim, m)$fn(p) - ref,
                numeric(1))
  ## Heun: halving the step quarters the error (Euler would halve it)
  ratio <- err[-1] / err[-length(err)]
  expect_true(all(abs(err) > 0))
  expect_true(all(ratio > 0.1 & ratio < 0.4), info = paste(signif(ratio, 3)))
})


test_that("the CTMC is exact within a slice: sub-steps change nothing", {
  skip_on_cran()

  sim <- .step_sim(nt = 4, cellsize = 0.25)
  o_inf <- .step_obj(sim, Inf, "ctmc")
  o_fine <- .step_obj(sim, 0.05, "ctmc")
  p <- o_inf$par + 0.2
  expect_equal(o_inf$fn(p), o_fine$fn(p), tolerance = 1e-9)
  expect_lt(sum(o_inf$report(p)$ctmc_nstep), sum(o_fine$report(p)$ctmc_nstep))
})


## ----------------------------------------------------------- the check

test_that("the step check is reported, stored and warns on a coarse step", {

  sim <- .step_sim(nt = 4)
  o <- .step_obj(sim, 0.05)
  p <- o$par
  p[names(p) == "alpha"] <- c(0.6, -0.5)[seq_len(sum(names(p) == "alpha"))]
  e_fine <- o$report(p)$kf_step_err
  e_coarse <- .step_obj(sim, 0.2)$report(p)$kf_step_err
  expect_length(e_fine, length(unique(sim$dat$tags$id)))
  expect_true(all(is.finite(e_fine) & e_fine >= 0))
  ## the indicator (Euler's error) is first order: a 4x step, ~4x the ratio
  expect_gt(stats::median(sqrt(e_coarse[e_fine > 0] / e_fine[e_fine > 0])), 2)

  ## reporting it leaves the likelihood and its gradient finite
  expect_true(is.finite(o$fn(p)))
  expect_true(all(is.finite(o$gr(p))))

  ## strong taxis, held fixed, and no sub-steps within the slices
  conf <- sim$conf
  conf$min_dt <- Inf
  par <- sim$par
  par$alpha[] <- rep_len(c(2.5, -2.5), length(par$alpha))
  map <- sim$map
  map$alpha <- factor(rep(NA, length(par$alpha)))
  w <- testthat::capture_warnings(
    fit <- suppressMessages(admove(sim$dat, conf, par, map,
                                   do_sdreport = FALSE, verbose = FALSE)))
  expect_true(any(grepl("time step error", w)))
  expect_named(fit$kf_step, c("min_dt", "ratio", "tol"))

  chk <- list(min_dt = 1, ratio = c(a = 0.05, b = 0.4), tol = 0.1)
  expect_match(.kf_step_warning(chk), "conf\\$min_dt = 0.25")
  expect_null(.kf_step_warning(list(min_dt = 1, ratio = c(a = 0.05), tol = 0.1)))
})
