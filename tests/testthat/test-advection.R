## require(admove); require(testthat)

## Advection = taxis + transport (flow fields) + constant drift: the components
## returned by get_advection() and drawn by plot_advection().


## Unit square with one simulated covariate and a uniform current (u, v).
advection_sim <- function(gamma = 0.5, drift_const = c(0.1, -0.05), ...) {
  grid <- create_grid(cellsize = 0.25, verbose = FALSE)
  cov <- withr::with_seed(1, sim_cov(grid, nt = 2, verbose = FALSE))
  fu <- cov
  fv <- cov
  fu[] <- 0.4
  fv[] <- 0.2
  cur <- prep_flow(fu, fv, units = NULL)
  sim <- withr::with_seed(2, suppressWarnings(suppressMessages(
    sim_data(fields = list(temp = cov, cur = cur), grid = grid,
             trange = c(0, 1),
             par = list(gamma = array(gamma, c(2, 1, 1)),
                        drift_const = matrix(drift_const, 2, 1)),
             n_dtags = 2, n_ctags = 20, verbose = FALSE, ...))))
  sim$conf$drift_const <- TRUE
  sim
}


test_that("get_advection() of a simulation: components and their sum", {
  skip_on_cran()

  sim <- advection_sim()
  a <- get_advection(sim)
  expect_setequal(levels(a$component), c("taxis", "transport", "constant", "total"))

  cmp <- function(nm) unname(as.matrix(a[a$component == nm, c("u", "v")]))
  ## the uniform current times gamma, and the constant drift, in every cell
  expect_equal(unique(cmp("transport")[, 1]), 0.5 * 0.4)
  expect_equal(unique(cmp("transport")[, 2]), 0.5 * 0.2)
  expect_equal(unique(cmp("constant")[, 1]), 0.1)
  expect_equal(unique(cmp("constant")[, 2]), -0.05)
  expect_equal(cmp("total"), cmp("taxis") + cmp("transport") + cmp("constant"))

  ## one component: no total; averaged: one row per cell
  a1 <- get_advection(sim, components = "transport", average = TRUE)
  expect_equal(levels(a1$component), "transport")
  expect_equal(nrow(a1), nrow(sim$dat$pred$grid$xygrid))
  expect_true(all(is.na(a1$time)))

  expect_error(get_advection(sim, components = "currents"), "Unknown advection component")
})


test_that("the components of a fit add up to the drift of the likelihood", {
  skip_on_cran()

  sim <- advection_sim()
  fit <- suppressWarnings(admove(sim, verbose = FALSE))

  k <- 2L
  tk <- fit$dat$pred$time[k]
  a <- get_advection(fit, times = tk)
  cmp <- function(nm) unname(as.matrix(a[a$component == nm, c("u", "v")]))

  ## taxis as stored by add_predictions()
  expect_equal(cmp("taxis"), cbind(fit$pred$hTdx[, k], fit$pred$hTdy[, k]))
  ## transport + constant drift as stored, and as the likelihood's closure
  ## (.make_transport()) gives it
  nontaxis <- admove:::.pred_nontaxis(fit$pred, k)
  expect_equal(cmp("transport") + cmp("constant"), nontaxis)
  hv <- admove:::.get_habi(fit)$transport$val(fit$dat$pred$grid$xygrid, tk)
  expect_equal(nontaxis, unname(hv))
})


test_that("the diffusion gradient is zero for a constant diffusion", {

  sim <- advection_sim()
  sim$conf$diffusion <- character(0)
  sim$par_true$beta <- array(log(0.01), c(1, 1, 1))
  g <- get_advection(sim, components = "diffusion_gradient")
  expect_true(all(g$u == 0 & g$v == 0))
  expect_false(admove:::.advection_has(sim)[["diffusion_gradient"]])
})


test_that("seasonal panels are the union of the seasons of the drawn components", {

  ## stand-in: taxis with 2 seasons, transport (and constant drift) with 3,
  ## over a period of 1
  x <- list(
    dat = list(cov = list(a = 1), flow = list(c = NULL), period = 1,
               trange = c(0, 1), time_spline = list(0)),
    conf = list(taxis = "a", diffusion = "a", transport = "c", n_seasons = 2L,
                seasonal_spline = TRUE, drift_const = FALSE),
    par = list(gamma = array(0, c(2, 1, 3)), drift_const = matrix(0, 2, 3),
               logKappa = 0))
  x <- admove:::.add_class(x, "admove")

  expect_equal(admove:::.advection_seasons(x, "taxis")$n, 2L)
  expect_equal(admove:::.advection_seasons(x, "transport")$n, 3L)
  s <- admove:::.advection_seasons(x, c("taxis", "transport", "constant"))
  expect_equal(s$n, 4L)
  expect_equal(s$breaks, c(0, 1 / 3, 0.5, 2 / 3), tolerance = 1e-8)
  ## one time in the middle of each season
  expect_true(all(s$t > s$breaks & s$t < s$upper))
})


test_that("plot_advection() and its wrappers draw fits and simulations", {
  skip_on_cran()

  sim <- advection_sim()
  fit <- suppressWarnings(admove(sim, verbose = FALSE))
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())

  expect_silent(plot_advection(fit))
  expect_silent(plot_advection(fit, separate = TRUE))
  expect_silent(plot_advection(fit, components = c("taxis", "diffusion_gradient")))
  expect_silent(plot_taxis(fit))
  expect_silent(plot_transport(fit))
  expect_silent(plot_transport(fit, constant = FALSE))
  expect_silent(plot_advection(sim, separate = TRUE))

  ## separate panels leave out components the model does not have
  sim$conf$drift_const <- FALSE
  sim$par_true$drift_const <- matrix(0, 2, 1)
  expect_silent(plot_advection(sim, components = c("transport", "constant"),
                               separate = TRUE))

  ## no transport and no constant drift
  fit0 <- small_fit()
  expect_error(plot_transport(fit0), "no transport")
  expect_error(plot_advection(fit0, components = c("transport", "constant"),
                              separate = TRUE), "none of the requested")
})


test_that("get_advection() averages a single time", {

  sim <- advection_sim()
  tk <- sim$dat$pred$time[1L]
  a1 <- get_advection(sim, times = tk, average = TRUE)
  a0 <- get_advection(sim, times = tk, average = FALSE)
  expect_equal(a1[, c("u", "v")], a0[, c("u", "v")])
})


test_that("the constant drift follows the rule of the likelihood", {

  ## with a flow field, a fixed drift (conf$drift_const = FALSE) moves the
  ## tags, so it is part of the advection
  sim <- advection_sim()
  sim$conf$drift_const <- FALSE
  expect_true(admove:::.advection_has(sim)[["constant"]])
  a <- get_advection(sim, components = "constant")
  expect_equal(unique(a$u), 0.1)
  expect_equal(unique(a$v), -0.05)

  ## without a flow field, a non-zero drift switches the constant drift on
  ## in the simulator, so the tags move and the conf of the fit estimates it
  grid <- create_grid(cellsize = 0.25, verbose = FALSE)
  cov <- withr::with_seed(1, sim_cov(grid, nt = 2, verbose = FALSE))
  sim_dc <- function(dc) {
    withr::with_seed(2, suppressWarnings(suppressMessages(
      sim_data(fields = list(temp = cov), grid = grid, trange = c(0, 1),
               par = list(drift_const = matrix(dc, 2, 1)),
               n_dtags = 0, n_ctags = 10, verbose = FALSE))))
  }
  s1 <- sim_dc(c(0.5, 0))
  s0 <- sim_dc(c(0, 0))
  expect_true(s1$conf$drift_const)
  expect_false(isTRUE(s0$conf$drift_const))
  expect_true(admove:::.advection_has(s1)[["constant"]])
  expect_false(admove:::.advection_has(s0)[["constant"]])
  expect_false(isTRUE(all.equal(s1$tags$x, s0$tags$x)))
})


test_that("a shared arrow scale is the largest speed over the objects", {

  sim <- advection_sim()
  comps <- c("taxis", "transport", "constant")
  t <- sim$dat$pred$time
  a <- get_advection(sim, components = comps, times = t, average = TRUE)
  tot <- a[a$component == "total", ]
  expect_equal(admove:::.advection_max_speed(sim, comps, t, average = TRUE),
               max(sqrt(tot$u^2 + tot$v^2)))
})


test_that("plot_advection() panel titles: main = \"\" suppresses all of them", {

  ttl <- admove:::.advection_panel_titles
  lab <- c("Mar 2020", "Nov 2020")

  ## main = "" from the caller: no titles, also no panel labels
  expect_identical(ttl("", lab, shared = FALSE, no_titles = TRUE), c("", ""))
  expect_identical(ttl("", lab, shared = TRUE, no_titles = TRUE), c("", ""))

  ## an internal "" (NULL default with separate components) keeps the labels
  expect_identical(ttl("", lab, shared = FALSE), lab)

  ## a single panel: main with its label in brackets
  expect_identical(ttl("Taxis", "Mar 2020", shared = FALSE), "Taxis (Mar 2020)")
  expect_identical(ttl("Taxis", "", shared = FALSE), "Taxis")

  ## shared panels: labels only (main is drawn once above them)
  expect_identical(ttl("Taxis", lab, shared = TRUE), lab)

  ## one main per panel replaces the labels
  expect_identical(ttl(c("A", "B"), lab, shared = TRUE), c("A", "B"))
})
