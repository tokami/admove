
## require(admove); require(testthat)


make_sim_dat <- function(ncov = 1, nt = 2, cellsize = 0.25, units = NULL) {
  grid <- create_grid(cellsize = cellsize, verbose = FALSE)
  tref <- if (is.null(units)) NULL else list(origin = as.Date("2020-01-01"),
                                             units = units)
  cov <- lapply(seq_len(ncov), function(i) {
    sim_cov(grid, nt = nt, tref = tref, verbose = FALSE)
  })
  names(cov) <- paste0("cov", seq_len(ncov))
  suppressWarnings(suppressMessages(
    setup_data(grid = grid, fields = cov, trange = c(0, 1), verbose = FALSE)
  ))
}


test_that("default_sim_par has the same dimensions as default_par", {

  for (ncov in 1:2) {

    dat <- make_sim_dat(ncov)
    conf <- default_conf(dat, verbose = FALSE)

    par_fit <- default_par(dat, conf, verbose = FALSE)
    par_sim <- default_sim_par(NULL, dat, conf = conf)

    for (nm in c("alpha", "beta", "gamma")) {
      expect_equal(dim(par_sim[[nm]]), dim(par_fit[[nm]]))
    }
    expect_equal(dim(par_sim$logSdO), c(2L, 3L))
  }
})


test_that("default_sim_par follows the seasonal structure in conf", {

  dat <- make_sim_dat(2, nt = 4, units = "month")
  conf <- default_conf(dat, n_seasons = 2, verbose = FALSE)

  par_fit <- default_par(dat, conf, verbose = FALSE)
  par_sim <- default_sim_par(NULL, dat, conf = conf)

  expect_equal(dim(par_sim$alpha)[3], 2L)
  expect_equal(dim(par_sim$alpha), dim(par_fit$alpha))
  expect_equal(dim(par_sim$beta), dim(par_fit$beta))
})


test_that("the simulation functions accept several covariates", {

  dat <- make_sim_dat(2)
  conf <- default_conf(dat, verbose = FALSE)

  funcs <- default_sim_funcs(dat, conf, default_sim_par(NULL, dat, conf = conf))

  expect_true(all(c("tax", "dif", "ddif") %in% names(funcs)))

  xy <- matrix(c(mean(dat$grid$xrange), mean(dat$grid$yrange)), 1, 2)
  expect_length(funcs$tax(xy, 0), 2)
  expect_true(all(is.finite(funcs$tax(xy, 0))))
})


test_that("default_sim_par overwrites the defaults and checks the dimensions", {

  dat <- make_sim_dat(1)
  conf <- default_conf(dat, verbose = FALSE)

  alpha <- array(c(0, 2, 1), dim = c(3, 1, 1))
  par <- default_sim_par(list(alpha = alpha), dat, conf = conf)

  expect_equal(par$alpha, alpha)

  expect_error(
    default_sim_par(list(alpha = array(0, dim = c(3, 2, 1))), dat, conf = conf),
    "knots x covariates x seasons"
  )
})


test_that("sim_data keeps every covariate of the data it is given", {

  dat <- make_sim_dat(2)

  set.seed(42)
  res <- sim_data(dat, simulate_cov = FALSE,
                  n_ctags = 10, n_dtags = 1, verbose = FALSE)

  expect_length(res$cov, 2)
  expect_equal(ncol(res$dat$pred$cov), 2)
  expect_equal(dim(res$par_true$alpha)[2], 2L)
  expect_equal(unclass(res$cov[[1]]), unclass(dat$cov[[1]]), ignore_attr = TRUE)
})


test_that("sim_data accepts a data or simulation object as first argument", {

  dat <- make_sim_dat(2)

  set.seed(1)
  res <- sim_data(dat, simulate_cov = FALSE,
                  n_ctags = 5, n_dtags = 1, verbose = FALSE)
  set.seed(1)
  res_named <- sim_data(dat = dat, simulate_cov = FALSE,
                        n_ctags = 5, n_dtags = 1, verbose = FALSE)

  expect_length(res$cov, 2)
  expect_equal(res$par_true, res_named$par_true)
  expect_equal(res$tags, res_named$tags)

  ## an admove_sim brings its own simulation parameters along
  res_sim <- sim_data(res, simulate_cov = FALSE,
                      n_ctags = 5, n_dtags = 1, verbose = FALSE)

  expect_equal(res_sim$par_true$alpha, res$par_true$alpha)
  expect_equal(res_sim$par_true$beta, res$par_true$beta)
})


test_that("re-simulated covariates are the ones the tags are simulated from", {

  dat <- make_sim_dat(2)

  res <- sim_data(dat, simulate_cov = TRUE,
                  n_ctags = 5, n_dtags = 1, verbose = FALSE)

  expect_length(res$cov, 2)
  expect_equal(unclass(res$dat$cov[[1]]), unclass(res$cov[[1]]),
               ignore_attr = TRUE)
  expect_false(isTRUE(all.equal(unclass(res$cov[[1]]),
                                unclass(dat$cov[[1]]),
                                check.attributes = FALSE)))
})


test_that("sim_data routes 'x' to the argument it belongs to", {

  dat <- make_sim_dat(2)

  ## a data object
  res_dat <- sim_data(dat, simulate_cov = FALSE,
                      n_ctags = 5, n_dtags = 1, verbose = FALSE)
  expect_length(res_dat$cov, 2)

  ## covariate fields: the grid follows from them and the fields are kept
  res_cov <- sim_data(dat$cov, n_ctags = 5, n_dtags = 1, verbose = FALSE)
  expect_length(res_cov$cov, 2)
  expect_equal(res_cov$grid$cellsize, dat$grid$cellsize)
  expect_equal(unclass(res_cov$cov[[1]]), unclass(dat$cov[[1]]),
               ignore_attr = TRUE)

  ## a grid
  res_grid <- sim_data(dat$grid, n_ctags = 5, n_dtags = 1, verbose = FALSE)
  expect_equal(res_grid$grid$cellsize, dat$grid$cellsize)

  ## a simulation, which brings its own parameters
  res_sim <- sim_data(res_dat, simulate_cov = FALSE,
                      n_ctags = 5, n_dtags = 1, verbose = FALSE)
  expect_equal(res_sim$par_true$alpha, res_dat$par_true$alpha)

  ## 'x' does not silently overrule an argument that was given as well
  expect_warning(
    sim_data(dat, dat = dat, simulate_cov = FALSE,
             n_ctags = 5, n_dtags = 1, verbose = FALSE),
    "was also supplied"
  )
})


test_that("arguments given explicitly win over the object in 'x'", {

  dat <- make_sim_dat(2)
  src <- sim_data(dat, simulate_cov = FALSE,
                  n_ctags = 5, n_dtags = 1, verbose = FALSE)

  ## a new grid replaces the one of the simulation, everywhere
  grid2 <- create_grid(cellsize = 0.5, verbose = FALSE)
  res <- sim_data(src, grid = grid2, simulate_cov = FALSE,
                  n_ctags = 5, n_dtags = 1, verbose = FALSE)

  expect_equal(res$grid$cellsize, grid2$cellsize)
  expect_equal(res$dat$grid$cellsize, grid2$cellsize)
  expect_length(res$cov, 2)
  ## the parameters still describe the same covariates, so they are kept
  expect_equal(res$par_true$alpha, src$par_true$alpha)

  ## a new configuration and new parameters are used as given
  conf2 <- src$conf
  conf2$drift_scheme <- "central"
  expect_equal(sim_data(src, conf = conf2, simulate_cov = FALSE,
                        n_ctags = 5, n_dtags = 1, verbose = FALSE)$conf$drift_scheme,
               "central")

  par2 <- src$par_true
  par2$alpha[] <- 0
  res_par <- sim_data(src, par = par2, simulate_cov = FALSE,
                      n_ctags = 5, n_dtags = 1, verbose = FALSE)
  expect_true(all(res_par$par_true$alpha == 0))
})


test_that("parameters and configuration are dropped when the covariates change", {

  dat <- make_sim_dat(2)
  src <- sim_data(dat, simulate_cov = FALSE,
                  n_ctags = 5, n_dtags = 1, verbose = FALSE)

  ## the other messages of sim_data() are not under test
  suppressMessages(expect_message(
    res <- sim_data(src, fields = dat$cov[[1]], n_ctags = 5, n_dtags = 1),
    "do not match the covariate structure"
  ))

  expect_length(res$cov, 1)
  expect_equal(dim(res$par_true$alpha)[2], 1L)
  expect_equal(ncol(res$dat$knots_tax), 1L)
  expect_length(res$conf$n_seasons, 1L)
})


## an L-shaped domain: most of the bounding box is not valid
make_l_grid <- function() {
  poly <- sf::st_sf(geometry = sf::st_sfc(sf::st_polygon(list(
    rbind(c(0, 0), c(1, 0), c(1, 0.3), c(0.3, 0.3), c(0.3, 1), c(0, 1), c(0, 0))
  ))))
  create_grid(poly, cellsize = 0.1, verbose = FALSE)
}

in_valid_cells <- function(grid, x, y) {
  !is.na(grid$celltable[cbind(cut(x, grid$xgr, include.lowest = TRUE),
                              cut(y, grid$ygr, include.lowest = TRUE))])
}


test_that("release events are drawn from the valid grid cells", {
  grid <- make_l_grid()
  set.seed(1)
  rel <- sim_release_events(grid, n_release_events = 50)
  expect_true(all(in_valid_cells(grid, rel[, "x0"], rel[, "y0"])))
  rel <- sim_release_events(grid, n_release_events = 50,
                            xrange_rel = c(0.5, 1))
  expect_true(all(in_valid_cells(grid, rel[, "x0"], rel[, "y0"])))
  expect_true(all(rel[, "x0"] >= 0.5 & rel[, "y0"] <= 0.3))
  expect_error(sim_release_events(grid, xrange_rel = c(0.5, 1),
                                  yrange_rel = c(0.5, 1)),
               "No valid grid cell")
})


test_that("simulated tracks stay in the valid grid cells", {
  grid <- make_l_grid()
  cov <- sim_cov(grid, nt = 2, tref = list(origin = as.Date("2020-01-01"),
                                           units = "week"),
                 verbose = FALSE)
  sim <- function(...) {
    set.seed(1)
    sim_tags("d", grid = grid, fields = cov, n_tags = 3, dt_tags = 0.05,
             add_obs_unc = FALSE, target_dif_frac = 1/10, ...)
  }
  res <- suppressWarnings(sim(verbose = FALSE))
  expect_false(anyNA(res$tags[, c("x", "y")]))
  expect_true(all(in_valid_cells(grid, res$tags$x, res$tags$y)))
  ## without rejection, invalid steps are not taken (and reported)
  expect_warning(res <- sim(n_reject = 0), "not taken")
  expect_true(all(in_valid_cells(grid, res$tags$x, res$tags$y)))
})


test_that("simulated tags keep the admove_tags class", {

  res <- sim_data(n_ctags = 5, n_dtags = 1, verbose = FALSE)

  expect_s3_class(res$tags, "admove_tags")
  expect_false(is.null(attr(res$tags, "sref")))
  expect_true(all(c("d", "c") %in% res$tags$tag_type))

  ## and are therefore accepted as the object to simulate from
  expect_s3_class(sim_data(res$tags, n_ctags = 5, n_dtags = 1, verbose = FALSE),
                  "admove_sim")
})


test_that("sim_tags resolves 'x' and 'fit' like sim_data", {

  ## release early and recapture late, so that every tag has a track to keep
  ## (sim_tags() drops mark-recapture tags that end up with a single row)
  set.seed(3)
  rel <- c(0, 0.2)
  rec <- c(0.8, 1)

  dat <- make_sim_dat(2)
  src <- sim_data(dat, simulate_cov = FALSE,
                  n_ctags = 5, n_dtags = 1, verbose = FALSE)

  ## a data object: its grid and covariates are used, not a default grid
  res_dat <- sim_tags("c", dat, n_tags = 10, trange_rel = rel, trange_rec = rec,
                      verbose = FALSE)
  expect_length(res_dat$cov, 2)
  expect_equal(res_dat$grid$cellsize, dat$grid$cellsize)

  ## a simulation brings its parameters along
  res_sim <- sim_tags("c", src, n_tags = 10, trange_rel = rel, trange_rec = rec,
                      verbose = FALSE)
  expect_equal(res_sim$par_true$alpha, src$par_true$alpha)

  ## and an argument given explicitly still wins
  grid2 <- create_grid(cellsize = 0.5, verbose = FALSE)
  res_grid <- sim_tags("c", src, grid = grid2, n_tags = 10, trange_rel = rel,
                       trange_rec = rec, verbose = FALSE)
  expect_equal(res_grid$grid$cellsize, grid2$cellsize)
  expect_equal(res_grid$dat$grid$cellsize, grid2$cellsize)
  expect_equal(res_grid$par_true$alpha, src$par_true$alpha)

  ## covariate fields as 'x': the grid follows from them
  res_cov <- sim_tags("c", dat$cov, n_tags = 10, trange_rel = rel, trange_rec = rec,
                      verbose = FALSE)
  expect_length(res_cov$cov, 2)
  expect_equal(res_cov$grid$cellsize, dat$grid$cellsize)

  ## the vignette's positional form is unchanged
  par <- list(alpha = array(c(0, 20, 10), dim = c(3, 1, 1)),
              beta = array(log(0.05), dim = c(1, 1, 1)))
  knots_tax <- matrix(round(quantile(as.numeric(dat$cov[[1]]),
                                     c(0.05, 0.5, 0.95), na.rm = TRUE), 2), 3, 1)
  res_pos <- sim_tags("c", dat$grid, dat$cov[[1]], par, n_tags = 10,
                      knots_tax = knots_tax, knots_dif = matrix(0, 1, 1),
                      trange_rel = rel, trange_rec = rec, verbose = FALSE)
  expect_equal(res_pos$par_true$alpha, par$alpha)
})


test_that("simulated observation error is estimated by the returned conf", {

  none3 <- rep("none", 3)
  conf <- list(obs_var_type = none3)

  ## archival tags got noise -> estimate it
  expect_equal(admove:::.sim_obs_var_conf(conf, NULL, "d")$obs_var_type,
               c("all_but_last", "none", "none"))
  ## no noisy tag types -> unchanged
  expect_equal(admove:::.sim_obs_var_conf(conf, NULL, NULL)$obs_var_type, none3)
  ## an explicit user setting wins
  expect_equal(admove:::.sim_obs_var_conf(conf, conf, "d")$obs_var_type, none3)
  ## mark-recapture tags are never switched on: their kept positions carry no
  ## simulated noise, and ctags alone cannot estimate it
  expect_equal(admove:::.sim_obs_var_conf(conf, NULL, c("c"))$obs_var_type, none3)
  expect_equal(admove:::.sim_obs_var_conf(conf, NULL, c("d", "c"))$obs_var_type,
               c("all_but_last", "none", "none"))
  ## the numbers are accepted as aliases, and a stronger existing setting is kept
  conf2 <- list(obs_var_type = c(2L, 0L, 0L))
  expect_equal(admove:::.sim_obs_var_conf(conf2, NULL, "d")$obs_var_type,
               c("all", "none", "none"))

  sim <- small_sim()
  expect_equal(sim$conf$obs_var_type[1], "all_but_last")
  expect_false(all(is.na(sim$map$logSdO)))
})


test_that("the CTMC simulator steps with the likelihood's generator", {

  grid <- create_grid(xrange = c(0, 1), yrange = c(0, 1), cellsize = 0.25,
                      verbose = FALSE)
  sim <- withr::with_seed(1, suppressMessages(suppressWarnings(
    sim_data(grid = grid, n_dtags = 2, n_ctags = 5, trange = c(0, 1),
             verbose = FALSE)
  )))
  conf <- sim$conf
  conf$engine <- "ctmc"
  fit <- suppressWarnings(suppressMessages(
    admove(sim$dat, conf, sim$par, sim$map, verbose = FALSE)
  ))

  ## the generator the likelihood builds at the estimates ...
  cc <- admove:::.ctmc_ctx_from_fit(fit, admove:::.nll_data(fit$dat, fit$conf))

  ## ... and the one the simulator builds from a fit (sim_tags(fit = )): the
  ## simulation functions at the estimates, kappa included.
  par_est <- get_par_est(fit$par, fit$map, fit$opt)
  funcs <- default_sim_funcs(fit$dat, fit$conf, par_est)
  nextTo <- get_neighbours(grid)
  ctx_sim <- admove:::.sim_ctmc_ctx(fit$conf, funcs, exp(par_est$logKappa),
                                    fit$dat$grid$xygrid, nextTo,
                                    c(0.25, 0.25, 0.25, 0.25), "expav",
                                    use_tax = TRUE, use_adv = FALSE)
  template <- admove:::make_mstar_template(nextTo)

  for (t in c(0.1, 0.55)) {
    Q_fit <- admove:::.ctmc_generator(cc$ctx, t, template)
    Q_sim <- admove:::.ctmc_generator(ctx_sim, t, template)
    expect_gt(max(abs(Q_fit@x)), 0)
    expect_equal(as.matrix(Q_sim), as.matrix(Q_fit))
  }

  ## and simulating from the fit runs on it
  tg <- withr::with_seed(2, suppressMessages(suppressWarnings(
    sim_tags("d", fit = fit, n_tags = 2, sim_engine = "ctmc", dt_tags = 0.05,
             verbose = FALSE)
  )))
  expect_true(nrow(tg$tags) > 2)
  expect_true(all(is.finite(tg$tags$x) & is.finite(tg$tags$y)))
})


test_that("cached CTMC transitions give the same tracks", {

  grid <- create_grid(xrange = c(0, 1), yrange = c(0, 1), cellsize = 0.25,
                      verbose = FALSE)
  sim <- withr::with_seed(1, suppressMessages(suppressWarnings(
    sim_data(grid = grid, nt = 3, n_dtags = 1, n_ctags = 2, trange = c(0, 3),
             verbose = FALSE)
  )))
  dat <- sim$dat
  funcs <- default_sim_funcs(dat, sim$conf, sim$par_true)
  expect_true(is.function(funcs$key))
  ## the key follows the covariate slices (at 0, 1, 2)
  expect_identical(funcs$key(0.1), funcs$key(0.9))
  expect_false(identical(funcs$key(0.9), funcs$key(1.1)))
  ## a user function drops it
  expect_null(default_sim_funcs(dat, sim$conf, sim$par_true,
                                funcs = list(dif = function(xy, t) -3))$key)

  one <- function(cache, seed) {
    withr::with_seed(seed, admove:::.sim_one_tag(
      sim$conf, funcs, sim$par_true, x0 = 0.5, y0 = 0.5, t0 = 0, t1 = 2.9,
      dt = 0.1, id = "a", tag_type = "c", xygrid = dat$grid$xygrid,
      nextTo = get_neighbours(dat$grid), next_dist = rep(0.25, 4),
      xgr = dat$grid$xgr, ygr = dat$grid$ygr, celltable = dat$grid$celltable,
      xcen = x_centers(dat$grid), ycen = y_centers(dat$grid),
      sim_engine = "ctmc", ctmc_cache = cache,
      use = c(taxis = TRUE, transport = FALSE)))
  }
  cache <- new.env()
  for (seed in 1:3) expect_identical(one(cache, seed), one(NULL, seed))
  ## one entry per covariate slice visited
  expect_length(ls(cache), 3)
})


test_that("sim_cov reports and stores the rho_s it used", {
  grid <- create_grid(cellsize = 0.25, verbose = FALSE)
  expect_message(cov <- sim_cov(grid, nt = 1), "rho_s")
  expect_equal(attr(cov, "sim")$rho_s, mean(grid$cellsize) / 0.125)

  cov <- sim_cov(grid, nt = 1, rho_s = 0.3)
  expect_equal(attr(cov, "sim")$rho_s, 0.3)

  ## kept by sim_data() on the returned fields
  sim <- withr::with_seed(1, suppressMessages(suppressWarnings(
    sim_data(grid = grid, rho_s = 0.5, n_ctags = 5, n_dtags = 1,
             verbose = FALSE)
  )))
  expect_equal(attr(sim$cov[[1]], "sim")$rho_s, 0.5)
  expect_equal(attr(sim$dat$cov[[1]], "sim")$rho_s, 0.5)

  ## sim_data() scales the default range with the grid as sim_cov() does
  sim <- withr::with_seed(1, suppressMessages(suppressWarnings(
    sim_data(grid = grid, n_ctags = 5, n_dtags = 1, verbose = FALSE)
  )))
  expect_equal(attr(sim$cov[[1]], "sim")$rho_s, mean(grid$cellsize) / 0.125)
})


test_that("tags drift with the currents when setup_data() drops grid cells", {
  ## a covariate missing in one column: setup_data() drops those cells, and
  ## sim_tags() must keep the flow field when it rebuilds the data object
  grid <- create_grid(cellsize = 0.1, verbose = FALSE)
  cov <- suppressWarnings(sim_cov(grid, nt = 2, verbose = FALSE))
  cov[1, , ] <- NA
  fu <- cov
  fv <- cov
  fu[] <- 1
  fv[] <- 0
  adv <- prep_flow(fu, fv, units = NULL)
  sim <- function(gam) {
    s0 <- suppressWarnings(sim_data(grid = grid,
                                    fields = list(temp = cov, cur = adv),
                                    n_ctags = 1, n_dtags = 0,
                                    use_dtags = FALSE, verbose = FALSE))
    par <- s0$par_true
    par$gamma[] <- gam
    set.seed(1)
    suppressWarnings(sim_data(grid = grid, fields = list(temp = cov, cur = adv),
                              par = par,
                              n_ctags = 20, n_dtags = 0, use_dtags = FALSE,
                              n_release_events = 2, verbose = FALSE))
  }
  s0 <- sim(0)
  s1 <- sim(0.2)
  expect_lt(nrow(s1$dat$grid$xygrid), nrow(grid$xygrid))
  expect_length(s1$dat$flow, 1)
  dx <- function(s) {
    tg <- s$dat$tags
    mean(vapply(split(tg$x, tg$id), function(x) x[2] - x[1], numeric(1)))
  }
  expect_false(isTRUE(all.equal(s0$dat$tags$x, s1$dat$tags$x)))
  expect_gt(dx(s1), dx(s0))
})


test_that(".conf_fits_dat() does not read conf$transport_gamma as the roles", {

  sim <- small_sim()
  conf <- sim$conf
  conf$transport <- NULL
  expect_false(is.null(conf$transport_gamma))
  expect_true(admove:::.conf_fits_dat(conf, sim$dat))
})
