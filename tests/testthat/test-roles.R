## Field roles: conf$taxis, conf$diffusion, conf$transport select the fields of
## each model component by name. See dev/code_notes.org, "Field roles".

## Unit square with a field 'a' that changes at t = 1 and 2 and a static field
## 'b', and a few simulated tags at liberty across the slices of 'a'.
roles_dat <- function(static_b = TRUE) {
  grid <- create_grid(cellsize = 0.25, verbose = FALSE)
  a <- withr::with_seed(11, sim_cov(grid, nt = 3, verbose = FALSE))
  b <- withr::with_seed(12, sim_cov(grid, nt = 1, verbose = FALSE))
  if (!static_b) {
    ## the same values in every slice of 'a'
    b3 <- a
    for (k in seq_len(dim(a)[3])) b3[, , k] <- unclass(b)[, , 1]
    b <- b3
  }
  sim <- withr::with_seed(13, suppressWarnings(suppressMessages(
    sim_data(grid = grid, fields = list(a = a), trange = c(0, 3),
             trange_rel = c(0, 0.5), trange_rec = c(2.2, 3),
             n_dtags = 2, n_ctags = 15, verbose = FALSE))))
  suppressWarnings(suppressMessages(
    setup_data(grid = grid, fields = list(a = a, b = b), tags = sim$dat$tags,
               trange = c(0, 3), n_knots_dif = 2, verbose = FALSE)))
}

roles_obj <- function(dat, conf, par, map = NULL) {
  if (is.null(map)) map <- default_map(dat, conf, par)
  suppressWarnings(suppressMessages(
    admove(dat, conf, par, map, run = FALSE, verbose = FALSE)))$obj
}


test_that("the parameters follow the fields of each role", {

  dat <- roles_dat()
  conf <- default_conf(dat, verbose = FALSE)
  expect_equal(conf$taxis, c("a", "b"))
  expect_equal(conf$diffusion, c("a", "b"))

  conf$taxis <- "b"
  conf$diffusion <- "a"
  par <- default_par(dat, conf, verbose = FALSE)
  expect_equal(dim(par$alpha), c(3L, 1L, 1L))
  expect_equal(dim(par$beta), c(2L, 1L, 1L))

  ## constant diffusion and no taxis
  conf$taxis <- character(0)
  conf$diffusion <- character(0)
  par <- default_par(dat, conf, verbose = FALSE)
  expect_null(par$alpha)
  expect_equal(dim(par$beta), c(1L, 1L, 1L))
  map <- default_map(dat, conf, par)
  expect_equal(nlevels(map$beta), 1L)

  ## parameters built for other roles are rejected before the model is built
  par_all <- default_par(dat, default_conf(dat, verbose = FALSE), verbose = FALSE)
  expect_error(admove(dat, conf, par_all, run = FALSE, verbose = FALSE),
               "par\\$alpha is 3 x 2")
})


test_that("a role gives the likelihood of the full model with the other coefficients at 0", {
  skip_on_cran()

  dat <- roles_dat()

  ## taxis on 'a', diffusion on 'b'
  conf_r <- default_conf(dat, verbose = FALSE)
  conf_r$taxis <- "a"
  conf_r$diffusion <- "b"
  par_r <- default_par(dat, conf_r, verbose = FALSE)
  par_r$alpha[, 1, ] <- c(0, 0.4, -0.3)
  par_r$beta[, 1, ] <- par_r$beta[, 1, ] + c(0, 0.3)

  ## both fields in both roles, the coefficients of the other field at 0
  conf_f <- default_conf(dat, verbose = FALSE)
  par_f <- default_par(dat, conf_f, verbose = FALSE)
  par_f$alpha[] <- 0
  par_f$alpha[, 1, ] <- par_r$alpha[, 1, ]
  par_f$beta[] <- 0
  par_f$beta[, 2, ] <- par_r$beta[, 1, ]
  par_f$logKappa <- par_r$logKappa

  for (engine in c("kf", "ctmc")) {
    conf_r$engine <- conf_f$engine <- engine
    nll_r <- roles_obj(dat, conf_r, par_r)$fn()
    nll_f <- roles_obj(dat, conf_f, par_f)$fn()
    expect_equal(nll_r, nll_f, tolerance = 1e-10, info = engine)
  }

  ## a constant diffusion is a single-knot smooth
  conf_c <- conf_r
  conf_c$engine <- "kf"
  conf_c$diffusion <- character(0)
  par_c <- default_par(dat, conf_c, verbose = FALSE)
  par_c$alpha <- par_r$alpha
  par_c$beta[] <- 0.7
  par_1 <- par_r
  par_1$beta[] <- 0.7
  conf_r$engine <- "kf"
  expect_equal(roles_obj(dat, conf_c, par_c)$fn(),
               roles_obj(dat, conf_r, par_1)$fn(), tolerance = 1e-10)
})


test_that("the CTMC generator cache keys on the taxis slices as well", {
  skip_on_cran()

  ## taxis on the time-varying 'a', diffusion on 'b': static, or the same
  ## values repeated in every slice of 'a'. Keyed on the diffusion slices
  ## alone, the static version reused the generator of the first slice of 'a'.
  d_static <- roles_dat(static_b = TRUE)
  d_rep <- roles_dat(static_b = FALSE)
  d_rep$knots_tax <- d_static$knots_tax
  d_rep$knots_dif <- d_static$knots_dif

  conf <- default_conf(d_static, verbose = FALSE)
  conf$engine <- "ctmc"
  conf$taxis <- "a"
  conf$diffusion <- "b"
  par <- default_par(d_static, conf, verbose = FALSE)
  par$alpha[, 1, ] <- c(0, 0.8, -0.6)
  par$beta[, 1, ] <- par$beta[, 1, ] + c(0, 0.3)

  o1 <- roles_obj(d_static, conf, par)
  o2 <- roles_obj(d_rep, conf, par)
  expect_equal(o1$fn(), o2$fn(), tolerance = 1e-10)
})


test_that("predictions, summary and plots follow the roles", {

  dat <- roles_dat()
  conf <- default_conf(dat, verbose = FALSE)
  conf$taxis <- "b"
  conf$diffusion <- "a"
  par <- default_par(dat, conf, verbose = FALSE)
  fit <- suppressWarnings(admove(dat, conf, par, verbose = FALSE,
                                 do_sdreport = FALSE))

  ## one column per field of the role
  expect_equal(dim(fit$rep$pref_taxis_pred)[2], 1L)
  expect_equal(dim(fit$rep$pref_dif_pred)[2], 1L)

  out <- capture.output(summary(fit))
  expect_true(any(grepl("taxis: +b$", out)))
  expect_true(any(grepl("diffusion: +a$", out)))

  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())
  expect_silent(plot_pref_func(fit))
  expect_silent(plot_pref_func(fit, type = "diffusion"))

  ## no taxis: the taxis panels are dropped, the taxis plots refuse
  conf0 <- conf
  conf0$taxis <- character(0)
  fit0 <- suppressWarnings(admove(dat, conf0, verbose = FALSE,
                                  do_sdreport = FALSE))
  expect_null(fit0$rep$pref_taxis_pred)
  expect_error(plot_taxis(fit0), "no taxis")
  expect_true(any(grepl("taxis: +none$", capture.output(summary(fit0)))))
})


test_that("setup_data takes the fields apart by kind and checks their names", {

  dat <- roles_dat()
  expect_named(dat$cov, c("a", "b"))
  expect_null(dat$flow)

  grid <- dat$grid
  a <- dat$cov$a
  ## unnamed fields are named by position
  d1 <- suppressWarnings(suppressMessages(
    setup_data(grid = grid, fields = a, trange = c(0, 1), verbose = FALSE)))
  expect_named(d1$cov, "field1")

  expect_error(setup_data(grid = grid, fields = list(a = a, a = a),
                          verbose = FALSE),
               "unique names")
  expect_error(setup_data(grid = grid, fields = list(a = 1:3), verbose = FALSE),
               "prep_cov\\(\\)")
  ## setup_data() has no 'cov' argument
  expect_error(setup_data(grid = grid, cov = a, verbose = FALSE),
               "unused argument")
})


test_that("a field in no role, or under a constant diffusion, leaves the model unchanged", {
  skip_on_cran()

  ## 'a' changes at t = 1 and 2; with taxis on the static 'b' and diffusion
  ## constant or on 'b', 'a' must not cut the time grid, the CTMC lattice or
  ## the generator cache: the data without 'a' give the same likelihood
  d_ab <- roles_dat()
  d_b <- suppressWarnings(suppressMessages(
    setup_data(grid = d_ab$grid, fields = list(b = d_ab$cov$b),
               tags = d_ab$tags, trange = c(0, 3), n_knots_dif = 2,
               verbose = FALSE)))
  expect_equal(d_b$knots_tax[, 1], d_ab$knots_tax[, 2])

  for (dif in list(character(0), "b")) {
    for (engine in c("kf", "ctmc")) {
      nll <- vapply(list(d_ab, d_b), function(d) {
        conf <- default_conf(d, verbose = FALSE)
        conf$engine <- engine
        conf$taxis <- "b"
        conf$diffusion <- dif
        par <- default_par(d, conf, verbose = FALSE)
        par$alpha[, 1, ] <- c(0, 0.5, -0.4)
        roles_obj(d, conf, par)$fn()
      }, numeric(1))
      expect_equal(nll[1], nll[2], tolerance = 1e-10,
                   info = paste(engine, length(dif)))
    }
  }

  ## the automatic KF step ignores the slices of 'a' as well
  dt <- vapply(list(d_ab, d_b), function(d) {
    conf <- default_conf(d, verbose = FALSE)
    conf$taxis <- "b"
    conf$diffusion <- character(0)
    as.numeric(admove:::.resolve_min_dt(d, conf))
  }, numeric(1))
  expect_equal(dt[1], dt[2])
})


test_that("the simulators match an unnamed seasonal_fields to the fields as given", {

  grid <- create_grid(cellsize = 0.25, verbose = FALSE)
  tr <- list(origin = as.Date("2020-01-01"), units = "month")
  temp <- withr::with_seed(1, sim_cov(grid, nt = 12, tref = tr, verbose = FALSE))
  fu <- temp
  fu[] <- 0.01
  cur <- prep_flow(fu, fu, units = NULL)

  ## vector field first: TRUE belongs to 'cur', not to the first scalar field
  sim <- withr::with_seed(2, suppressWarnings(suppressMessages(
    sim_data(grid = grid, fields = list(cur = cur, temp = temp),
             seasonal_fields = c(TRUE, FALSE), trange = c(0, 12),
             n_ctags = 3, n_dtags = 1, verbose = FALSE))))
  expect_equal(unname(sim$dat$seasonal_flow), TRUE)
  expect_equal(sim$dat$seasonal_cov, FALSE)

  expect_error(sim_data(grid = grid, fields = list(cur = cur, temp = temp),
                        seasonal_fields = c(TRUE, FALSE, TRUE), verbose = FALSE),
               "one logical value per field \\(cur, temp\\)")
})


test_that("plot_compare matches the preference panels by field name", {
  skip_on_cran()

  dat <- roles_dat()
  conf <- default_conf(dat, verbose = FALSE)
  fit_ab <- suppressWarnings(admove(dat, conf, verbose = FALSE,
                                    do_sdreport = FALSE))
  conf_b <- conf
  conf_b$taxis <- "b"
  fit_b <- suppressWarnings(admove(dat, conf_b, verbose = FALSE,
                                   do_sdreport = FALSE))
  conf_0 <- conf
  conf_0$taxis <- character(0)
  fit_0 <- suppressWarnings(admove(dat, conf_0, verbose = FALSE,
                                   do_sdreport = FALSE))

  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())
  expect_no_error(plot_compare(fit_ab, fit_b, quantity = c("pref", "taxis")))
  ## a fit without taxis is left out of the taxis panels
  expect_no_error(plot_compare(fit_b, fit_0, quantity = c("pref", "taxis", "dif")))
  expect_no_error(plot_compare(fit_0, fit_b, quantity = "pref"))
})
