
## require(admove); require(testthat)

## stand-in for dat$cov: n named scalar fields
fake_cov <- function(n) stats::setNames(as.list(seq_len(n)), paste0("cov", seq_len(n)))


test_that("default_conf returns expected names", {

  dat <- list(
    tags = data.frame(tag_type = c("d", "s", "c")),
    cov = fake_cov(4)
  )

  conf <- default_conf(dat, verbose = FALSE)

  expect_true(is.list(conf))
  expect_named(
    conf,
    c(
      "use_ctags",
      "use_dtags",
      "use_stags",
      "taxis",
      "diffusion",
      "transport",
      "transport_gamma",
      "drift_const",
      "n_seasons_transport",
      "obs_var_type",
      "do_update",
      "engine",
      "ctmc_method",
      "ctmc_nmax",
      "ctmc_groups",
      "kf_groups",
      "drift_scheme",
      "n_seasons",
      "seasonal_spline",
      "seasonal_dif",
      "season_basis",
      "smooth_method",
      "kf_boundary",
      "use_effort",
      "conditioning",
      "effort_link",
      "use_trend",
      "max_time_tagged",
      "detection_bin",
      "detection_bin_origin",
      "min_dt"
    )
  )
})


test_that("default_conf switches seasonal diffusion off by default", {

  dat <- list(
    tags = NULL,
    cov = fake_cov(3)
  )

  conf <- default_conf(dat, verbose = FALSE)

  expect_false(conf$seasonal_dif)
})


test_that("check_conf rejects an invalid seasonal_dif", {

  dat <- list(
    tags = NULL,
    cov = fake_cov(3)
  )

  expect_error(
    check_conf(list(seasonal_dif = c(TRUE, FALSE)), dat, verbose = FALSE),
    "single TRUE or FALSE"
  )
  expect_error(
    check_conf(list(seasonal_dif = NA), dat, verbose = FALSE),
    "single TRUE or FALSE"
  )
})


test_that("default_conf sets natural spline as default smooth", {

  dat <- list(
    tags = NULL,
    cov = fake_cov(5)
  )

  conf <- default_conf(dat, verbose = FALSE)

  expect_equal(conf$smooth_method, "rtmb")
})


test_that("check_conf accepts valid smooth_method and rejects invalid", {

  dat <- list(
    tags = data.frame(tag_type = c("d")),
    cov = fake_cov(3)
  )

  for (m in c("rtmb", "natural", "poly")) {
    expect_equal(
      check_conf(list(smooth_method = m), dat, verbose = FALSE)$smooth_method,
      m
    )
  }

  expect_error(
    check_conf(list(smooth_method = "bspline"), dat, verbose = FALSE),
    "smooth_method"
  )
})


test_that("default_conf detects available tag types correctly", {

  dat <- list(
    tags = data.frame(tag_type = c("d", "d", "s")),
    cov = fake_cov(3)
  )

  conf <- default_conf(dat, verbose = FALSE)

  expect_true(conf$use_dtags)
  expect_true(conf$use_stags)
  expect_false(conf$use_ctags)
})


test_that("default_conf sets sensible default variance options", {

  dat <- list(
    tags = data.frame(tag_type = c("d", "s", "c")),
    cov = fake_cov(2)
  )

  conf <- default_conf(dat, verbose = FALSE)

  expect_equal(conf$obs_var_type, rep("none", 3))
  expect_equal(conf$do_update, c(TRUE,TRUE,FALSE))
  expect_equal(conf$engine, "kf")
  expect_equal(conf$ctmc_method, "expav")
})


test_that("default_conf creates non-seasonal defaults with correct length", {

  dat <- list(
    tags = NULL,
    cov = fake_cov(5)
  )

  conf <- default_conf(dat, verbose = FALSE)

  expect_equal(conf$seasonal_spline, rep(FALSE, 5))
})


test_that("default_conf uses length 1 seasonal defaults when cov is NULL", {

  dat <- list(
    tags = NULL,
    cov = NULL
  )

  conf <- default_conf(dat, verbose = FALSE)

  expect_equal(conf$seasonal_spline, FALSE)
})


test_that("check_conf returns defaults when conf is NULL", {

  dat <- list(
    tags = data.frame(tag_type = c("d")),
    cov = fake_cov(3)
  )

  conf1 <- check_conf(NULL, dat, verbose = FALSE)
  conf2 <- default_conf(dat, verbose = FALSE)

  expect_equal(conf1, conf2)
})


test_that("check_conf fills in missing settings", {

  dat <- list(
    tags = data.frame(tag_type = c("d")),
    cov = fake_cov(3)
  )

  conf <- list(
    taxis = character(0)
  )

  conf_checked <- check_conf(conf, dat, verbose = FALSE)

  expect_equal(conf_checked$taxis, character(0))
  expect_equal(conf_checked$diffusion, c("cov1", "cov2", "cov3"))
  expect_true("use_dtags" %in% names(conf_checked))
  expect_true("engine" %in% names(conf_checked))
  expect_false("seasonal_cov" %in% names(conf_checked))
  expect_true("seasonal_spline" %in% names(conf_checked))
})


test_that("check_conf rejects conf$seasonal_cov, which now lives in the data", {

  dat <- list(
    tags = data.frame(tag_type = c("d")),
    cov = fake_cov(3)
  )

  expect_error(check_conf(list(seasonal_cov = TRUE), dat, verbose = FALSE),
               "setup_data\\(\\.\\.\\., seasonal_fields = TRUE\\)")
})


test_that("the roles name fields of the data", {

  dat <- list(tags = data.frame(tag_type = "d"), cov = fake_cov(2))

  conf <- default_conf(dat, verbose = FALSE)
  expect_equal(conf$taxis, c("cov1", "cov2"))
  expect_equal(conf$diffusion, c("cov1", "cov2"))
  expect_equal(conf$transport, character(0))

  r <- admove:::.roles(dat, modifyList(conf, list(taxis = "cov2",
                                                  diffusion = character(0))))
  expect_equal(r$tax, 2L)
  expect_true(r$dif_const)
  ## a constant diffusion reads no field, only the breakpoints of 'dif_sea'
  expect_length(r$dif, 0L)
  expect_length(r$dif_sea, 1L)

  expect_error(check_conf(list(taxis = "sst"), dat, verbose = FALSE),
               "Unknown covariate\\(s\\) in 'conf\\$taxis': sst")
  expect_error(check_conf(list(transport = "cov1"), dat, verbose = FALSE),
               "Unknown flow field")
  ## a field in the wrong role is named as such
  expect_error(check_conf(list(transport = "cov1"), dat, verbose = FALSE),
               "'cov1' is a covariate; use conf\\$taxis or conf\\$diffusion")
  expect_error(check_conf(list(taxis = 1), dat, verbose = FALSE),
               "character vector")

  ## conf$use_taxis / use_advection are rejected with a pointer to the roles
  expect_error(check_conf(list(use_taxis = FALSE), dat, verbose = FALSE),
               "conf\\$taxis <- character\\(0\\)")
  expect_error(check_conf(list(use_advection = TRUE), dat, verbose = FALSE),
               "no longer used")

  ## the adv_* names of the transport settings are rejected with their new
  ## names
  expect_error(check_conf(list(advection = "cur"), dat, verbose = FALSE),
               "'conf\\$advection' was renamed to 'conf\\$transport'")
  expect_error(check_conf(list(adv_gamma = "xy"), dat, verbose = FALSE),
               "renamed to 'conf\\$transport_gamma'")
  expect_error(check_conf(list(adv_const = TRUE), dat, verbose = FALSE),
               "renamed to 'conf\\$drift_const'")
  expect_error(check_conf(list(n_seasons_adv = 2), dat, verbose = FALSE),
               "renamed to 'conf\\$n_seasons_transport'")
  expect_error(admove:::.check_old_par_names(list(adv_const = matrix(0, 2, 1))),
               "renamed to 'par\\$drift_const'")
  expect_error(admove:::.check_field_names(list(adv = list(cur = NULL))),
               "prep_flow")

  ## data with unnamed scalar fields
  dat_old <- list(tags = NULL, cov = list(1, 2))
  expect_error(default_conf(dat_old, verbose = FALSE), "setup_data\\(fields")
})


test_that("check_conf preserves user supplied values", {

  dat <- list(
    tags = data.frame(tag_type = c("d", "c")),
    cov = fake_cov(2)
  )

  conf <- list(
    taxis = "cov2",
    drift_const = TRUE,
    engine = 2
  )

  conf_checked <- check_conf(conf, dat, verbose = FALSE)

  expect_equal(conf_checked$taxis, "cov2")
  expect_true(conf_checked$drift_const)
  ## numbers are accepted and normalised to the names
  expect_equal(conf_checked$engine, "ctmc")
})


test_that("check_conf keeps extra user settings unchanged", {

  dat <- list(
    tags = NULL,
    cov = NULL
  )

  conf <- list(
    my_custom_option = 123
  )

  conf_checked <- check_conf(conf, dat, verbose = FALSE)

  expect_true("my_custom_option" %in% names(conf_checked))
  expect_equal(conf_checked$my_custom_option, 123)
})


test_that("check_conf errors when conf is not a list", {

  dat <- list(
    tags = NULL,
    cov = NULL
  )

  expect_error(
    check_conf(conf = 1, dat = dat, verbose = FALSE),
    "'conf' must be a list or NULL"
  )
})


test_that("check_conf warns when observation error is estimated from ctags alone", {

  dat <- skjepo$sim$dat
  conf <- default_conf(dat, verbose = FALSE)
  conf$obs_var_type[3] <- 1L

  ## archival and mark-recapture tags: no warning
  expect_no_warning(check_conf(conf, dat, verbose = FALSE))

  ## mark-recapture tags only
  dat_c <- dat
  dat_c$tags <- dat$tags[dat$tags$tag_type == "c", ]
  expect_warning(check_conf(conf, dat_c, verbose = FALSE),
                 "only mark-recapture tags")

  conf$obs_var_type[3] <- 0L
  expect_no_warning(check_conf(conf, dat_c, verbose = FALSE))
})


test_that("ctmc_method takes the method names and rejects the old numbers", {

  expect_silent(admove:::.check_ctmc_method("expm"))
  expect_silent(admove:::.check_ctmc_method("expav"))
  expect_error(admove:::.check_ctmc_method("uniformization"), "must be either")

  ## the old numbering is not remapped: a 1 written for it would otherwise
  ## silently select the other method
  expect_error(admove:::.check_ctmc_method(0), 'replace 0 with "expm"')
  expect_error(admove:::.check_ctmc_method(1), 'replace 1 with "expav"')
  expect_error(admove:::.check_ctmc_method(2), "now given as a string")

  conf <- default_conf(skjepo$sim$dat, verbose = FALSE)
  conf$ctmc_method <- 1
  expect_error(check_conf(conf, skjepo$sim$dat, verbose = FALSE),
               'replace 1 with "expav"')
})


test_that("both CTMC matrix-exponential methods give the same likelihood", {

  grid <- create_grid(xrange = c(0, 1), yrange = c(0, 1), cellsize = 0.25,
                      verbose = FALSE)
  sim <- withr::with_seed(1, suppressMessages(suppressWarnings(
    sim_data(grid = grid, n_dtags = 2, n_ctags = 5, trange = c(0, 1),
             verbose = FALSE)
  )))

  nll <- function(method) {
    conf <- sim$conf
    conf$engine <- 2
    conf$ctmc_method <- method
    obj <- suppressMessages(suppressWarnings(
      admove(sim$dat, conf, sim$par, sim$map, run = FALSE, verbose = FALSE)
    ))$obj
    obj$fn(obj$par)
  }

  expect_equal(nll("expav"), nll("expm"), tolerance = 1e-6)
})


test_that("engine and obs_var_type are configured by name, numbers still work", {

  dat <- skjepo$sim$dat

  conf <- default_conf(dat, verbose = FALSE)
  expect_equal(conf$engine, "kf")
  expect_equal(conf$obs_var_type, rep("none", 3))

  ## names, in any case, and the numbers they replaced
  expect_equal(admove:::.get_engine_integer("ctmc"), 2L)
  expect_equal(admove:::.get_engine_integer("CTMC"), 2L)
  expect_equal(admove:::.get_engine_name(2), "ctmc")
  expect_equal(admove:::.get_engine_name("kf"), "kf")

  expect_equal(admove:::.get_obs_var_type_integer(rep("none", 3)), rep(0L, 3))
  expect_equal(admove:::.get_obs_var_type_name(c(1, 2, 3)),
               c("all_but_last", "all", "data"))

  ## a number assigned into a character setting arrives as "1"
  conf$obs_var_type[1] <- 1L
  expect_equal(admove:::.get_obs_var_type_integer(conf$obs_var_type),
               c(1L, 0L, 0L))
  expect_equal(check_conf(conf, dat, verbose = FALSE)$obs_var_type,
               c("all_but_last", "none", "none"))

  ## check_conf normalises whatever spelling was used
  conf2 <- check_conf(list(engine = 2, obs_var_type = c(0, 0, 2)), dat,
                      verbose = FALSE)
  expect_equal(conf2$engine, "ctmc")
  expect_equal(conf2$obs_var_type, c("none", "none", "all"))

  expect_error(check_conf(list(engine = "kalman"), dat, verbose = FALSE),
               "must be \"kf\"")
  expect_error(check_conf(list(obs_var_type = c("none", "none", "sometimes")),
                          dat, verbose = FALSE),
               "must be one of")
})


test_that("the map follows obs_var_type given by name", {

  dat <- skjepo$sim$dat
  conf <- default_conf(dat, verbose = FALSE)
  par <- suppressMessages(default_par(dat, conf, verbose = FALSE))

  conf_name <- conf
  conf_name$obs_var_type <- c("all", "none", "none")
  conf_num <- conf
  conf_num$obs_var_type <- c(2L, 0L, 0L)

  expect_equal(default_map(dat, conf_name, par)$logSdO,
               default_map(dat, conf_num, par)$logSdO)
})
