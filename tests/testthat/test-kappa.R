## require(admove); require(testthat)


test_that("default_map fixes logKappa", {

  map <- with(skjepo$sim, default_map(dat, conf, par))

  expect_true(all(is.na(map$logKappa)))
})


test_that("the default kappa is the geometric mean of the per-tag-type values", {

  dat <- skjepo$sim$dat
  conf <- skjepo$sim$conf

  kt <- admove:::.kappa_by_tag_type(dat,
                                    admove:::.get_tags_in_use(dat, conf),
                                    seq_along(dat$cov))

  ## the example carries both data-storage and mark-recapture tags
  expect_gt(length(kt), 1)

  par <- default_par(dat, conf, verbose = FALSE)

  expect_equal(exp(par$logKappa), exp(mean(log(kt))))

  ## a pooled median could fall outside the per-type values; a geometric mean
  ## cannot
  expect_gt(exp(par$logKappa), min(kt))
  expect_lt(exp(par$logKappa), max(kt))
})


test_that("only the taxis fields scale kappa", {

  dat <- skjepo$sim$dat
  conf <- skjepo$sim$conf

  ## add a second covariate with a different range-to-gradient ratio, e.g. one
  ## that only informs diffusion, and check that it only affects kappa when it is
  ## included. (Rescaling a covariate would not do: kappa = dk * sqrt(2 D0 / T)
  ## / G is invariant to that when the knots are rescaled with it.)
  dat2 <- dat
  co <- dat$cov[[1]]
  co[] <- array(rep(seq_len(dim(co)[1]), prod(dim(co)[-1])), dim(co))
  dat2$cov <- c(dat$cov, list(co))
  dat2$time_cov <- c(dat$time_cov, dat$time_cov[1])

  k_all <- admove:::.kappa_by_tag_type(dat2,
                                       admove:::.get_tags_in_use(dat2, conf),
                                       seq_along(dat2$cov))
  k_one <- admove:::.kappa_by_tag_type(dat2,
                                       admove:::.get_tags_in_use(dat2, conf),
                                       1L)
  k_ref <- admove:::.kappa_by_tag_type(dat,
                                       admove:::.get_tags_in_use(dat, conf),
                                       1L)

  expect_false(isTRUE(all.equal(unname(k_all), unname(k_one))))
  expect_equal(k_one, k_ref)

  ## invariance to a pure rescaling of a covariate together with its knots
  dat3 <- dat
  dat3$cov[[1]][] <- unclass(dat$cov[[1]]) * 100
  dat3$knots_tax <- dat$knots_tax * 100
  expect_equal(admove:::.kappa_by_tag_type(dat3, admove:::.get_tags_in_use(dat3, conf), 1L),
               k_ref)
})


test_that("kappa scales with the knot spacing", {

  dat <- skjepo$sim$dat
  conf <- skjepo$sim$conf
  tags <- admove:::.get_tags_in_use(dat, conf)

  k_ref <- admove:::.kappa_by_tag_type(dat, tags, 1L)

  ## same knot range, twice the knots: half the spacing, half the kappa
  kn <- range(dat$knots_tax[, 1])
  dat2 <- dat
  dat2$knots_tax <- matrix(seq(kn[1], kn[2], length.out = 2 * nrow(dat$knots_tax) - 1))
  expect_equal(admove:::.kappa_by_tag_type(dat2, tags, 1L), k_ref / 2)
})


test_that("the diffusion start recovers D from a random walk", {

  set.seed(1)
  D <- 50
  dt <- 2
  n <- 2000
  tags <- data.frame(tag_type = "c",
                     id = rep(seq_len(n), each = 2),
                     t = rep(c(0, dt), n),
                     x = 0, y = 0)
  tags$x[tags$t > 0] <- rnorm(n, 0, sqrt(2 * D * dt))
  tags$y[tags$t > 0] <- rnorm(n, 0, sqrt(2 * D * dt))

  D0 <- admove:::.diffusion_by_tag_type(tags)
  expect_named(D0, "c")
  expect_equal(unname(D0), D, tolerance = 0.1)
})


test_that("default_par starts beta at a flat diffusion from the displacements", {

  dat <- skjepo$sim$dat
  conf <- skjepo$sim$conf

  D0 <- admove:::.diffusion_by_tag_type(admove:::.get_tags_in_use(dat, conf))
  par <- default_par(dat, conf, verbose = FALSE)

  ## all on the covariate that carries the intercept, so D is flat at D0
  expect_equal(par$beta[, 1, ], rep(mean(log(D0)), length(par$beta[, 1, ])))
  expect_true(all(par$beta[, -1, ] == 0))
})


test_that("default_par rejects taxis fields that do not exist", {

  dat <- skjepo$sim$dat
  conf <- skjepo$sim$conf
  conf$taxis <- "nope"

  expect_error(default_par(dat, conf, verbose = FALSE),
               "Unknown covariate\\(s\\) in 'conf\\$taxis': nope")
})


test_that("without taxis there is no alpha and kappa is 1", {

  dat <- skjepo$sim$dat
  conf <- skjepo$sim$conf
  conf$taxis <- character(0)

  par <- default_par(dat, conf, verbose = FALSE)
  expect_null(par$alpha)
  expect_equal(par$logKappa, 0)
  expect_null(default_map(dat, conf, par)$alpha)
})


test_that(".check_kappa_map is silent when logKappa is fixed", {

  sim <- skjepo$sim

  expect_silent(
    admove:::.check_kappa_map(sim$par, sim$map, sim$conf)
  )
})


test_that(".check_kappa_map warns when logKappa is estimated", {

  sim <- skjepo$sim
  map <- sim$map
  map$logKappa <- factor(1)

  expect_warning(
    admove:::.check_kappa_map(sim$par, map, sim$conf),
    "confounded with alpha"
  )

  ## logKappa missing from map is also estimated by RTMB
  map$logKappa <- NULL

  expect_warning(
    admove:::.check_kappa_map(sim$par, map, sim$conf),
    "confounded with alpha"
  )
})


test_that(".check_kappa_map is silent when alpha is anchored at a non-zero value", {

  sim <- skjepo$sim
  map <- sim$map
  map$logKappa <- factor(1)

  ## alpha[1,,] is fixed by default_map(); holding it at a non-zero value pins
  ## the scale of alpha and makes kappa identifiable
  par <- sim$par
  par$alpha[1, 1, 1] <- 0.5

  expect_silent(
    admove:::.check_kappa_map(par, map, sim$conf)
  )
})


test_that(".check_kappa_map is silent when taxis is switched off", {

  sim <- skjepo$sim
  map <- sim$map
  map$logKappa <- factor(1)
  par <- sim$par
  par$alpha <- NULL
  map$alpha <- NULL

  expect_silent(
    admove:::.check_kappa_map(par, map, sim$conf)
  )
})


test_that("summary reports the fixed kappa scale", {

  fit <- small_fit()

  out <- capture.output(summary(fit))

  expect_true(any(grepl("kappa (fixed scale)", out, fixed = TRUE)))
})


test_that("the diffusion start survives mostly zero displacements", {

  ## 70 of 100 tags recaptured at the release position (with round-off, as on
  ## a lattice), so median(d^2 / dt) is ~0 and must not give D ~ 1e-32
  set.seed(1)
  n <- 100
  tags <- data.frame(tag_type = "c", id = rep(seq_len(n), each = 2),
                     t = rep(c(0, 1), n), x = 0, y = 0)
  moved <- tags$t > 0 & tags$id > 70
  tags$x[moved] <- rnorm(sum(moved), 0, 0.3)
  tags$y[moved] <- rnorm(sum(moved), 0, 0.3)
  still <- tags$t > 0 & tags$id <= 70
  tags$x[still] <- 1e-17

  D0 <- admove:::.diffusion_by_tag_type(tags)
  d2 <- tags$x[tags$t > 0]^2 + tags$y[tags$t > 0]^2
  expect_equal(unname(D0), sum(d2) / (4 * n))
})


test_that("default_par starts D from the grid cell when no tag moved", {

  sim <- small_sim()
  dat <- sim$dat
  first <- !duplicated(dat$tags$id)
  pos <- dat$tags[first, c("id", "x", "y")]
  dat$tags$x <- pos$x[match(dat$tags$id, pos$id)]
  dat$tags$y <- pos$y[match(dat$tags$id, pos$id)]
  expect_length(admove:::.diffusion_by_tag_type(dat$tags), 0)

  par <- default_par(dat, sim$conf, verbose = FALSE)
  st <- admove:::.get_tag_steps(admove:::.get_tags_in_use(dat, sim$conf))
  h <- admove:::.kf_cellsize(dat)
  expect_equal(par$beta[1, 1, 1], log(h^2 / (4 * median(st$dt[st$dt > 0]))))
  expect_true(all(is.finite(par$beta)))
})


test_that("default_par starts the observation sd at half a grid cell", {

  sim <- small_sim()
  par <- default_par(sim$dat, sim$conf, verbose = FALSE)
  expect_equal(par$logSdO, matrix(log(admove:::.kf_cellsize(sim$dat) / 2), 2, 3))
})
