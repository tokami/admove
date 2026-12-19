
## require(admove); require(testthat)


make_inputs <- function(time_spline, nsea_dim, nknot = 4, ncov = 2,
                        seasonal_dif = FALSE, nadv = 1) {

  ## default_map() only needs the names of the fields (all in their default
  ## roles) and the spline breakpoints
  dat <- list(time_spline = time_spline,
              cov = stats::setNames(as.list(seq_len(ncov)), paste0("c", seq_len(ncov))),
              flow = stats::setNames(vector("list", nadv), paste0("a", seq_len(nadv))))

  conf <- list(
    use_dtags = TRUE,
    use_stags = FALSE,
    use_ctags = FALSE,
    obs_var_type = c(0L, 0L, 0L),
    seasonal_dif = seasonal_dif
  )

  par <- list(
    alpha = array(0, dim = c(nknot, ncov, nsea_dim)),
    beta = array(0, dim = c(nknot, ncov, nsea_dim)),
    gamma = array(0, dim = c(2, nadv, 1)),
    drift_const = matrix(0, 2, 1),
    logSdO = matrix(0, 2, 3)
  )

  list(dat = dat, conf = conf, par = par)
}

as_map_array <- function(m, par_arr) {
  array(as.integer(m), dim = dim(par_arr))
}

n_estimated <- function(m) {
  v <- as.integer(m)
  length(unique(v[!is.na(v)]))
}


test_that("map entries match the parameter arrays in length", {

  x <- make_inputs(list(c(0, 3, 6, 9), 0), nsea_dim = 4)
  map <- default_map(x$dat, x$conf, x$par)

  expect_length(map$alpha, length(x$par$alpha))
  expect_length(map$beta, length(x$par$beta))
  expect_length(map$gamma, length(x$par$gamma))
})


test_that("diffusion is coupled across seasons by default", {

  x <- make_inputs(list(c(0, 3, 6, 9), 0), nsea_dim = 4)
  map <- default_map(x$dat, x$conf, x$par)

  b <- as_map_array(map$beta, x$par$beta)

  ## every non-intercept coefficient shares one id across the four seasons
  for (k in 2:4) {
    expect_equal(length(unique(b[k, 1, ])), 1L)
  }

  ## intercept stays coupled across seasons as well
  expect_equal(length(unique(b[1, 1, ])), 1L)

  ## taxis, in contrast, is estimated season by season
  a <- as_map_array(map$alpha, x$par$alpha)
  expect_equal(length(unique(a[2, 1, ])), 4L)
})


test_that("conf$seasonal_dif frees season-specific diffusion", {

  x <- make_inputs(list(c(0, 3, 6, 9), 0), nsea_dim = 4, seasonal_dif = TRUE)
  map <- default_map(x$dat, x$conf, x$par)

  b <- as_map_array(map$beta, x$par$beta)

  for (k in 2:4) {
    expect_equal(length(unique(b[k, 1, ])), 4L)
  }

  ## the intercept -- the overall diffusion level -- is freed as well
  expect_equal(length(unique(b[1, 1, ])), 4L)

  x0 <- make_inputs(list(c(0, 3, 6, 9), 0), nsea_dim = 4, seasonal_dif = FALSE)
  map0 <- default_map(x0$dat, x0$conf, x0$par)
  expect_gt(n_estimated(map$beta), n_estimated(map0$beta))
})


test_that("slices a covariate never evaluates are fixed", {

  ## covariate 1 has four spline periods, covariate 2 has one, so slices 2:4
  ## of covariate 2 never enter the likelihood
  x <- make_inputs(list(c(0, 3, 6, 9), 0), nsea_dim = 4)
  map <- default_map(x$dat, x$conf, x$par)

  a <- as_map_array(map$alpha, x$par$alpha)
  b <- as_map_array(map$beta, x$par$beta)

  expect_true(all(is.na(a[, 2, 2:4])))
  expect_true(all(is.na(b[, 2, 2:4])))

  ## covariate 1 keeps all of its slices
  expect_true(all(!is.na(a[2:4, 1, ])))
})


test_that("non-seasonal defaults are unchanged", {

  x <- make_inputs(list(0, 0), nsea_dim = 1)
  map <- default_map(x$dat, x$conf, x$par)

  a <- as_map_array(map$alpha, x$par$alpha)
  b <- as_map_array(map$beta, x$par$beta)
  g <- as_map_array(map$gamma, x$par$gamma)

  ## first taxis coefficient fixed, the rest estimated independently
  expect_true(all(is.na(a[1, , 1])))
  expect_equal(n_estimated(map$alpha), 6L)

  ## diffusion intercept plus one coefficient per remaining knot and covariate
  expect_equal(n_estimated(map$beta), 7L)

  ## advection couples x and y within each field; no constant drift
  expect_equal(g[1, , 1], g[2, , 1])
  expect_equal(n_estimated(map$gamma), 1L)
  expect_true(all(is.na(as.integer(map$drift_const))))
})


test_that("seasonal_dif applies to a single-knot (constant) diffusion", {

  x <- make_inputs(list(c(0, 6), 0), nsea_dim = 2, nknot = 1)
  map0 <- default_map(x$dat, x$conf, x$par)
  expect_equal(n_estimated(map0$beta), 1L)

  x$conf$seasonal_dif <- TRUE
  map1 <- default_map(x$dat, x$conf, x$par)
  expect_equal(n_estimated(map1$beta), 2L)
})


test_that("without flow fields there is no gamma to map", {

  x <- make_inputs(list(c(0, 6), 0), nsea_dim = 2)
  x$conf$transport <- character(0)
  x$par$gamma <- NULL
  map <- default_map(x$dat, x$conf, x$par)

  expect_null(map$gamma)
  expect_true(all(is.na(as.integer(map$drift_const))))
})


test_that(".get_nsea reports one slice per covariate", {

  expect_equal(admove:::.get_nsea(list(time_spline = list(c(0, 3, 6), 0))),
               c(3L, 1L))
  expect_equal(admove:::.get_nsea(list(time_spline = NULL)), 1L)
  expect_equal(admove:::.get_nsea(list(time_spline = list())), 1L)
})


test_that("logSdO is mapped for every tag type that estimates observation error", {

  ## par$logSdO is 2 x 3: rows x/y, columns dtags, stags, ctags
  x <- make_inputs(list(c(0, 6), 0), nsea_dim = 2)
  x$conf$use_dtags <- x$conf$use_stags <- x$conf$use_ctags <- TRUE

  ## nothing estimated
  expect_true(all(is.na(as.integer(default_map(x$dat, x$conf, x$par)$logSdO))))

  ## data-storage tags only: entries 1:2, coupled
  x$conf$obs_var_type <- c(1L, 0L, 0L)
  m <- as.integer(default_map(x$dat, x$conf, x$par)$logSdO)
  expect_equal(m[1], m[2])
  expect_true(all(is.na(m[3:6])))

  ## mark-recapture tags only: entries 5:6, coupled
  x$conf$obs_var_type <- c(0L, 0L, 2L)
  m <- as.integer(default_map(x$dat, x$conf, x$par)$logSdO)
  expect_true(all(is.na(m[1:4])))
  expect_equal(m[5], m[6])
  expect_false(is.na(m[5]))

  ## all three: three distinct levels, x and y coupled within each
  x$conf$obs_var_type <- c(1L, 1L, 1L)
  m <- as.integer(default_map(x$dat, x$conf, x$par)$logSdO)
  expect_equal(m[c(1, 3, 5)], m[c(2, 4, 6)])
  expect_length(unique(m), 3L)
})


test_that("a tag type that is switched off does not get observation error", {

  x <- make_inputs(list(c(0, 6), 0), nsea_dim = 2)
  x$conf$use_ctags <- FALSE
  x$conf$obs_var_type <- c(0L, 0L, 2L)

  expect_true(all(is.na(as.integer(default_map(x$dat, x$conf, x$par)$logSdO))))
})


test_that("without taxis there is no alpha to map", {

  x <- make_inputs(list(0, 0), nsea_dim = 1)
  expect_gt(n_estimated(default_map(x$dat, x$conf, x$par)$alpha), 0)
  x$conf$taxis <- character(0)
  x$par$alpha <- NULL
  expect_null(default_map(x$dat, x$conf, x$par)$alpha)
})


test_that("the maps follow the fields of each role", {

  ## taxis on c2 only (one season), diffusion on c1 (two seasons)
  x <- make_inputs(list(c(0, 6), 0), nsea_dim = 2)
  x$conf$taxis <- "c2"
  x$conf$diffusion <- "c1"
  x$par$alpha <- array(0, c(4, 1, 1))
  x$par$beta <- array(0, c(4, 1, 2))
  map <- default_map(x$dat, x$conf, x$par)
  expect_equal(n_estimated(map$alpha), 3L)
  ## intercept and three slopes, coupled across the two seasons
  expect_equal(n_estimated(map$beta), 4L)

  ## constant diffusion: one coefficient
  x$conf$diffusion <- character(0)
  x$par$beta <- array(0, c(1, 1, 2))
  expect_equal(n_estimated(default_map(x$dat, x$conf, x$par)$beta), 1L)
})
