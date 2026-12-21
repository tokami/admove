## tag_occupancy(): the smoothed cell distribution between observations
## (van Dam-Bates et al., submitted, Web Appendix C), checked against the
## forward-backward product written out with dense matrix exponentials.

.occ_fit <- function(detection_bin = NULL, D = 0.3) {
  grid <- create_grid(xrange = c(0, 3), yrange = c(0, 3), cellsize = c(1, 1),
                      verbose = FALSE)
  cov <- prep_cov(matrix(1:9 + 0, 3, 3), x_centers = c(0.5, 1.5, 2.5),
                  y_centers = c(0.5, 1.5, 2.5), times = 0, verbose = FALSE)
  rec <- data.frame(id = c("r1", "r2"), x = c(0.5, 2.5), y = c(0.5, 2.5),
                    t_on = 0, t_off = NA)
  det <- prep_detectors(rec, grid, d50 = 1, slope = 0.3, effort_type = "rx",
                        verbose = FALSE)
  tg <- data.frame(t = c(0, 0.5, 1.5), x = c(1.5, 0.5, 2.5), y = c(1.5, 0.5, 2.5),
                   id = "A", effort_type = c(NA, "rx", "rx"),
                   detector = c(NA, "r1", "r2"))
  tags <- prep_tags(tg, tag_type = "s", names = c(t = "t", x = "x", y = "y", id = "id"),
                    verbose = FALSE)
  dat <- suppressMessages(setup_data(grid = grid, fields = cov, tags = tags, effort = det,
                                     trange = c(0, 3),
                                     knots_tax = matrix(c(1, 5, 9), ncol = 1),
                                     knots_dif = matrix(5, ncol = 1), verbose = FALSE))
  conf <- default_conf(dat, verbose = FALSE)
  conf$engine <- "ctmc"
  conf$taxis <- character(0)
  conf$detection_bin <- detection_bin
  par <- suppressMessages(default_par(dat, conf, verbose = FALSE))
  par$beta[] <- log(D)
  par$logQ[] <- log(3)
  par$logM <- log(0.2)
  map <- default_map(dat, conf, par)
  fit <- suppressMessages(admove(dat, conf, par, map, run = FALSE, verbose = FALSE))
  fit$opt <- list(par = fit$obj$par)
  class(fit) <- "admove"
  attr(fit, "tref") <- tref(dat)
  attr(fit, "sref") <- sref(dat)
  fit
}

## the monitored generator(s) of the fixture, dense, with the operator
## P(h) D (D: no detection without a row)
.occ_ops <- function(fit) {
  tmb <- .nll_data(fit$dat, fit$conf)
  prep <- .prep_effort_model(fit$dat, fit$conf, verbose = FALSE)
  tmb <- .nll_data_effort(tmb, prep, fit$conf)
  cc <- .ctmc_ctx_from_fit(fit, tmb, effort = TRUE)
  dd <- cc$ctx$det
  G <- as.matrix(dd$gen$Q(0, 1))
  N <- nrow(G)
  D <- diag(N)
  D[10, 10] <- 0
  op <- function(G, h) as.matrix(Matrix::expm(Matrix::Matrix(G * h))) %*% D
  list(dd = dd, G = G, N = N, op = op,
       a0 = c(0, 0, 0, 0, 1, 0, 0, 0, 0, rep(0, N - 9)),
       term = replace(rep(1, N), 10, 0))
}


test_that("tag_occupancy() is the forward-backward product (timed detections)", {
  skip_on_cran()

  fit <- .occ_fit()
  occ <- tag_occupancy(fit, times = c(0.25, 1, 2.5), dt = 0.01, verbose = FALSE)
  z <- occ$tags[[1]]
  o <- .occ_ops(fit)
  op <- function(h) o$op(o$G, h)
  e1 <- c(o$dd$ctx$eff$det_w(1, 1, 0.5), rep(0, o$N - 9))
  e2 <- c(o$dd$ctx$eff$det_w(1, 2, 1.5), rep(0, o$N - 9))
  sm <- function(t) {
    if (t <= 0.5) {
      a <- o$a0 %*% op(t)
      b <- op(0.5 - t) %*% (e1 * (op(1) %*% (e2 * (op(1.5) %*% o$term))))
    } else if (t <= 1.5) {
      a <- ((o$a0 %*% op(0.5)) * e1) %*% op(t - 0.5)
      b <- op(1.5 - t) %*% (e2 * (op(1.5) %*% o$term))
    } else {
      a <- ((((o$a0 %*% op(0.5)) * e1) %*% op(1)) * e2) %*% op(t - 1.5)
      b <- op(3 - t) %*% o$term
    }
    v <- as.numeric(a) * as.numeric(b)
    v[1:9] / sum(v)
  }
  for (k in 1:3) expect_equal(z$prob[, k], sm(z$times[k]), tolerance = 1e-10)

  ## monitored until the end of the study; the time alive is below its length
  expect_equal(z$t_stop, 3)
  expect_lt(sum(z$occupancy), 3)
  expect_equal(z$track$p_alive[1], 1)
  ## at a detection the animal is pulled towards its receiver (r1 south-west,
  ## r2 north-east of the release)
  mx <- function(t) z$track$mean_x[which.min(abs(z$track$t - t))]
  expect_lt(mx(0.5), 1.5)
  expect_gt(mx(1.5), 1.5)

  ## a window
  occ2 <- tag_occupancy(fit, from = 0.5, to = 1.5, dt = 0.01, verbose = FALSE)
  expect_lt(sum(occ2$tags[[1]]$occupancy), 1 + 1e-9)

  expect_output(print(occ), "time alive")
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())
  expect_silent(plot_tag_occupancy(occ))
})


test_that("tag_occupancy() smooths inside bins with detections (binned)", {
  skip_on_cran()

  fit <- .occ_fit(detection_bin = 0.5)
  occ <- tag_occupancy(fit, times = c(0.25, 0.75, 1.2, 1.8, 2.5), dt = 0.01,
                       verbose = FALSE)
  z <- occ$tags[[1]]
  o <- .occ_ops(fit)
  Gx <- function(k) as.matrix(o$dd$sub(list("1" = k))$gen$Q(0, 1))
  G0 <- as.matrix(o$dd$sub(list())$gen$Q(0, 1))
  op <- function(G, h) o$op(G, h)
  ## bin with detector k: no detection by the other one, minus by both
  Bk <- function(k) op(Gx(k), 0.5) - op(G0, 0.5)
  a1 <- o$a0 %*% op(o$G, 0.5)
  a3 <- a1 %*% Bk(1) %*% op(o$G, 0.5)
  b4 <- op(o$G, 1) %*% o$term
  b2 <- op(o$G, 0.5) %*% (Bk(2) %*% b4)
  inner <- function(a, b, k, h1, h2) {
    as.numeric(a %*% op(Gx(k), h1)) * as.numeric(op(Gx(k), h2) %*% b) -
      as.numeric(a %*% op(G0, h1)) * as.numeric(op(G0, h2) %*% b)
  }
  sm <- function(t) {
    v <- if (t < 0.5) {
      as.numeric(o$a0 %*% op(o$G, t)) * as.numeric(op(o$G, 0.5 - t) %*% (Bk(1) %*% b2))
    } else if (t < 1) {
      inner(a1, b2, 1, t - 0.5, 1 - t)
    } else if (t < 1.5) {
      as.numeric(a1 %*% Bk(1) %*% op(o$G, t - 1)) *
        as.numeric(op(o$G, 1.5 - t) %*% (Bk(2) %*% b4))
    } else if (t < 2) {
      inner(a3, b4, 2, t - 1.5, 2 - t)
    } else {
      as.numeric(a3 %*% Bk(2) %*% op(o$G, t - 2)) * as.numeric(op(o$G, 3 - t) %*% o$term)
    }
    v[1:9] / sum(v)
  }
  for (k in seq_along(z$times)) {
    expect_equal(z$prob[, k], sm(z$times[k]), tolerance = 1e-10)
  }
})


test_that("tag_occupancy() needs a CTMC fit", {
  fit <- .occ_fit()
  fit$conf$engine <- "kf"
  expect_error(tag_occupancy(fit, verbose = FALSE), "CTMC")
})


test_that("tag_occupancy() gives the mark-recapture bridge", {
  skip_on_cran()

  ## without the effort module the distribution between release and recapture
  ## is the bridge of the movement model: all mass in the release cell at the
  ## release, in the recapture cell at the recapture, and no time lost to death
  grid <- create_grid(xrange = c(0, 4), yrange = c(0, 4), cellsize = c(1, 1))
  cov <- prep_cov(matrix(1:16 + 0, 4, 4), x_centers = 0:3 + 0.5,
                  y_centers = 0:3 + 0.5, times = 0, verbose = FALSE)
  tg <- data.frame(t = c(0, 2, 0, 1.5, 0, 3),
                   x = c(0.5, 3.5, 0.5, 2.5, 1.5, 3.5),
                   y = c(0.5, 0.5, 0.5, 3.5, 1.5, 2.5),
                   id = rep(c("A", "B", "C"), each = 2))
  tags <- prep_tags(tg, tag_type = "c",
                    names = c(t = "t", x = "x", y = "y", id = "id"), verbose = FALSE)
  dat <- setup_data(grid = grid, fields = cov, tags = tags, trange = c(0, 3),
                    verbose = FALSE)
  conf <- default_conf(dat, verbose = FALSE)
  conf$engine <- "ctmc"
  conf$taxis <- character(0)
  fit <- suppressWarnings(admove(dat, conf, do_sdreport = FALSE,
                                 do_predictions = FALSE, verbose = FALSE))

  z <- tag_occupancy(fit, i = "A", times = c(0, 1, 2), verbose = FALSE)$tags[[1]]
  expect_equal(unname(colSums(z$prob)), c(1, 1, 1), tolerance = 1e-10)
  ic <- fit$dat$tags$ic[fit$dat$tags$id == "A"]
  expect_equal(unname(z$prob[ic[1], 1]), 1, tolerance = 1e-10)
  expect_equal(unname(z$prob[ic[2], 3]), 1, tolerance = 1e-10)
  expect_equal(sum(z$occupancy), z$t_stop - z$t0, tolerance = 1e-8)
})
