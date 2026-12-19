## Detection (non-lethal) effort: prep_effort(kind = "detection"),
## prep_detectors(), the CTMC likelihood of monitored mark-resight tags and the
## simulator. With D = exp(-30) a tag stays in its release cell, so the
## likelihood has a closed form.

.det_grid <- function() {
  create_grid(xrange = c(0, 3), yrange = c(0, 3), cellsize = c(1, 1), verbose = FALSE)
}

.det_cov <- function() {
  prep_cov(matrix(1:9 + 0, 3, 3), x_centers = c(0.5, 1.5, 2.5),
           y_centers = c(0.5, 1.5, 2.5), times = 0, verbose = FALSE)
}

.det_uniform <- function(value = 1) {
  arr <- array(value, c(3, 3, 1), dimnames = list(c(0.5, 1.5, 2.5), c(0.5, 1.5, 2.5), 0))
  prep_effort(list(rx = arr), kind = "detection", verbose = FALSE)
}

## one mark-resight tag released in cell (1.5, 1.5) and detected there
.det_tags <- function(t_det = c(0.4, 1, 1.7), detector = NULL, tag_type = "s",
                      t_end = NULL) {
  n <- length(t_det)
  tg <- data.frame(t = c(0, t_det), x = 1.5, y = 1.5, id = "A",
                   effort_type = c(NA, rep("rx", n)))
  if (!is.null(detector)) tg$detector <- c(NA, detector)
  if (!is.null(t_end)) tg$t_end <- t_end
  prep_tags(tg, tag_type = tag_type,
            names = c(t = "t", x = "x", y = "y", id = "id"), verbose = FALSE)
}

.det_data <- function(effort, tags = .det_tags()) {
  setup_data(grid = .det_grid(), fields = .det_cov(), tags = tags, effort = effort,
             trange = c(0, 3), knots_tax = matrix(c(1, 5, 9), ncol = 1),
             knots_dif = matrix(5, ncol = 1), verbose = FALSE)
}

.det_nll <- function(dat, q = 2, M = 0.2, lam = 0.1, tau = 0.1, h = 0.05,
                     conditioning = "release", engine = "ctmc") {
  conf <- default_conf(dat, verbose = FALSE)
  conf$engine <- engine
  conf$ctmc_method <- "expm"
  conf$taxis <- character(0)
  conf$conditioning <- conditioning
  par <- default_par(dat, conf, verbose = FALSE)
  par$beta[] <- -30
  par$logQ[] <- log(q)
  par$logM <- log(M)
  par <- set_tag_rates(par, tagging_mortality = tau, tag_loss_init = h,
                       tag_loss_rate = lam, verbose = FALSE)
  map <- default_map(dat, conf, par)
  fit <- suppressMessages(admove(dat, conf, par, map, run = FALSE, verbose = FALSE))
  fit$obj$fn(fit$obj$par)
}


test_that("prep_effort stores the kind and combines effort objects", {

  arr <- array(1, c(3, 3, 1), dimnames = list(c(0.5, 1.5, 2.5), c(0.5, 1.5, 2.5), 0))
  expect_equal(unname(attr(prep_effort(list(a = arr), verbose = FALSE), "kind")),
               "capture")
  expect_error(prep_effort(list(a = arr), kind = "lethal", verbose = FALSE), "kind")

  rec <- data.frame(id = "r1", x = 1.5, y = 1.5, t_on = 0, t_off = NA)
  det <- prep_detectors(rec, .det_grid(), d50 = 1, effort_type = "rx", verbose = FALSE)
  both <- prep_effort(list(fleet = arr, det), verbose = FALSE)
  expect_equal(names(both), c("fleet", "rx"))
  expect_equal(unname(attr(both, "kind")), c("capture", "detection"))
  expect_null(attr(both, "detectors")$fleet)
  expect_equal(attr(both, "detectors")$rx$table$id, "r1")

  sim <- withr::with_seed(1, sim_effort(.det_grid(), n_types = 2, kind = "detection"))
  expect_equal(unname(attr(sim, "kind")), c("detection", "detection"))
  expect_output(print(sim), "(detection)", fixed = TRUE)

  dat <- .det_data(both, tags = NULL)
  expect_equal(dat$effort_kind, c("capture", "detection"))
  expect_null(dat$effort_det[[1]])
  expect_equal(dat$effort_det[[2]]$kernel$d50, 1)
})


test_that("prep_detectors sums the kernels of the deployed detectors", {

  grid <- .det_grid()
  rec <- data.frame(id = c("r1", "r2"), x = c(0.5, 2.5), y = c(0.5, 2.5),
                    t_on = c(0, 1), t_off = c(2, NA))
  det <- prep_detectors(rec, grid, p0 = 0.9, d50 = 1, slope = 0.3, subcell = 1, verbose = FALSE)
  f <- det$detectors
  expect_equal(as.numeric(dimnames(f)[[3]]), c(0, 1, 2))
  k <- function(d) 0.9 / (1 + exp((d - 1) / 0.3))
  ## centre cell, both deployed in the slice starting at 1
  d <- sqrt(2)
  expect_equal(f["1.5", "1.5", "1"], 2 * k(d))
  expect_equal(f["1.5", "1.5", "0"], k(d))
  ## r1 retrieved at 2
  expect_equal(f["0.5", "0.5", "2"], k(sqrt(8)))

  expect_error(prep_detectors(rec[c(1, 1), ], grid, d50 = 1), "overlap")
  expect_error(prep_detectors(rec, grid), "d50")
})


## probability of no detection over a time L, alive at its start: the animal
## is detected at rate q until it dies or loses the tag (rate M + lam)
.det_trail <- function(q, M, lam, L) {
  Z <- q + M + lam
  1 - q / Z * (1 - exp(-Z * L))
}

test_that("CTMC detections and non-detections have the closed form (uniform effort)", {

  t_det <- c(0.4, 1, 1.7)
  dat <- .det_data(.det_uniform())
  q <- 2; M <- 0.2; lam <- 0.1; tau <- 0.1; h <- 0.05
  log_init <- log(1 - tau) + log(1 - h)
  T <- max(t_det)
  ## monitored until the end of the study (trange[2] = 3)
  ll_fun <- function(q) {
    log_init - (q + M + lam) * T + length(t_det) * log(q) +
      log(.det_trail(q, M, lam, 3 - T))
  }
  expect_equal(.det_nll(dat, q, M, lam, tau, h), -ll_fun(q), tolerance = 1e-8)
  expect_equal(.det_nll(dat, 0.5, M, lam, tau, h), -ll_fun(0.5), tolerance = 1e-8)

  ## recapture conditioning without other hazards: the non-detections (until
  ## the end of monitoring) and the detections remain, the release terms cancel
  expect_equal(.det_nll(dat, q, M = 1e-12, lam = 1e-12, conditioning = "recapture"),
               -(-q * 3 + length(t_det) * log(q)), tolerance = 1e-8)

  ## t_end of the tag ends the monitoring earlier
  dat2 <- .det_data(.det_uniform(), tags = .det_tags(t_end = 2.2))
  expect_equal(.det_nll(dat2, q, M, lam, tau, h),
               -(log_init - (q + M + lam) * T + length(t_det) * log(q) +
                   log(.det_trail(q, M, lam, 2.2 - T))), tolerance = 1e-8)
})


test_that("a tag that was never detected enters with its non-detection", {

  tg <- data.frame(t = c(0, 0.4, 0), x = 1.5, y = 1.5, id = c("A", "A", "B"),
                   effort_type = c(NA, "rx", NA))
  tags <- prep_tags(tg, tag_type = "s",
                    names = c(t = "t", x = "x", y = "y", id = "id"), verbose = FALSE)
  dat <- .det_data(.det_uniform(), tags = tags)
  q <- 2; M <- 0.2; lam <- 0.1; tau <- 0.1; h <- 0.05
  S0 <- (1 - tau) * (1 - h)
  ll_A <- log(S0) - (q + M + lam) * 0.4 + log(q) + log(.det_trail(q, M, lam, 2.6))
  ## dead or tagless from the start is never detected either
  ll_B <- log(1 - S0 * (1 - .det_trail(q, M, lam, 3)))
  expect_equal(.det_nll(dat, q, M, lam, tau, h), -(ll_A + ll_B), tolerance = 1e-8)

  ## the KF has no non-detections: tag B is removed with a note
  conf <- default_conf(dat, verbose = FALSE)
  conf$engine <- "kf"
  expect_message(.prep_effort_model(dat, conf), "remote tags without")
})


test_that("a detection by a detector is weighted by its own kernel", {

  grid <- .det_grid()
  rec <- data.frame(id = c("r1", "r2"), x = c(1.5, 2.5), y = c(1.5, 2.5),
                    t_on = 0, t_off = NA)
  det <- prep_detectors(rec, grid, subcell = 1, d50 = 1, slope = 0.3, effort_type = "rx",
                        verbose = FALSE)
  t_det <- c(0.5, 1.2)
  dat <- .det_data(det, tags = .det_tags(t_det, detector = c("r1", "r2")))

  k <- function(d) 1 / (1 + exp((d - 1) / 0.3))
  k1 <- k(0)
  k2 <- k(sqrt(2))
  q <- 2; M <- 0.2; lam <- 0.1; tau <- 0.1; h <- 0.05
  qk <- q * (k1 + k2)
  ll <- log(1 - tau) + log(1 - h) - (qk + M + lam) * max(t_det) +
    2 * log(q) + log(k1) + log(k2) + log(.det_trail(qk, M, lam, 3 - max(t_det)))
  expect_equal(.det_nll(dat, q, M, lam, tau, h), -ll, tolerance = 1e-8)

  ## a detector that was not deployed: the row is removed with a note
  rec2 <- rec
  rec2$t_on <- c(0, 1)
  det2 <- prep_detectors(rec2, grid, subcell = 1, d50 = 1, slope = 0.3, effort_type = "rx",
                         verbose = FALSE)
  dat2 <- .det_data(det2, tags = .det_tags(c(0.5, 0.8), detector = c("r1", "r2")))
  conf <- default_conf(dat2, verbose = FALSE)
  conf$engine <- "ctmc"
  expect_message(.prep_effort_model(dat2, conf), "not deployed")

  ## the detector link must be linear
  conf$effort_link <- "power"
  expect_error(check_conf(conf, dat2), "linear")
})


test_that("capture tags are unaffected by detection effort", {

  arr <- array(c(1, 2, 5, 0.5, 1, 3, 2, 1, 0.2), c(3, 3, 1),
               dimnames = list(c(0.5, 1.5, 2.5), c(0.5, 1.5, 2.5), 0))
  cap <- prep_effort(list(fleet = arr), verbose = FALSE)
  both <- prep_effort(list(fleet = arr, rx = .det_uniform()$rx),
                      kind = c("capture", "detection"), verbose = FALSE)
  tg <- data.frame(t = c(0, 1, 0), x = c(1.5, 1.5, 0.5), y = 1.5,
                   id = c("A", "A", "B"), effort_type = c(NA, "fleet", NA))
  tags <- prep_tags(tg, tag_type = "c",
                    names = c(t = "t", x = "x", y = "y", id = "id"), verbose = FALSE)
  for (engine in c("kf", "ctmc")) {
    expect_equal(.det_nll(.det_data(both, tags), engine = engine),
                 .det_nll(.det_data(cap, tags), engine = engine), tolerance = 1e-10,
                 label = engine)
  }

  ## detection rows belong to mark-resight tags only
  conf <- default_conf(.det_data(both, .det_tags(tag_type = "d")), verbose = FALSE)
  expect_error(.prep_effort_model(.det_data(both, .det_tags(tag_type = "d")), conf),
               "mark-resight")
})


test_that("the KF uses detections as positions and says so", {

  dat <- .det_data(.det_uniform())
  conf <- default_conf(dat, verbose = FALSE)
  conf$engine <- "kf"
  conf$taxis <- character(0)
  suppressMessages(expect_message(
    suppressWarnings(admove(dat, conf, run = FALSE, verbose = TRUE)),
    "positions only"))
  expect_true(is.finite(.det_nll(dat, engine = "kf")))
})


test_that("the simulator records detections of mark-resight tags", {

  grid <- create_grid(xrange = c(0, 6), yrange = c(0, 6), cellsize = 1, verbose = FALSE)
  rec <- data.frame(id = c("r1", "r2"), x = c(1.5, 4.5), y = c(1.5, 4.5),
                    t_on = 0, t_off = NA)
  det <- prep_detectors(rec, grid, d50 = 2, verbose = FALSE)
  cov <- sim_cov(grid, nt = 1, verbose = FALSE)
  dat0 <- setup_data(grid = grid, fields = cov, effort = det, trange = c(0, 2),
                     verbose = FALSE)
  conf0 <- default_conf(dat0, verbose = FALSE)
  conf0$taxis <- character(0)
  par <- default_sim_par(dat = dat0, conf = conf0)
  par$logQ[] <- log(5)
  sim <- withr::with_seed(1, suppressMessages(suppressWarnings(
    sim_data(fields = cov, grid = grid, effort = det, par = par, conf = conf0,
             n_ctags = 0, n_dtags = 0, n_stags = 10, use_stags = TRUE,
             use_ctags = FALSE, use_dtags = FALSE, trange = c(0, 2),
             verbose = FALSE))))
  tg <- as.data.frame(sim$dat$tags)
  d <- tg[!is.na(tg$effort_type), ]
  expect_gt(nrow(d), 0)
  expect_true(all(d$effort_type == "detectors"))
  expect_true(all(d$detector %in% c("r1", "r2")))
  ## detection rows sit at their detector
  expect_equal(d$x, rec$x[match(d$detector, rec$id)])
  ## times increase within a tag
  expect_true(all(tapply(tg$t, tg$id, function(z) all(diff(z) >= 0))))
})


test_that("binned detections have the closed form (inclusion-exclusion)", {

  grid <- .det_grid()
  rec <- data.frame(id = c("r1", "r2"), x = c(1.5, 2.5), y = c(1.5, 2.5),
                    t_on = 0, t_off = NA)
  det <- prep_detectors(rec, grid, subcell = 1, d50 = 1, slope = 0.3, effort_type = "rx",
                        verbose = FALSE)
  ## bins of 0.5: r1 twice in [0, 0.5) (one bin, merged), nothing in [0.5, 1),
  ## r1 and r2 in [1, 1.5), then nothing until the end of the study (3)
  tags <- .det_tags(c(0.1, 0.3, 1.2, 1.4), detector = c("r1", "r1", "r1", "r2"))
  dat <- .det_data(det, tags = tags)

  nll_bin <- function(q, M, lam, cond = "release") {
    conf <- default_conf(dat, verbose = FALSE)
    conf$engine <- "ctmc"
    conf$ctmc_method <- "expm"
    conf$taxis <- character(0)
    conf$conditioning <- cond
    conf$detection_bin <- 0.5
    par <- default_par(dat, conf, verbose = FALSE)
    par$beta[] <- -30
    par$logQ[] <- log(q)
    par$logM <- log(M)
    par <- set_tag_rates(par, tagging_mortality = 0.1, tag_loss_init = 0.05,
                         tag_loss_rate = lam, verbose = FALSE)
    map <- default_map(dat, conf, par)
    fit <- suppressMessages(admove(dat, conf, par, map, run = FALSE, verbose = FALSE))
    fit$obj$fn(fit$obj$par)
  }

  k <- function(d) 1 / (1 + exp((d - 1) / 0.3))
  q <- 2; M <- 0.2; lam <- 0.1; h <- 0.5
  a <- q * k(0)
  b <- q * k(sqrt(2))
  mu <- M + lam
  ## dies at u within the last bin after >= 1 detection by both
  dead <- sum(vapply(list(c(0, 1), c(a, -1), c(b, -1), c(a + b, 1)), function(z) {
    z[2] * mu / (mu + z[1]) * (1 - exp(-(mu + z[1]) * h))
  }, numeric(1)))
  ## bins [0, 0.5) and [0.5, 1), then [1, 1.5) and no detection until 3
  ll <- log(0.9 * 0.95) +
    log(exp(-mu * h) * exp(-b * h) * (1 - exp(-a * h))) +
    -(a + b + mu) * h +
    log(exp(-mu * h) * (1 - exp(-a * h)) * (1 - exp(-b * h)) *
          .det_trail(a + b, M, lam, 1.5) + dead)
  expect_equal(nll_bin(q, M, lam), -ll, tolerance = 1e-8)

  ## recapture conditioning without other hazards
  llr <- -b * h + log(1 - exp(-a * h)) - (a + b) * h +
    log(1 - exp(-a * h)) + log(1 - exp(-b * h)) - (a + b) * 1.5
  expect_equal(nll_bin(q, 1e-12, 1e-12, "recapture"), -llr, tolerance = 1e-8)

  ## the duplicate detection of r1 is merged, with a note
  conf <- default_conf(dat, verbose = FALSE)
  conf$engine <- "ctmc"
  conf$detection_bin <- 0.5
  suppressMessages(expect_message(.prep_effort_model(dat, conf), "merged"))

  ## binned detections need detectors
  dat_f <- .det_data(.det_uniform())
  conf <- default_conf(dat_f, verbose = FALSE)
  conf$engine <- "ctmc"
  conf$detection_bin <- 1
  expect_error(check_conf(conf, dat_f), "detectors")
})


test_that("binned detections: final position, do_update, switched-off rows, floor", {

  grid <- .det_grid()
  rec <- data.frame(id = c("r1", "r2"), x = c(1.5, 2.5), y = c(1.5, 2.5),
                    t_on = 0, t_off = NA)
  det <- prep_detectors(rec, grid, subcell = 1, d50 = 1, slope = 0.3, effort_type = "rx",
                        verbose = FALSE)
  setup <- function(dat, beta = -30, q = 2, upd = TRUE, bin = 0.5) {
    conf <- default_conf(dat, verbose = FALSE)
    conf$engine <- "ctmc"
    conf$ctmc_method <- "expm"
    conf$taxis <- character(0)
    conf$detection_bin <- bin
    conf$do_update[2] <- upd
    par <- default_par(dat, conf, verbose = FALSE)
    par$beta[] <- beta
    par$logQ[] <- log(q)
    par$logM <- log(0.2)
    par <- set_tag_rates(par, tagging_mortality = 0.1, tag_loss_init = 0.05,
                         tag_loss_rate = 0.1, verbose = FALSE)
    map <- default_map(dat, conf, par)
    fit <- suppressMessages(admove(dat, conf, par, map, run = FALSE, verbose = FALSE))
    fit$obj$fn(fit$obj$par)
  }

  ## a position without effort after the detections, still monitored until
  ## t_end: no detection over (1, 2]
  tg <- data.frame(t = c(0, 0.2, 1), x = 1.5, y = 1.5, id = "A",
                   effort_type = c(NA, "rx", NA), detector = c(NA, "r1", NA), t_end = 2)
  tags <- prep_tags(tg, tag_type = "s", names = c(t = "t", x = "x", y = "y", id = "id"),
                    verbose = FALSE)
  k <- function(d) 1 / (1 + exp((d - 1) / 0.3))
  a <- 2 * k(0)
  b <- 2 * k(sqrt(2))
  mu <- 0.3
  h <- 0.5
  ll <- log(0.9 * 0.95) + log(exp(-(mu + b) * h) * (1 - exp(-a * h))) -
    (a + b + mu) * h + log(.det_trail(a + b, 0.2, 0.1, 1))
  expect_equal(setup(.det_data(det, tags = tags)), -ll, tolerance = 1e-8)

  ## with movement, do_update = FALSE leaves the state unconditioned on the
  ## bins' detections
  dat <- .det_data(det, tags = .det_tags(c(0.2, 1.2, 1.4, 2.2),
                                         detector = c("r1", "r2", "r1", "r2")))
  expect_false(isTRUE(all.equal(setup(dat, beta = 0), setup(dat, beta = 0, upd = FALSE))))

  ## a detection that is nearly impossible stays finite (floored, not NaN)
  expect_true(is.finite(setup(dat, beta = 0, q = 1e-9)))

  ## every detection row switched off: never detected, as in the timed pass
  dat <- .det_data(det, tags = .det_tags(c(0.2, 1.2), detector = c("r1", "r2"), t_end = 2))
  dat$tags$use[dat$tags$effort_type %in% "rx"] <- 0
  expect_equal(setup(dat), setup(dat, bin = NULL))

  ## the floor is log() well above eps and finite at and below zero
  expect_equal(.log_floor_ad(0.3, 1e-10), log(0.3))
  expect_true(all(is.finite(.log_floor_ad(c(0, -1e-12), 1e-10))))

  ## an ambiguous final position: the mixture over its candidates (the fish
  ## stays in (1.5, 1.5), so only the candidate there counts, with prob 0.6)
  nm <- c(t = "t", x = "x", y = "y", id = "id", prob = "prob", event = "event")
  tg$prob <- c(1, 1, 0.6)
  tg$event <- 1:3
  tg2 <- rbind(tg, data.frame(t = 1, x = 0.5, y = 0.5, id = "A", effort_type = NA,
                              detector = NA, t_end = 2, prob = 0.4, event = 3))
  amb <- prep_tags(tg2, tag_type = "s", names = nm, verbose = FALSE)
  expect_equal(setup(.det_data(det, tags = amb)), -ll - log(0.6), tolerance = 1e-8)

  ## ignored, with a warning, by the KF and without effort
  conf <- default_conf(dat, verbose = FALSE)
  conf$detection_bin <- 1
  expect_warning(check_conf(conf, dat), "KF")
  conf$use_effort <- FALSE
  expect_warning(check_conf(conf, dat), "without effort")
})


test_that("binned detections: cost warning and the default bound on logQ", {

  ## 2^|S| propagations and the distinct subsets as generators
  cost <- .det_bin_cost(list(A = c("1:1", "1:2"), B = c("1:1", "1:3")), verbose = FALSE)
  expect_equal(cost, list(max_det = 2L, n_gen = 5L))
  expect_warning(.det_bin_cost(list(A = paste0("1:", 1:9)), verbose = FALSE),
                 "9 detectors in one bin")

  ## q max(K) w <= 20 for detection types, capture types untouched
  up <- .det_bin_upper_logQ(list(logQ = c(Inf, Inf)),
                            list(det_bin = 0.5, det_K = list(NULL, matrix(c(0, 0.8)))))
  expect_equal(up$logQ, c(Inf, log(20 / 0.4)))
  expect_equal(.det_bin_upper_logQ(list(logQ = Inf), list(det_K = list(matrix(1))))$logQ, Inf)

  ## in admove(): a start above the bound is moved inside, 'upper' replaces it
  grid <- .det_grid()
  rec <- data.frame(id = c("r1", "r2"), x = c(1.5, 2.5), y = c(1.5, 2.5),
                    t_on = 0, t_off = NA)
  det <- prep_detectors(rec, grid, subcell = 1, d50 = 1, slope = 0.3, effort_type = "rx",
                        verbose = FALSE)
  tt <- seq(0.1, 2.9, by = 0.5)
  dat <- .det_data(det, tags = .det_tags(tt, detector = rep("r1", length(tt))))
  conf <- default_conf(dat, verbose = FALSE)
  conf$engine <- "ctmc"
  conf$ctmc_method <- "expm"
  conf$taxis <- character(0)
  conf$detection_bin <- 0.5
  par <- default_par(dat, conf, verbose = FALSE)
  par$beta[] <- -30
  par$logQ[] <- 10
  par$logM <- log(0.2)
  par <- set_tag_rates(par, tagging_mortality = 0.1, tag_loss_init = 0.05,
                       tag_loss_rate = 0.1, verbose = FALSE)
  map <- default_map(dat, conf, par)
  fit <- suppressWarnings(suppressMessages(
    admove(dat, conf, par, map, verbose = FALSE, do_sdreport = FALSE)))
  expect_equal(fit$opt$convergence, 0)
  expect_lt(fit$pl$logQ, log(20 / (0.5 * 1 / (1 + exp(-1 / 0.3)))))
  fit <- suppressWarnings(suppressMessages(
    admove(dat, conf, par, map, verbose = FALSE, do_sdreport = FALSE,
           upper = list(logQ = 0))))
  expect_equal(fit$at_bound, "logQ1")
})


test_that("bin_detections keeps the first detection per detector and bin", {
  tg <- data.frame(id = c("A", "A", "A", "A", "A", "B", "B"),
                   t = c(0, 0.7, 0.2, 1.1, 0.3, 0, 0.5),
                   detector = c(NA, "r1", "r1", "r1", "r2", NA, "r1"))
  out <- bin_detections(tg)
  expect_equal(out$t, c(0, 0.2, 1.1, 0.3, 0, 0.5))
  expect_equal(nrow(bin_detections(tg, width = 0.5)), 7)
  expect_equal(nrow(bin_detections(tg, width = 2)), 5)

  ## per deployment: r1 redeployed at 3.5 keeps one detection in each
  tg <- data.frame(id = "A", t = c(0, 3.2, 3.8), detector = c(NA, "r1", "r1"))
  rec <- data.frame(id = "r1", x = 1.5, y = 1.5, t_on = c(0, 3.5), t_off = c(3.5, NA))
  expect_equal(nrow(bin_detections(tg)), 2)
  expect_equal(nrow(bin_detections(tg, detectors = rec)), 3)
  det <- prep_detectors(rec, .det_grid(), d50 = 1, slope = 0.3, verbose = FALSE)
  expect_equal(nrow(bin_detections(tg, detectors = det)), 3)
})


## van Dam-Bates et al. (submitted): the CTMC needs the detection rate of an
## animal anywhere in the cell, and narrow receiver ranges are far from their
## centre value
test_that("prep_detectors averages the kernel over the cells", {

  grid <- .det_grid()
  rec <- data.frame(id = "r1", x = 1.5, y = 1.5, t_on = 0, t_off = NA)
  ## wide kernel: the average is close to, but below, the centre value
  det1 <- prep_detectors(rec, grid, d50 = 1, slope = 0.3, subcell = 1, verbose = FALSE)
  det25 <- prep_detectors(rec, grid, d50 = 1, slope = 0.3, subcell = 25,
                          effort_type = "rx", verbose = FALSE)
  det101 <- prep_detectors(rec, grid, d50 = 1, slope = 0.3, subcell = 101, verbose = FALSE)
  f1 <- det1$detectors[, , 1]
  f25 <- det25$rx[, , 1]
  f101 <- det101$detectors[, , 1]
  expect_lt(f25["1.5", "1.5"], f1["1.5", "1.5"])
  expect_equal(f25, f101, tolerance = 1e-3)

  ## narrow kernel (range << cell): the average is about the area within
  ## range, the centre value is p0
  detn <- prep_detectors(rec, grid, d50 = 0.2, slope = 0.01, verbose = FALSE)
  expect_equal(attr(detn, "detectors")$detectors$kernel$subcell, 25L)
  expect_equal(detn$detectors["1.5", "1.5", 1], pi * 0.2^2, tolerance = 0.05)
  expect_equal(prep_detectors(rec, grid, d50 = 0.2, slope = 0.01, subcell = 1,
                              verbose = FALSE)$detectors["1.5", "1.5", 1], 1,
               tolerance = 1e-6)

  ## the per-deployment kernels of the likelihood are the same averages
  dat <- .det_data(det25, tags = .det_tags(c(0.5, 1), detector = c("r1", "r1")))
  conf <- default_conf(dat, verbose = FALSE)
  conf$engine <- "ctmc"
  prep <- .prep_effort_model(dat, conf, verbose = FALSE)
  tmb <- .nll_data_effort(.nll_data(dat, conf), prep, conf)
  expect_equal(as.numeric(tmb$det_K[[1]][, 1]), as.numeric(f25))

  ## the CTMC simulator (animal at a cell centre) uses the same average, the
  ## KF simulator the kernel at its position
  par <- suppressMessages(default_par(dat, conf, verbose = FALSE))
  xy <- cbind(c(1.5, 2.5), c(1.5, 1.5))
  r_cell <- .sim_hazard(dat, conf, par, cells = TRUE)$D_fun(xy[1, , drop = FALSE], 0)[[1]]
  r_pt <- .sim_hazard(dat, conf, par)$D_fun(xy[1, , drop = FALSE], 0)[[1]]
  expect_equal(r_cell / r_pt, f25["1.5", "1.5"] / f1["1.5", "1.5"])
  r_cell2 <- .sim_hazard(dat, conf, par, cells = TRUE)$D_fun(xy[2, , drop = FALSE], 0)[[1]]
  expect_equal(r_cell2 / r_cell, f25["2.5", "1.5"] / f25["1.5", "1.5"])
})


## van Dam-Bates et al. (submitted) fix the cue rate and estimate the
## per-cue detection probability: q = ping rate x p
test_that("a ping rate replaces q by the per-ping detection probability", {

  grid <- .det_grid()
  rec <- data.frame(id = c("r1", "r2"), x = c(1.5, 2.5), y = c(1.5, 2.5),
                    t_on = 0, t_off = NA)
  det <- prep_detectors(rec, grid, d50 = 1, slope = 0.3, effort_type = "rx",
                        subcell = 1, ping_rate = 10, p0 = 0.3, verbose = FALSE)
  expect_equal(attr(det, "detectors")$rx$kernel$p0, 1)
  t_det <- c(0.5, 1.2)
  dat <- .det_data(det, tags = .det_tags(t_det, detector = c("r1", "r2")))
  expect_equal(dat$effort_ping, 10)

  conf <- default_conf(dat, verbose = FALSE)
  conf$engine <- "ctmc"
  conf$ctmc_method <- "expm"
  conf$taxis <- character(0)
  par <- default_par(dat, conf, verbose = FALSE)
  expect_equal(par$logitDetP, stats::qlogis(0.3))
  map <- default_map(dat, conf, par)
  expect_true(all(is.na(map$logQ)))
  expect_equal(levels(map$logitDetP), "1")

  ## the closed form of the detector test with q = 10 * 0.2 = 2
  q <- 2; M <- 0.2; lam <- 0.1; tau <- 0.1; h <- 0.05
  par$beta[] <- -30
  par$logitDetP <- stats::qlogis(0.2)
  par$logQ[] <- log(1000)  ## not used
  par$logM <- log(M)
  par <- set_tag_rates(par, tagging_mortality = tau, tag_loss_init = h,
                       tag_loss_rate = lam, verbose = FALSE)
  fit <- suppressMessages(admove(dat, conf, par, map, run = FALSE, verbose = FALSE))
  k <- function(d) 1 / (1 + exp((d - 1) / 0.3))
  k1 <- k(0)
  k2 <- k(sqrt(2))
  qk <- q * (k1 + k2)
  ll <- log(1 - tau) + log(1 - h) - (qk + M + lam) * max(t_det) +
    2 * log(q) + log(k1) + log(k2) + log(.det_trail(qk, M, lam, 3 - max(t_det)))
  expect_equal(fit$obj$fn(fit$obj$par), -ll, tolerance = 1e-8)
  expect_equal(fit$obj$report()$q, 2)

  ## the simulator uses the same rate
  hz <- .sim_hazard(dat, conf, par)
  expect_equal(hz$D_fun(cbind(1.5, 1.5), 0)[[1]][1], q * k1)
})
