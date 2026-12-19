## Effort module: capture, mortality, tag loss and reporting

## A 3 x 3 grid with a constant covariate, uniform effort and (effectively) no
## movement, so that every likelihood term has a closed form.
.eff_toy <- function(tags_df, effort_val = 1, n_types = 1, trange = c(0, 2),
                     tag_type = "c", times = 0) {
  grid <- create_grid(xrange = c(0, 3), yrange = c(0, 3), cellsize = c(1, 1))
  cov <- prep_cov(matrix(1:9 + 0, 3, 3), x_centers = c(0.5, 1.5, 2.5),
                  y_centers = c(0.5, 1.5, 2.5), times = 0, verbose = FALSE)
  arr <- array(effort_val, c(3, 3, length(times)),
               dimnames = list(c(0.5, 1.5, 2.5), c(0.5, 1.5, 2.5), times))
  eff <- prep_effort(stats::setNames(rep(list(arr), n_types),
                                     paste0("fleet", seq_len(n_types))),
                     verbose = FALSE)
  tags <- prep_tags(tags_df, tag_type = tag_type,
                    names = c(t = "t", x = "x", y = "y", id = "id"), verbose = FALSE)
  ## the tags sit in one cell, so the default knots (at the covariate values of
  ## the tags) would coincide
  setup_data(grid = grid, fields = cov, tags = tags, effort = eff, trange = trange,
             knots_tax = matrix(c(1, 5, 9), ncol = 1),
             knots_dif = matrix(5, ncol = 1), verbose = FALSE)
}

.eff_nll <- function(dat, engine = 1, ctmc_method = "expm", q = 0.5, M = 0.2,
                     lam = 0.1, rho = 0.8, tau = 0.1, h = 0.05,
                     conditioning = "release", link = "linear", logB = 0,
                     drift_scheme = "upwind") {
  conf <- default_conf(dat, verbose = FALSE)
  conf$engine <- engine
  conf$drift_scheme <- drift_scheme
  conf$ctmc_method <- ctmc_method
  conf$taxis <- character(0)
  conf$conditioning <- conditioning
  conf$effort_link <- rep(link, length(dat$effort))
  par <- default_par(dat, conf, verbose = FALSE)
  par$beta[] <- -30
  par$logQ[] <- log(q)
  par$logM <- log(M)
  par$logB[] <- logB
  par <- set_tag_rates(par, tagging_mortality = tau, tag_loss_init = h,
                       tag_loss_rate = lam, reporting = rho, verbose = FALSE)
  map <- default_map(dat, conf, par)
  suppressMessages(admove(dat, conf, par, map, run = FALSE, verbose = FALSE))
}

## log density of the exact KF location term with D = exp(-30) over time dt
.kf_point_mass <- function(dt) -log(2 * pi * 2 * exp(-30) * dt)


test_that("prep_effort builds named effort fields and validates values", {

  a <- array(c(NA, 1:7 + 0), c(2, 2, 2), dimnames = list(c(0, 1), c(0, 1), c(0, 0.5)))
  eff <- prep_effort(list(A = a, B = a), verbose = FALSE)

  expect_s3_class(eff, "admove_effort")
  expect_s3_class(eff, "admove_cov_list")
  expect_equal(names(eff), c("A", "B"))
  expect_equal(sum(is.na(eff$A)), 0)
  expect_equal(eff$A[1, 1, 1], 0)

  tot <- prep_effort(list(A = a), effort_is_total = TRUE, verbose = FALSE)
  expect_equal(tot$A[2, 1, 1], 1 / 0.5)

  neg <- a
  neg[2] <- -1
  expect_error(prep_effort(list(A = neg), verbose = FALSE), "Negative")

  df <- data.frame(lon = c(0, 1, 0), lat = c(0, 0, 1), month = c(0, 0, 1),
                   hours = c(2, 3, 4), fleet = c("X", "X", "Y"))
  eff_df <- prep_effort(df, names = c(x = "lon", y = "lat", t = "month",
                                      effort = "hours", effort_type = "fleet"),
                        verbose = FALSE)
  expect_equal(names(eff_df), c("X", "Y"))
  expect_equal(sum(eff_df$X), 5)
})


test_that("effort time slices start at their label and end after the last spacing", {

  te <- c(0, 1, 2)
  lim <- c(0, 3)
  expect_equal(.effort_index(c(-0.1, 0, 0.5, 1, 1.999, 2, 2.9, 3), te, lim),
               c(0L, 1L, 1L, 2L, 2L, 3L, 3L, 0L))
  ## a single slice applies to all times
  expect_equal(.effort_index(c(-5, 100), 0, c(-Inf, Inf)), c(1L, 1L))
})


test_that("the automatic KF step counts the effort slices", {

  tg <- data.frame(t = c(0, 0.6), x = 1.5, y = 1.5, id = "A",
                   effort_type = c(NA, "fleet1"))
  dat <- .eff_toy(tg, times = c(0, 0.25, 0.5, 0.75))
  ## the step is resolved at fit time (.resolve_min_dt()), not stored
  expect_null(dat$min_dt)
  conf <- default_conf(dat, verbose = FALSE)
  conf$engine <- "kf"
  expect_equal(as.numeric(.resolve_min_dt(dat, conf)), 0.25 / 8)
  ## without the effort module the static covariate gives no slice length
  conf_off <- conf
  conf_off$use_effort <- FALSE
  expect_equal(.min_slice_length(dat, effort = FALSE), Inf)
  expect_false(identical(attr(.resolve_min_dt(dat, conf_off), "how")$source,
                         "slice"))

  ## no multi-slice fields
  expect_equal(.min_slice_length(.eff_toy(tg), effort = TRUE), Inf)

  conf$min_dt <- 0.5
  suppressMessages(expect_message(
    suppressWarnings(admove(dat, conf, run = FALSE, verbose = TRUE)),
    "larger than the smallest time spacing"))
})


test_that("release-conditioned likelihood matches the closed form (KF and CTMC)", {

  tg <- data.frame(t = c(0, 1, 0), x = 1.5, y = 1.5, id = c("A", "A", "B"),
                   effort_type = c(NA, "fleet1", NA), t_end = c(NA, NA, 2))
  dat <- .eff_toy(tg)
  expect_equal(as.vector(table(dat$tags$id)), c(2L, 1L))

  q <- 0.5; M <- 0.2; lam <- 0.1; rho <- 0.8; tau <- 0.1; h <- 0.05
  Z <- q + M + lam
  l_rec <- log((1 - tau) * (1 - h)) - Z * 1 + log(rho * q)
  C <- (1 - tau) * (1 - h) * rho * q / Z * (1 - exp(-Z * 2))
  expected <- -(l_rec + log(1 - C))

  kf <- .eff_nll(dat, engine = 1)
  expect_equal(kf$obj$fn(kf$obj$par), expected - .kf_point_mass(1), tolerance = 1e-8)

  ctmc0 <- .eff_nll(dat, engine = 2, ctmc_method = "expm")
  expect_equal(ctmc0$obj$fn(ctmc0$obj$par), expected, tolerance = 1e-8)

  ctmc2 <- .eff_nll(dat, engine = 2, ctmc_method = "expav")
  expect_equal(ctmc2$obj$fn(ctmc2$obj$par), expected, tolerance = 1e-6)

  ## the Scharfetter-Gummel generator keeps the hazard states
  for (ds in c("central", "sg")) {
    ctmc_ds <- .eff_nll(dat, engine = 2, ctmc_method = "expm", drift_scheme = ds)
    expect_equal(ctmc_ds$obj$fn(ctmc_ds$obj$par), expected, tolerance = 1e-8)
  }

  expect_true(all(is.finite(ctmc0$obj$gr(ctmc0$obj$par))))
})


test_that("capture rates follow the effort slices (KF and CTMC)", {

  ## effort 1 on [0, 1) and 3 on [1, 2): the hazard changes within the tracks,
  ## so the lattice must break there and the CTMC generator cache must not
  ## reuse the first slice
  tg <- data.frame(t = c(0, 1.5, 0), x = 1.5, y = 1.5, id = c("A", "A", "B"),
                   effort_type = c(NA, "fleet1", NA), t_end = c(NA, NA, 2))
  arr <- array(rep(c(1, 3), each = 9), c(3, 3, 2),
               dimnames = list(c(0.5, 1.5, 2.5), c(0.5, 1.5, 2.5), c(0, 1)))
  grid <- create_grid(xrange = c(0, 3), yrange = c(0, 3), cellsize = c(1, 1))
  cov <- prep_cov(matrix(1:9 + 0, 3, 3), x_centers = c(0.5, 1.5, 2.5),
                  y_centers = c(0.5, 1.5, 2.5), times = 0, verbose = FALSE)
  tags <- prep_tags(tg, tag_type = "c",
                    names = c(t = "t", x = "x", y = "y", id = "id"), verbose = FALSE)
  dat <- setup_data(grid = grid, fields = cov, tags = tags,
                    effort = prep_effort(list(fleet1 = arr), verbose = FALSE),
                    trange = c(0, 2), knots_tax = matrix(c(1, 5, 9), ncol = 1),
                    knots_dif = matrix(5, ncol = 1), verbose = FALSE)

  q <- 0.5; M <- 0.2; lam <- 0.1; rho <- 0.8; tau <- 0.1; h <- 0.05
  init <- (1 - tau) * (1 - h)
  Z1 <- q * 1 + M + lam
  Z2 <- q * 3 + M + lam
  l_rec <- log(init) - Z1 - 0.5 * Z2 + log(rho * q * 3)
  C <- init * (rho * q / Z1 * (1 - exp(-Z1)) +
                 exp(-Z1) * rho * q * 3 / Z2 * (1 - exp(-Z2)))
  expected <- -(l_rec + log(1 - C))

  kf <- .eff_nll(dat, engine = 1)
  expect_equal(kf$obj$fn(kf$obj$par), expected - .kf_point_mass(1.5), tolerance = 1e-8)
  for (m in c("expm", "expav")) {
    f <- .eff_nll(dat, engine = 2, ctmc_method = m)
    expect_equal(f$obj$fn(f$obj$par), expected, tolerance = 1e-8)
  }
})


test_that("tag predictions work for fits with effort", {

  tg <- data.frame(t = c(0, 1, 0, 0, 0.5, 1), x = c(1.5, 1.5, 1.5, 0.5, 0.5, 1.5),
                   y = 1.5, id = c("A", "A", "B", "D", "D", "D"),
                   effort_type = c(NA, "fleet1", NA, NA, NA, "fleet1"),
                   t_end = c(NA, NA, 2, NA, NA, NA))
  ctags <- prep_tags(tg[tg$id != "D", ], tag_type = "c",
                     names = c(t = "t", x = "x", y = "y", id = "id"), verbose = FALSE)
  dtags <- prep_tags(tg[tg$id == "D", ], tag_type = "d",
                     names = c(t = "t", x = "x", y = "y", id = "id"), verbose = FALSE)
  grid <- create_grid(xrange = c(0, 3), yrange = c(0, 3), cellsize = c(1, 1))
  cov <- prep_cov(matrix(1:9 + 0, 3, 3), x_centers = c(0.5, 1.5, 2.5),
                  y_centers = c(0.5, 1.5, 2.5), times = 0, verbose = FALSE)
  arr <- array(1, c(3, 3, 1), dimnames = list(c(0.5, 1.5, 2.5), c(0.5, 1.5, 2.5), 0))
  dat <- setup_data(grid = grid, fields = cov, tags = list(ctags, dtags),
                    effort = prep_effort(list(fleet1 = arr), verbose = FALSE),
                    trange = c(0, 2), knots_tax = matrix(c(1, 5, 9), ncol = 1),
                    knots_dif = matrix(5, ncol = 1), verbose = FALSE)

  for (eng in c("kf", "ctmc")) {
    conf <- default_conf(dat, verbose = FALSE)
    conf$engine <- eng
    conf$taxis <- character(0)
    fit <- suppressWarnings(admove(dat, conf, do_sdreport = FALSE,
                                   do_predictions = FALSE, verbose = FALSE))
    ## the recovered tags are predicted; the one never recovered has nothing to
    ## compare against
    tp <- tag_predictions(fit, verbose = FALSE)
    expect_setequal(unique(tp$id), c("A", "D"))
    expect_true(all(is.finite(tp$pred_x)))
  }
})


test_that("tags released together share a group and add up", {

  both <- data.frame(t = c(0, 1, 0), x = 1.5, y = 1.5, id = c("A", "A", "B"),
                     effort_type = c(NA, "fleet1", NA), t_end = c(NA, NA, 2))
  only_a <- both[1:2, ]
  only_b <- both[3, ]

  for (eng in 1:2) {
    fb <- .eff_nll(.eff_toy(both), engine = eng)
    fa <- .eff_nll(.eff_toy(only_a), engine = eng)
    fo <- .eff_nll(.eff_toy(only_b), engine = eng)
    expect_length(fb$effort_groups, 1)
    expect_equal(fb$obj$fn(fb$obj$par),
                 fa$obj$fn(fa$obj$par) + fo$obj$fn(fo$obj$par), tolerance = 1e-8)
  }
})


test_that("a recovery without effort type counts as a capture by any type", {

  ## two fleets with effort 1 each and the same q are one fleet with effort 2
  tg <- data.frame(t = c(0, 1, 0), x = 1.5, y = 1.5, id = c("A", "A", "B"),
                   effort_type = NA, t_end = c(NA, NA, 2))
  tg1 <- tg
  tg1$effort_type[2] <- "fleet1"
  for (eng in 1:2) {
    for (cond in c("release", "recapture")) {
      f2 <- .eff_nll(.eff_toy(tg, n_types = 2), engine = eng, conditioning = cond)
      f1 <- .eff_nll(.eff_toy(tg1, effort_val = 2), engine = eng, conditioning = cond)
      expect_equal(as.vector(table(f2$dat$tags$id)), as.vector(table(f1$dat$tags$id)))
      expect_equal(f2$obj$fn(f2$obj$par), f1$obj$fn(f1$obj$par), tolerance = 1e-8)
    }
  }
})


test_that("recapture-conditioned likelihood does not depend on the tag rates", {

  tg <- data.frame(t = c(0, 1, 0, 0.5), x = c(1.5, 1.5, 1.5, 0.5),
                   y = c(1.5, 1.5, 1.5, 0.5), id = c("A", "A", "C", "C"),
                   effort_type = c(NA, "fleet1", NA, "fleet1"))
  dat <- .eff_toy(tg)

  for (eng in 1:2) {
    f1 <- .eff_nll(dat, engine = eng, conditioning = "recapture")
    f2 <- .eff_nll(dat, engine = eng, conditioning = "recapture",
                   rho = 0.3, tau = 0.4, h = 0.2)
    expect_equal(f1$obj$fn(f1$obj$par), f2$obj$fn(f2$obj$par), tolerance = 1e-8)
    expect_true(all(is.na(f1$map$logM)))
    expect_true(all(is.na(f1$map$logQ)))
  }
})


test_that("remote tags add the hazard of their end cause", {

  base <- data.frame(t = c(0, 0.5, 1), x = 1.5, y = 1.5, id = "P",
                     retrieval = "remote")
  lam <- 0.1; M <- 0.2; q <- 0.5
  vals <- vapply(c("scheduled", "detached", "mortality", "capture"), function(ec) {
    tg <- base
    tg$end_cause <- c(NA, NA, ec)
    tg$effort_type <- c(NA, NA, if (ec == "capture") "fleet1" else NA)
    f <- .eff_nll(.eff_toy(tg, tag_type = "d"), engine = 1, lam = lam, M = M, q = q)
    f$obj$fn(f$obj$par)
  }, numeric(1))

  expect_equal(vals[["detached"]] - vals[["scheduled"]], -log(lam), tolerance = 1e-8)
  expect_equal(vals[["mortality"]] - vals[["scheduled"]], -log(M), tolerance = 1e-8)
  expect_equal(vals[["capture"]] - vals[["scheduled"]], -log(q), tolerance = 1e-8)

  ## scheduled: survival to the last position times the location densities
  Z <- q + M + lam
  expected <- -(log(0.9 * 0.95) - Z * 1) - 2 * .kf_point_mass(0.5)
  expect_equal(vals[["scheduled"]], expected, tolerance = 1e-6)

  ## CTMC: without movement the location terms vanish
  for (ec in c("scheduled", "mortality")) {
    tg <- base
    tg$end_cause <- c(NA, NA, ec)
    f <- .eff_nll(.eff_toy(tg, tag_type = "d"), engine = 2, lam = lam, M = M, q = q)
    expected <- -(log(0.9 * 0.95) - Z * 1 + if (ec == "mortality") log(M) else 0)
    expect_equal(f$obj$fn(f$obj$par), expected, tolerance = 1e-8)
  }
})


test_that("archival tags recovered by capture add survival and the capture term", {

  tg <- data.frame(t = c(0, 0.5, 1), x = 1.5, y = 1.5, id = "D",
                   effort_type = c(NA, NA, "fleet1"))
  dat <- .eff_toy(tg, tag_type = "d")
  q <- 0.5; M <- 0.2; lam <- 0.1; rho <- 0.8
  Z <- q + M + lam
  expected <- -(log(0.9 * 0.95) - Z * 1 + log(rho * q))

  f2 <- .eff_nll(dat, engine = 2)
  expect_equal(f2$obj$fn(f2$obj$par), expected, tolerance = 1e-8)
  f1 <- .eff_nll(dat, engine = 1)
  expect_equal(f1$obj$fn(f1$obj$par), expected - 2 * .kf_point_mass(0.5), tolerance = 1e-6)
})


test_that("power link keeps finite gradients where there is no effort", {

  tg <- data.frame(t = c(0, 1, 0), x = c(1.5, 1.5, 0.5), y = c(1.5, 1.5, 0.5),
                   id = c("A", "A", "B"), effort_type = c(NA, "fleet1", NA))
  dat <- .eff_toy(tg)
  dat$effort$fleet1[1, , ] <- 0
  dat$effort_scale <- .effort_scale(dat$effort)

  for (eng in 1:2) {
    f <- .eff_nll(dat, engine = eng, link = "power", logB = log(0.7))
    expect_true(!is.na(f$map$logB[1]))
    expect_true(is.finite(f$obj$fn(f$obj$par)))
    expect_true(all(is.finite(f$obj$gr(f$obj$par))))
  }
})


test_that("non-recovered tags are kept with effort and dropped without", {

  wide <- data.frame(t0 = c(0, 0), t1 = c(1, NA), x0 = 1.5, y0 = 1.5,
                     x1 = c(1.5, NA), y1 = c(1.5, NA), id = c("A", "B"),
                     effort_type = c("fleet1", NA))
  tags <- prep_tags(wide, tag_type = "c",
                    names = c(t0 = "t0", t1 = "t1", x0 = "x0", y0 = "y0",
                              x1 = "x1", y1 = "y1", id = "id"), verbose = FALSE)
  grid <- create_grid(xrange = c(0, 3), yrange = c(0, 3), cellsize = c(1, 1))
  cov <- prep_cov(matrix(1:9 + 0, 3, 3), x_centers = c(0.5, 1.5, 2.5),
                  y_centers = c(0.5, 1.5, 2.5), times = 0, verbose = FALSE)
  eff <- prep_effort(list(fleet1 = array(1, c(3, 3, 1),
                                         dimnames = list(c(0.5, 1.5, 2.5), c(0.5, 1.5, 2.5), 0))),
                     verbose = FALSE)

  kn <- list(knots_tax = matrix(c(1, 5, 9), ncol = 1), knots_dif = matrix(5, ncol = 1))
  with_eff <- do.call(setup_data, c(list(grid = grid, fields = cov, tags = tags, effort = eff,
                                         verbose = FALSE), kn))
  without <- do.call(setup_data, c(list(grid = grid, fields = cov, tags = tags,
                                        verbose = FALSE), kn))
  expect_setequal(unique(with_eff$tags$id), c("A", "B"))
  expect_setequal(unique(without$tags$id), "A")
  expect_null(default_par(without, verbose = FALSE)$logQ)
})


test_that("simulated fates match the competing-risk probabilities", {

  skip_on_cran()
  set.seed(11)

  grid <- create_grid(xrange = c(0, 5), yrange = c(0, 5), cellsize = c(1, 1))
  cov <- prep_cov(matrix(1:25 + 0, 5, 5), x_centers = 0:4 + 0.5,
                  y_centers = 0:4 + 0.5, times = 0, verbose = FALSE)
  eff <- sim_effort(grid, times = 0, method = "uniform")
  dat <- setup_data(grid = grid, fields = cov, effort = eff, trange = c(0, 1), verbose = FALSE)
  conf <- default_conf(dat, verbose = FALSE)
  conf$taxis <- character(0)
  par <- default_sim_par(dat = dat, conf = conf)
  par$beta[] <- -30
  q <- 1; M <- 0.5; lam <- 0.2; rho <- 0.7; tau <- 0.1; h <- 0.1
  par$logQ[] <- log(q)
  par$logM <- log(M)
  par <- set_tag_rates(par, tau, h, lam, rho, verbose = FALSE)

  n <- 600
  sim <- sim_tags("c", dat = dat, conf = conf, par = par, n_tags = n,
                  n_release_events = 1, release_events = cbind(x0 = 2.5, y0 = 2.5, t0 = 0),
                  dt_tags = 0.01, verbose = FALSE)

  Z <- q + M + lam
  p_rep <- (1 - tau) * (1 - h) * rho * q / Z * (1 - exp(-Z * 1))
  obs <- mean(sim$fates$cause == "capture" & sim$fates$reported)
  expect_lt(abs(obs - p_rep), 3 * sqrt(p_rep * (1 - p_rep) / n))
  expect_equal(sum(table(sim$tags$id) == 2), sum(sim$fates$reported))
})


test_that("mortality and capture efficiency are recovered from simulated data", {

  skip_on_cran()
  set.seed(3)

  grid <- create_grid(xrange = c(0, 10), yrange = c(0, 10), cellsize = c(1, 1))
  cov <- sim_cov(grid, nt = 1, verbose = FALSE)
  eff <- sim_effort(grid, times = seq(0, 0.9, by = 0.1), method = "blobs")
  sim <- suppressWarnings(sim_data(fields = cov, grid = grid, effort = eff, trange = c(0, 1),
                                   n_ctags = 300, n_dtags = 0, use_dtags = FALSE,
                                   n_release_events = 15, verbose = FALSE))
  expect_true(any(table(sim$dat$tags$id) == 1))

  fit <- suppressWarnings(admove(sim, engine = 1, do_predictions = FALSE,
                                 do_report = FALSE, verbose = FALSE))
  expect_lt(fit$max_gradient, 1e-2)
  z_M <- (fit$pl$logM - sim$par_true$logM) / fit$plsd$logM
  z_q <- (fit$pl$logQ - sim$par_true$logQ) / fit$plsd$logQ
  expect_lt(abs(z_M), 3)
  expect_lt(abs(z_q), 3)
})


test_that("set_effort_classes() keeps zeros and the effort of each class", {

  tg <- data.frame(t = c(0, 1, 0), x = 1.5, y = 1.5, id = c("A", "A", "B"),
                   effort_type = c(NA, "fleet1", NA), t_end = c(NA, NA, 2))
  dat <- .eff_toy(tg)
  ## setup_data() pads the 3 x 3 effort field with zeros
  inner <- function(d) as.numeric(d$effort[[1]][3:5, 3:5, 1])
  dat$effort[[1]][3:5, 3:5, 1] <- c(0, 1:8)

  two <- set_effort_classes(dat)
  v <- inner(two)
  expect_equal(v[1], 0)
  expect_equal(sort(unique(v[-1])), c(2.5, 6.5))
  expect_equal(sum(two$effort[[1]]), sum(0:8))
  expect_equal(two$effort_scale, .effort_scale(two$effort))

  three <- set_effort_classes(dat, probs = c(0.25, 0.75))
  expect_length(unique(inner(three)[-1]), 3)
  expect_error(set_effort_classes(dat, probs = 1), "between 0 and 1")

  ## one class = uniform effort at the mean, i.e. uniform effort with q scaled
  dat$effort[[1]][3:5, 3:5, 1] <- 1:9
  one <- .eff_nll(set_effort_classes(dat, n_classes = 1), engine = 2, q = 0.1)
  uni <- .eff_nll(set_effort_uniform(dat), engine = 2, q = 0.5)
  expect_equal(one$obj$fn(one$obj$par), uni$obj$fn(uni$obj$par), tolerance = 1e-8)
})


## A CTMC fit on a 3 x 3 grid with diffusion and a recapture-conditioned
## effort module: one mark-recapture tag (a release group of its own).
.eff_pred_fit <- function(arr, conditioning = "recapture") {
  tg <- data.frame(t = c(0, 1), x = c(1.5, 2.5), y = c(1.5, 0.5), id = "A",
                   effort_type = c(NA, "fleet1"))
  grid <- create_grid(xrange = c(0, 3), yrange = c(0, 3), cellsize = c(1, 1))
  cov <- prep_cov(matrix(1:9 + 0, 3, 3), x_centers = c(0.5, 1.5, 2.5),
                  y_centers = c(0.5, 1.5, 2.5), times = 0, verbose = FALSE)
  tags <- prep_tags(tg, tag_type = "c",
                    names = c(t = "t", x = "x", y = "y", id = "id"), verbose = FALSE)
  dat <- setup_data(grid = grid, fields = cov, tags = tags,
                    effort = prep_effort(list(fleet1 = arr), verbose = FALSE),
                    trange = c(0, 2), knots_tax = matrix(c(1, 5, 9), ncol = 1),
                    knots_dif = matrix(5, ncol = 1), verbose = FALSE)
  conf <- default_conf(dat, verbose = FALSE)
  conf$engine <- "ctmc"
  conf$ctmc_method <- "expm"
  conf$taxis <- character(0)
  conf$conditioning <- conditioning
  par <- default_par(dat, conf, verbose = FALSE)
  par$beta[] <- log(0.3)
  ## beta (a single knot) is the only free parameter: admove() needs at least
  ## one, and with the taxis off there is no alpha
  map <- default_map(dat, conf, par)
  suppressWarnings(suppressMessages(
    admove(dat, conf, par, map, do_sdreport = FALSE, do_predictions = FALSE,
           do_report = FALSE, verbose = FALSE)))
}

.eff_arr <- function(v) {
  array(v, c(3, 3, 1), dimnames = list(c(0.5, 1.5, 2.5), c(0.5, 1.5, 2.5), 0))
}


test_that("CTMC tag predictions with effort are the distribution the likelihood scores", {

  ## effort differs between the cells, so the weighting matters
  fit <- .eff_pred_fit(.eff_arr(c(1, 2, 5, 0.5, 1, 3, 2, 1, 0.2)))
  tp <- tag_predictions(fit, verbose = FALSE)
  expect_equal(nrow(tp), 1L)

  ## recapture-conditioned: the group's likelihood term is log of the
  ## capture-weighted probability of the recapture cell, i.e. logdens times
  ## the cell area (1 here)
  ll <- fit$obj$report(fit$opt$par)$loglik_groups
  expect_equal(tp$logdens, sum(ll), tolerance = 1e-8)

  ## and it differs from the movement model alone
  fit_move <- fit
  fit_move$conf$use_effort <- FALSE
  tp_move <- tag_predictions(fit_move, verbose = FALSE)
  expect_false(isTRUE(all.equal(tp$logdens, tp_move$logdens)))
})


test_that("uniform effort leaves the CTMC tag predictions unchanged", {

  ## uniform hazards remove mass evenly, and constant weights renormalise away
  fit <- .eff_pred_fit(.eff_arr(1))
  fit_move <- fit
  fit_move$conf$use_effort <- FALSE
  tp <- tag_predictions(fit, verbose = FALSE)
  tp_move <- tag_predictions(fit_move, verbose = FALSE)
  for (nm in c("pred_x", "pred_y", "sd_x", "sd_y", "logdens", "z_x", "z_y")) {
    expect_equal(tp[[nm]], tp_move[[nm]], tolerance = 1e-8, label = nm)
  }
})


test_that("effort in a single cell puts the predicted recovery there", {

  ## only the recapture cell (2.5, 0.5) has effort
  v <- rep(0, 9)
  v[3] <- 1
  fit <- .eff_pred_fit(.eff_arr(v))
  tp <- tag_predictions(fit, verbose = FALSE)
  expect_equal(c(tp$pred_x, tp$pred_y), c(2.5, 0.5), tolerance = 1e-8)
  expect_equal(tp$logdens, 0, tolerance = 1e-8)
  p <- attr(tp, "ctmc")$dist[["A"]]$prob[, 2]
  expect_equal(sum(p), 1, tolerance = 1e-12)
})


test_that("KF effort release groups step like the per-tag pass", {

  ## one mark-recapture tag with taxis: with effort it is propagated by the
  ## effort release-group loop, without by the per-tag loop. Both step with
  ## .kf_step() on the same .time_grid(), so the predicted mean and variance at
  ## the recapture and the step check agree to rounding.
  pred_at_recapture <- function(with_effort) {
    grid <- create_grid(xrange = c(0, 3), yrange = c(0, 3), cellsize = c(1, 1))
    cov <- prep_cov(matrix(1:9 + 0, 3, 3), x_centers = c(0.5, 1.5, 2.5),
                    y_centers = c(0.5, 1.5, 2.5), times = 0, verbose = FALSE)
    tg <- data.frame(t = c(0, 1), x = c(1.2, 1.8), y = c(1.3, 1.6), id = "A",
                     effort_type = c(NA, "fleet1"))
    tags <- prep_tags(tg, tag_type = "c",
                      names = c(t = "t", x = "x", y = "y", id = "id"), verbose = FALSE)
    arr <- array(1, c(3, 3, 1), dimnames = list(c(0.5, 1.5, 2.5), c(0.5, 1.5, 2.5), 0))
    eff <- if (with_effort) prep_effort(list(fleet1 = arr), verbose = FALSE)
    dat <- setup_data(grid = grid, fields = cov, tags = tags, effort = eff,
                      trange = c(0, 2), knots_tax = matrix(c(1, 5, 9), ncol = 1),
                      knots_dif = matrix(5, ncol = 1), verbose = FALSE)
    conf <- default_conf(dat, verbose = FALSE)
    conf$engine <- "kf"
    conf$min_dt <- 0.25
    par <- default_par(dat, conf, verbose = FALSE)
    par$alpha[, 1, 1] <- c(0, 0.8, -0.5)
    par$logKappa <- log(0.5)
    par$beta[] <- log(0.05)
    fit <- suppressMessages(admove(dat, conf, par, default_map(dat, conf, par),
                                   run = FALSE, verbose = FALSE))
    rep <- fit$obj$report()
    c(rep$pred_x[2], rep$pred_y[2], rep$pred_var_x[2], rep$kf_step_err[1])
  }

  without <- pred_at_recapture(FALSE)
  with <- pred_at_recapture(TRUE)
  expect_gt(without[4], 0)
  expect_equal(with, without, tolerance = 1e-12)
})


test_that("the effort module is off unless admove.experimental is set", {

  withr::local_options(list(admove.experimental = FALSE))
  arr <- array(1, c(3, 3, 1), dimnames = list(c(0.5, 1.5, 2.5), c(0.5, 1.5, 2.5), 0))
  expect_error(prep_effort(list(fleet1 = arr), verbose = FALSE), "experimental")
  grid <- create_grid(xrange = c(0, 3), yrange = c(0, 3), cellsize = c(1, 1))
  expect_error(sim_release_events(grid, release = "effort"), "experimental")
})
