## Field roles together with the effort module (capture and detection effort)
## and models without a scalar field. See dev/code_notes.org, "Field roles".

## 3 x 3 grid with a field 'a' that changes at t = 1, a static field 'b', a
## current 'cur' and uniform effort; a few recaptured, never recaptured and
## archival tags.
.re_xy <- c(0.5, 1.5, 2.5)

.re_cov <- function(v, times = 0) {
  arr <- array(v, c(3, 3, length(times)),
               dimnames = list(.re_xy, .re_xy, times))
  prep_cov(arr, verbose = FALSE)
}

.re_fields <- function() {
  a <- .re_cov(c(outer(1:3, 1:3, "+"), outer(1:3, 3:1, "*")), times = c(0, 1))
  b <- .re_cov(c(outer(3:1, 1:3, "+")))
  u <- .re_cov(0.2)
  v <- .re_cov(-0.1)
  list(a = a, b = b, cur = prep_flow(u, v, units = NULL))
}

.re_effort <- function(kind = "capture") {
  arr <- array(1, c(3, 3, 1), dimnames = list(.re_xy, .re_xy, 0))
  nm <- if (kind == "capture") "fleet1" else "rx"
  prep_effort(stats::setNames(list(arr), nm), kind = kind, verbose = FALSE)
}

.re_tags <- function() {
  ctags <- prep_tags(
    data.frame(t = c(0, 1.4, 0.2, 0.7, 0, 0.5, 1.8),
               x = c(1.5, 2.5, 0.5, 1.5, 2.5, 2.5, 1.5),
               y = c(1.5, 0.5, 2.5, 1.5, 1.5, 0.5, 0.5),
               id = c("A", "A", "B", "B", "C", "D", "D"),
               effort_type = c(NA, "fleet1", NA, "fleet1", NA, NA, "fleet1"),
               t_end = c(NA, NA, NA, NA, 2, NA, NA)),
    tag_type = "c", names = c(t = "t", x = "x", y = "y", id = "id"),
    verbose = FALSE)
  dtags <- prep_tags(
    data.frame(t = c(0.1, 0.6, 1.1, 1.6), x = c(0.5, 1.2, 1.9, 2.4),
               y = c(0.5, 0.9, 1.6, 2.2), id = "E"),
    tag_type = "d", names = c(t = "t", x = "x", y = "y", id = "id"),
    verbose = FALSE)
  list(ctags, dtags)
}

.re_dat <- function(fields = .re_fields(), effort = .re_effort(),
                    tags = .re_tags()) {
  ## knots fixed by hand: tags in few cells would make the default ones coincide
  nsc <- sum(vapply(fields, inherits, logical(1), "admove_cov"))
  suppressWarnings(suppressMessages(
    setup_data(grid = create_grid(xrange = c(0, 3), yrange = c(0, 3),
                                  cellsize = c(1, 1), verbose = FALSE),
               fields = fields, tags = tags, effort = effort, trange = c(0, 2),
               knots_tax = if (nsc) matrix(c(2, 5, 8), 3, nsc),
               knots_dif = if (nsc) matrix(c(2, 8), 2, nsc), verbose = FALSE)))
}

.re_par <- function(dat, conf) {
  par <- default_par(dat, conf, verbose = FALSE)
  if (!is.null(par$alpha)) par$alpha[] <- c(0, 0.3, -0.2)
  par$beta[] <- log(0.3)
  if (!is.null(par$gamma)) par$gamma[] <- c(0.8, 0.5)
  par$logQ[] <- log(0.5)
  par$logM <- log(0.2)
  set_tag_rates(par, tagging_mortality = 0.1, tag_loss_init = 0.05,
                tag_loss_rate = 0.1, reporting = 0.8, verbose = FALSE)
}

.re_obj <- function(dat, conf, par) {
  map <- default_map(dat, conf, par)
  suppressWarnings(suppressMessages(
    admove(dat, conf, par, map, run = FALSE, verbose = FALSE)))$obj
}

.re_conf <- function(dat, engine, taxis, diffusion, transport = "cur") {
  conf <- default_conf(dat, verbose = FALSE)
  conf$engine <- engine
  conf$ctmc_method <- "expm"
  conf$taxis <- taxis
  conf$diffusion <- diffusion
  conf$transport <- transport
  conf
}


test_that("with capture effort, a role gives the full model with the other coefficients at 0", {

  dat <- .re_dat()

  for (engine in c("kf", "ctmc")) {
    ## taxis on 'a', diffusion on 'b', advection on 'cur'
    conf_r <- .re_conf(dat, engine, "a", "b")
    par_r <- .re_par(dat, conf_r)
    par_r$beta[, 1, ] <- log(0.3) + c(0, 0.4)

    ## both fields in both roles, the coefficients of the other field at 0
    conf_f <- .re_conf(dat, engine, c("a", "b"), c("a", "b"))
    par_f <- .re_par(dat, conf_f)
    par_f$alpha[, 2, ] <- 0
    par_f$beta[, 1, ] <- 0
    par_f$beta[, 2, ] <- par_r$beta[, 1, ]
    par_f$logKappa <- par_r$logKappa

    nll_r <- .re_obj(dat, conf_r, par_r)$fn()
    expect_true(is.finite(nll_r), info = engine)
    expect_equal(nll_r, .re_obj(dat, conf_f, par_f)$fn(), tolerance = 1e-10,
                 info = engine)
  }
})


test_that("with capture effort, fields in no role leave the likelihood unchanged", {

  ## 'a' changes at t = 1: in no role it must not split the effort release
  ## groups, the time grid or the generator cache. A second current in no
  ## role must not either.
  f <- .re_fields()
  f2 <- f
  f2$cur2 <- prep_flow(.re_cov(-0.3), .re_cov(0.3), units = NULL)
  d_all <- .re_dat(f2)
  d_b <- .re_dat(f[c("b", "cur")])

  for (engine in c("kf", "ctmc")) {
    for (dif in list(character(0), "b")) {
      nll <- vapply(list(d_all, d_b), function(d) {
        conf <- .re_conf(d, engine, "b", dif)
        .re_obj(d, conf, .re_par(d, conf))$fn()
      }, numeric(1))
      expect_equal(nll[1], nll[2], tolerance = 1e-10,
                   info = paste(engine, length(dif)))
    }
  }
})


test_that("with detection effort, a role gives the full model with the other coefficients at 0", {

  ## a monitored mark-resight tag detected twice, and an archival tag recovered
  ## by capture. Without capture effort that recovery is dropped: counted
  ## against the detection field it would make the likelihood infinite.
  stags <- prep_tags(
    data.frame(t = c(0, 0.6, 1.5), x = c(1.5, 1.5, 2.5), y = c(1.5, 2.5, 2.5),
               id = "S", effort_type = c(NA, "rx", "rx"), t_end = 2),
    tag_type = "s", names = c(t = "t", x = "x", y = "y", id = "id"),
    verbose = FALSE)
  dat <- .re_dat(effort = .re_effort("detection"),
                 tags = list(stags, .re_tags()[[2]]))

  ## CTMC: the likelihood of monitored tags; varying diffusion on 'b'
  conf_r <- .re_conf(dat, "ctmc", "a", "b")
  par_r <- .re_par(dat, conf_r)
  par_r$beta[, 1, ] <- log(0.3) + c(0, 0.4)
  conf_f <- .re_conf(dat, "ctmc", c("a", "b"), c("a", "b"))
  par_f <- .re_par(dat, conf_f)
  par_f$alpha[, 2, ] <- 0
  par_f$beta[, 1, ] <- 0
  par_f$beta[, 2, ] <- par_r$beta[, 1, ]
  par_f$logKappa <- par_r$logKappa
  nll_r <- .re_obj(dat, conf_r, par_r)$fn()
  expect_true(is.finite(nll_r))
  expect_equal(nll_r, .re_obj(dat, conf_f, par_f)$fn(), tolerance = 1e-10)

  ## a constant diffusion equals a diffusion on 'b' with equal coefficients
  conf_c <- .re_conf(dat, "ctmc", "a", character(0))
  par_c <- .re_par(dat, conf_c)
  expect_equal(.re_obj(dat, conf_c, par_c)$fn(),
               .re_obj(dat, conf_r, .re_par(dat, conf_r))$fn(), tolerance = 1e-8)
})


test_that("a model with only a vector field fits and predicts with both engines", {
  skip_on_cran()

  dat <- .re_dat(.re_fields()["cur"], effort = NULL)
  expect_null(dat$cov)
  conf <- default_conf(dat, verbose = FALSE)
  expect_equal(conf$taxis, character(0))
  expect_equal(conf$diffusion, character(0))
  expect_equal(conf$transport, "cur")
  par <- default_par(dat, conf, verbose = FALSE)
  expect_null(par$alpha)
  expect_equal(dim(par$beta), c(1L, 1L, 1L))

  for (engine in c("kf", "ctmc")) {
    conf$engine <- engine
    fit <- suppressWarnings(suppressMessages(
      admove(dat, conf, verbose = FALSE, do_sdreport = FALSE)))
    expect_equal(fit$opt$convergence, 0, info = engine)
    expect_true(all(is.finite(fit$pl$gamma)), info = engine)
    out <- capture.output(summary(fit))
    expect_true(any(grepl("taxis: +none$", out)), info = engine)
    expect_true(any(grepl("diffusion: +constant$", out)), info = engine)
    expect_true(any(grepl("transport: +cur$", out)), info = engine)
    tp <- suppressWarnings(tag_predictions(fit, verbose = FALSE))
    expect_true(all(is.finite(tp$pred_x)), info = engine)
  }

  ## CTMC: the predictions that propagate distributions
  rp <- release_predictions(fit, x0 = 1.5, y0 = 1.5, t0 = 0, times = 1, n = 1)
  expect_true(is.list(rp) || is.data.frame(rp))
  oc <- suppressMessages(tag_occupancy(fit, i = 1, verbose = FALSE))
  expect_false(is.null(oc))
})


test_that("sim_data simulates from vector fields alone", {

  grid <- create_grid(cellsize = 0.25, verbose = FALSE)
  tr <- list(origin = as.Date("2020-01-01"), units = "month")
  fu <- sim_cov(grid, nt = 1, tref = tr, verbose = FALSE)
  fu[] <- 0.02
  cur <- prep_flow(fu, fu, units = NULL)

  sim <- withr::with_seed(1, suppressWarnings(suppressMessages(
    sim_data(grid = grid, fields = list(cur = cur), trange = c(0, 2),
             n_ctags = 5, n_dtags = 1, verbose = FALSE))))
  ## no scalar field is added: no taxis, constant diffusion, the current acts
  expect_null(sim$dat$cov)
  expect_equal(sim$conf$taxis, character(0))
  expect_equal(sim$conf$diffusion, character(0))
  expect_equal(sim$conf$transport, "cur")
  expect_true(all(sim$par_true$gamma == 1))
  expect_true(tref_equal(tref(sim$dat$tags), tref(fu)))

  ## the grid can come from the vector field
  sim2 <- withr::with_seed(1, suppressWarnings(suppressMessages(
    sim_data(fields = list(cur = cur), n_ctags = 3, n_dtags = 0,
             verbose = FALSE))))
  expect_equal(sim2$dat$grid$cellsize, grid$cellsize)

  ## simulate_cov adds a scalar field with the time reference of the current
  sim3 <- withr::with_seed(1, suppressWarnings(suppressMessages(
    sim_data(grid = grid, fields = list(cur = cur), simulate_cov = TRUE,
             trange = c(0, 2), n_ctags = 3, n_dtags = 0, verbose = FALSE))))
  expect_length(sim3$dat$cov, 1L)
  expect_equal(sim3$conf$transport, "cur")
  expect_true(tref_equal(tref(sim3$dat$cov[[1]]), tref(fu)))
})


test_that("a time reference mismatch names a vector field once", {

  grid <- create_grid(cellsize = 0.25, verbose = FALSE)
  fu <- sim_cov(grid, nt = 1, verbose = FALSE)
  cur <- prep_flow(fu, fu, units = NULL)
  temp <- sim_cov(grid, nt = 1, verbose = FALSE,
                  tref = list(origin = as.Date("2020-01-01"), units = "month"))
  err <- tryCatch(setup_data(grid = grid, fields = list(temp = temp, cur = cur),
                             verbose = FALSE),
                  error = conditionMessage)
  expect_match(err, "Time reference mismatch for: field 'cur'\\.")
})
