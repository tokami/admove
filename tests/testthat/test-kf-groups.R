## KF release groups: tags released together that are never updated share one
## forecast path (.kf_partition(), nll.R). See dev/code_notes.org, "KF release
## groups".

.kfg_sim <- function() {
  grid <- create_grid(xrange = c(0, 1), yrange = c(0, 1), cellsize = 0.1,
                      verbose = FALSE)
  withr::with_seed(3, suppressMessages(suppressWarnings(
    sim_data(grid = grid, n_ctags = 40, n_dtags = 2, n_release_events = 4,
             nt = 3, trange = c(0, 1), verbose = FALSE))))
}

.kfg_obj <- function(sim, groups, min_dt = NULL, taxis = TRUE, tags = NULL) {
  conf <- sim$conf
  conf$engine <- "kf"
  conf$kf_groups <- groups
  if (!taxis) conf$taxis <- character(0)
  if (!is.null(min_dt)) conf$min_dt <- min_dt
  dat <- sim$dat
  if (!is.null(tags)) dat$tags <- tags
  par <- default_par(dat, conf, verbose = FALSE)
  if (taxis) par$alpha[] <- seq(0, 0.6, length.out = length(par$alpha))
  suppressWarnings(suppressMessages(
    admove(dat, conf, par, default_map(dat, conf, par), run = FALSE,
           verbose = FALSE)))$obj
}


test_that("ctags of a release event form one group, dtags stay single", {

  sim <- .kfg_sim()
  dat <- .nll_data(sim$dat, sim$conf)
  part <- .kf_partition(dat)
  ctag_ix <- which(vapply(dat$tags, function(z) all(z$tag_type == "c"),
                          logical(1)))
  expect_setequal(unlist(lapply(part$groups, function(g) g$members)), ctag_ix)
  expect_length(part$groups, 4)
  expect_false(any(ctag_ix %in% part$singles))

  dat$kf_groups <- "off"
  expect_length(.kf_partition(dat)$groups, 0)
})


test_that("grouping is exact without drift and converges with the step", {
  skip_on_cran()

  sim <- .kfg_sim()

  ## no drift: the mean does not move and the variance is exact on any grid
  o_g <- .kfg_obj(sim, "auto", taxis = FALSE)
  o_s <- .kfg_obj(sim, "off", taxis = FALSE)
  expect_equal(o_g$fn(o_g$par), o_s$fn(o_s$par), tolerance = 1e-10)
  expect_gt(o_g$report(o_g$par)$kf_ngroup, 0)
  expect_equal(o_s$report(o_s$par)$kf_ngroup, 0)

  ## with taxis the grouped path is cut at more times: the two differ by the
  ## time-step error, which shrinks with the step. Recapture times are jittered
  ## off the simulator's recording grid, or every grid has the same points.
  tags <- sim$dat$tags
  rec <- tags$tag_type == "c" & duplicated(tags$id)
  tags$t[rec] <- tags$t[rec] + withr::with_seed(1, stats::runif(sum(rec), 0.001, 0.02))
  diffs <- vapply(c(0.1, 0.05, 0.025), function(md) {
    g <- .kfg_obj(sim, "auto", md, tags = tags)
    s <- .kfg_obj(sim, "off", md, tags = tags)
    abs(g$fn(g$par) - s$fn(s$par))
  }, numeric(1))
  expect_true(all(diffs < 1e-2), info = paste(signif(diffs, 3)))
  expect_gt(diffs[1], 0)
  expect_true(diffs[3] < diffs[1], info = paste(signif(diffs, 3)))
})


test_that("grouped and per-tag passes report the same per-tag quantities", {
  skip_on_cran()

  sim <- .kfg_sim()
  o_g <- .kfg_obj(sim, "auto", 0.01)
  o_s <- .kfg_obj(sim, "off", 0.01)
  r_g <- o_g$report(o_g$par)
  r_s <- o_s$report(o_s$par)
  expect_identical(r_g$pred_set, r_s$pred_set)
  expect_equal(r_g$loglik_tags, r_s$loglik_tags, tolerance = 1e-4)
  expect_equal(r_g$pred_x, r_s$pred_x, tolerance = 1e-4)
  expect_equal(r_g$pred_var_x, r_s$pred_var_x, tolerance = 1e-4)
  expect_equal(r_g$kf_step_err, r_s$kf_step_err, tolerance = 1e-2)
  expect_true(all(is.finite(o_g$gr(o_g$par))))
})


test_that("ambiguous recaptures in a group stay per-member mixtures", {

  sim <- .kfg_sim()
  tags <- sim$dat$tags
  ## two candidate positions for the recapture of one grouped ctag
  id <- tags$id[tags$tag_type == "c"][1]
  rec <- tags[tags$id == id, ][2, ]
  cand <- rec
  cand$x <- cand$x + 0.05
  rec$prob <- 0.7
  cand$prob <- 0.3
  tags$prob <- NA_real_
  tags <- rbind(tags[!(tags$id == id & tags$t == rec$t), ], rec, cand)
  tags <- tags[order(tags$id, tags$t), ]
  tags$event <- NULL

  o_g <- .kfg_obj(sim, "auto", taxis = FALSE, tags = tags)
  o_s <- .kfg_obj(sim, "off", taxis = FALSE, tags = tags)
  expect_equal(o_g$report(o_g$par)$loglik_tags,
               o_s$report(o_s$par)$loglik_tags, tolerance = 1e-10)
})
