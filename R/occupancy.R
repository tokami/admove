## Main functions ---------------------------------------------------------------------

##' Where a tag was between its observations
##'
##' @description
##' `tag_occupancy()` computes, for individual tags of a CTMC fit, the
##' probability distribution of the animal over the grid cells at every time
##' between its release and the end of its record, given *all* its data, the
##' observations before and after that time. Integrated over time this is the
##' expected time the animal spent in each cell. [plot_tag_occupancy()] maps it
##' with the expected path. For a mark-recapture tag it is the distribution of
##' the movement model conditioned on the release and the recapture (a
##' bridge), i.e. where the animal probably went in between.
##'
##' This is the smoothing counterpart of [tag_predictions()], which shows the
##' distribution at an observation given the data *before* it. It is computed
##' by a forward and a backward pass of the chain (Bladt and Sørensen 2005).
##'
##' @param fit A fitted `admove` object with `conf$engine = "ctmc"`.
##' @param i Tag indices (into the tags split by id) or tag ids. Default `1`.
##' @param dt Largest time step between the times at which the distribution is
##'   evaluated. Default `NULL`: a 200th of the tag's time span. Smaller steps
##'   give a more accurate time integral, at a cost linear in the number of
##'   steps.
##' @param from,to Optional time window over which the time spent in each cell
##'   is accumulated (model time). Default: from the release to the end of the
##'   record.
##' @param times Optional model times at which the full distributions are
##'   returned (in `prob`). Default `NULL`: none.
##' @param verbose Logical; print progress messages. Default `TRUE`.
##'
##' @details
##' The distribution at time \eqn{t} is proportional to
##' \eqn{\alpha(t) \circ \beta(t)}: \eqn{\alpha} is the probability of the data
##' up to \eqn{t} and the cell at \eqn{t}, propagated forward from the release
##' cell, \eqn{\beta} that of the data after \eqn{t} given the cell, propagated
##' backward from the end of the record. Both use the fitted generator. A
##' position weights the distribution by its cell (or the cell-integrated
##' observation error), exactly as in the likelihood.
##'
##' All observations condition the distribution, also those of tag types that
##' the likelihood does not update on (`conf$do_update`): this is the
##' distribution given the data under the fitted model, not a re-run of the
##' likelihood's own pass.
##'
##' @return An object of class `admove_tag_occupancy`: a list with one element
##'   per tag in `tags` (named by id), each with
##'   \describe{
##'     \item{`id`, `t0`, `t_stop`, `from`, `to`}{Tag id, release, end of the
##'       record and the accumulation window.}
##'     \item{`track`}{A data frame with the times `t` of the evaluation grid,
##'       `p_alive`, `mean_x`, `mean_y`, `sd_x` and `sd_y`.}
##'     \item{`occupancy`}{Expected time alive in each grid cell over
##'       `[from, to]`, in model time units.}
##'     \item{`prob`}{Matrix of cell probabilities at `times` (cells x times),
##'       or `NULL`.}
##'     \item{`obs`}{The tag's rows.}
##'   }
##'   and the `grid` and reference systems for [plot_tag_occupancy()].
##'
##' @references
##' Bladt, M. and Sørensen, M. (2005). Statistical inference for discretely
##' observed Markov jump processes. *Journal of the Royal Statistical Society
##' B* 67: 395--410.
##'
##' @seealso [plot_tag_occupancy()], [tag_predictions()],
##'   [release_predictions()]
##'
##' @examples
##' \dontrun{
##' occ <- tag_occupancy(fit, i = 3)
##' plot_tag_occupancy(occ)
##' }
##'
##' @export
tag_occupancy <- function(fit, i = 1, dt = NULL, from = NULL, to = NULL,
                          times = NULL, verbose = TRUE) {

  .check_class(fit, "admove")
  if (!identical(.get_engine_integer(.get_engine_name(fit$conf$engine)), 2L)) {
    stop("tag_occupancy() needs a CTMC fit (conf$engine = \"ctmc\"): the ",
         "non-detections and the backward pass are defined on the grid.",
         call. = FALSE)
  }
  if (!is.null(dt) && (!is.numeric(dt) || length(dt) != 1L || !(dt > 0))) {
    stop("'dt' must be NULL or a single positive number.", call. = FALSE)
  }

  dat <- fit$dat
  grid <- dat$grid
  tmb_all <- .nll_data(dat, fit$conf)
  ## as tag_predictions(): the effort columns and module as admove() built them
  use_eff <- isTRUE(fit$conf$use_effort) && !is.null(dat$effort)
  if (use_eff) {
    prep <- .prep_effort_model(dat, fit$conf, verbose = FALSE)
    tmb_all <- .nll_data_effort(tmb_all, prep, fit$conf)
  }
  tags <- tmb_all$tags
  ids <- .resolve_tag_ids(i, names(tags))

  cc <- .ctmc_ctx_from_fit(fit, tmb_all, effort = use_eff)
  ## the slice boundaries: no step may span two slices (generator constant)
  breaks <- .ctmc_breaks(tmb_all)

  res <- list()
  for (id in ids) {
    if (verbose) message("Tag ", id, " ...")
    out <- .tag_occupancy_one(cc, tags[[id]], tmb_all, breaks, dt, from, to, times)
    if (!is.null(out)) res[[id]] <- out
  }
  if (length(res) == 0L) {
    warning("No tag with data after its release among the selected tag(s).",
            call. = FALSE)
  }

  structure(list(tags = res,
                 grid = grid,
                 xg = x_centers(grid),
                 yg = y_centers(grid),
                 sref = sref(dat),
                 tref = tref(dat),
                 units_space = tryCatch(units_space(dat), error = function(e) NULL),
                 units_time = tryCatch(units_time(dat), error = function(e) NULL)),
            class = "admove_tag_occupancy")
}


##' @rdname tag_occupancy
##' @param x An object of class `admove_tag_occupancy`.
##' @param ... Unused.
##' @export
print.admove_tag_occupancy <- function(x, ...) {
  cat("Expected occupancy of", length(x$tags), "tag(s) between their observations\n")
  for (z in x$tags) {
    tot <- sum(z$occupancy)
    cat(sprintf("  %s: %s to %s, time alive %s of %s\n", z$id, .fmt_num(z$from),
                .fmt_num(z$to), .fmt_num(tot), .fmt_num(z$to - z$from)))
  }
  invisible(x)
}


##' Plot where a tag was between its observations
##'
##' @description
##' Maps the expected share of time a tag spent in each grid cell, from
##' [tag_occupancy()], with its observations and the expected path (the mean
##' of the distribution over time).
##'
##' @param x An object of class `admove_tag_occupancy`.
##' @param i Index or id of the tag in `x`. Default `1`.
##' @param path Logical; draw the expected path. Default `TRUE`.
##' @param min_share Smallest share of time drawn; smaller ones are left blank.
##'   The colours are on a log10 scale. Default `1e-4`.
##' @param col Colour palette. Default: the palette of the other estimate plots.
##' @param legend Logical; draw a colour bar. Default `TRUE`.
##' @param plot_land Logical; add land. Default `FALSE`.
##' @param land_col,land_border Fill and coastline colour of the land.
##' @param main Title. Default: the tag id.
##' @param xlab,ylab Axis labels.
##'
##' @details
##' The colour is the expected time in a cell divided by the length of the
##' accumulation window, so the cells sum to the expected share of time alive.
##' Observations are drawn as points (the release as a cross). The expected path can cross cells where
##' the animal is unlikely to be, e.g. around an island, since it is a mean.
##'
##' @return Invisibly `NULL`.
##'
##' @seealso [tag_occupancy()]
##'
##' @export
plot_tag_occupancy <- function(x, i = 1, path = TRUE, min_share = 1e-4,
                               col = NULL, legend = TRUE, plot_land = FALSE,
                               land_col = grey(0.85), land_border = grey(0.3),
                               main = NULL, xlab = NULL, ylab = NULL) {

  .check_class(x, "admove_tag_occupancy")
  if (length(x$tags) == 0L) stop("'x' holds no tags.", call. = FALSE)
  z <- if (is.character(i)) x$tags[[i]] else x$tags[[as.integer(i)]]
  if (is.null(z)) stop("Unknown tag 'i'.", call. = FALSE)
  if (is.null(col)) col <- .est_col()
  un <- x$units_space
  if (is.null(xlab)) xlab <- .axis_lab("x", un)
  if (is.null(ylab)) ylab <- .axis_lab("y", un)
  if (is.null(main)) main <- paste0("Tag ", z$id)

  grid <- x$grid
  share <- z$occupancy / (z$to - z$from)
  ct <- grid$celltable
  ok <- !is.na(ct)
  ct[ok] <- share[ct[ok]]
  high <- max(share)
  zlim <- if (high > min_share) log10(c(min_share, high)) else NULL
  use_legend <- legend && !is.null(zlim)

  opar <- par(no.readonly = TRUE)
  on.exit(suppressWarnings(graphics::par(opar)))
  par(mar = c(4, 4, 2, if (use_legend) 5 else 1), oma = c(0, 0, 0, 0))

  xrange <- grid$xrange + c(-0.05, 0.05) * diff(grid$xrange)
  yrange <- grid$yrange + c(-0.05, 0.05) * diff(grid$yrange)
  plot(NA, NA, xlim = xrange, ylim = yrange, asp = 1, xlab = xlab, ylab = ylab,
       main = main, font.main = 1)
  .prob_image(x$xg, x$yg, ct, zlim, col, if (plot_land) x$sref, land_col, land_border)
  if (path) graphics::lines(z$track$mean_x, z$track$mean_y, col = "grey10", lwd = 1.5)
  ob <- z$obs
  graphics::points(ob$x[-1], ob$y[-1], pch = 21, bg = "white", col = "grey10")
  graphics::points(ob$x[1], ob$y[1], pch = 4, lwd = 2, cex = 1.2, col = "grey10")
  box(lwd = 1.5)
  if (use_legend) .log_color_bar(col, zlim, "share of time")

  invisible(NULL)
}


## Internal functions -------------------------------------------------------------------

## One tag: a forward and a backward pass over blocks. A block is one time step
## with the tag's generator, or a whole bin with detections (binned detections),
## which carries one generator and sign per inclusion-exclusion term. The data
## between blocks are emissions at the block ends. See dev/code_notes.org,
## "Occupancy between observations".
.tag_occupancy_one <- function(cc, tag, tmb_all, breaks, dt, from, to, times) {

  ctx <- cc$ctx
  gen <- cc$gen
  nc <- ctx$nc
  eff <- ctx$eff
  n <- nrow(tag)
  if (tag$use[1] == 0 || is.na(tag$ic[1])) return(NULL)

  ## the generator of the tag (as .ctmc_tag_pass())
  mon <- !is.null(ctx$det) && .eff_is_monitored(tag)
  if (mon) {
    det <- ctx$det
    ctx <- det$ctx
    gen <- det$gen
    eff <- ctx$eff
  }
  n_abs <- if (is.null(eff)) 0L else eff$n_abs
  ne <- if (is.null(eff)) 0L else eff$ne
  N <- nc + n_abs
  ## capture and detection states: no event happens unobserved
  ev_states <- if (ne > 0L) nc + seq_len(ne) else integer(0)

  ev <- .tag_events(tag)
  last_ev <- max(ev)
  tt <- as.integer(tag$tag_type)
  is_det <- vapply(seq_len(n), function(j) {
    j > 1L && tag$use[j] == 1 && mon && .eff_is_det_row(eff, tag, j)
  }, logical(1))
  binned <- mon && !is.null(tmb_all[["det_bin"]]) && any(is_det)

  ## emissions of the rows (cells): detections by the detection rate,
  ## positions by their cell distribution, a recovery by capture (or an end by
  ## capture) by the capture rate, as in the likelihood
  emit <- vector("list", n)
  for (j in seq_len(n)[-1]) {
    if (tag$use[j] == 0) next
    if (is_det[j]) {
      if (binned) next
      r <- tag$.det[j]
      w <- as.numeric(eff$det_w(tag$.e[j], r, tag$t[j]))
      emit[[j]] <- if (r > 0L) w else
        w * .ctmc_obs_dist(ctx, tag, j, tt[j], ev, last_ev)
      next
    }
    if (is.na(tag$ic[j])) next
    e <- as.numeric(.ctmc_obs_dist(ctx, tag, j, tt[j], ev, last_ev))
    if (!is.null(eff)) {
      w <- .eff_pred_weights(eff, tag, j, tag$t[j])
      if (!is.null(w)) e <- e * w
    }
    emit[[j]] <- e
  }
  ## candidate positions of an ambiguous last event: their mixture
  rows <- which(!vapply(emit, is.null, logical(1)))
  amb <- rows[ev[rows] == last_ev]
  if (length(amb) > 1L) {
    if (length(unique(tag$t[amb])) > 1L) {
      stop("Tag id ", tag$id[1], ": the candidate positions of its last event ",
           "have different times, which tag_occupancy() does not handle.",
           call. = FALSE)
    }
    mix <- 0
    for (j in amb) mix <- mix + tag$prob[j] * emit[[j]]
    emit[[amb[1]]] <- mix
    for (j in amb[-1]) emit[j] <- list(NULL)
    rows <- which(!vapply(emit, is.null, logical(1)))
  }

  ## bins with detections (as .ctmc_tag_pass_binned())
  t0 <- tag$t[1]
  t_end <- if (is.null(tag$t_end)) NA_real_ else tag$t_end[1]
  bins <- NULL
  if (binned) {
    w <- tmb_all[["det_bin"]]
    o <- tmb_all$det_bin_origin
    jd <- which(is_det)
    bi <- .det_bin_index(tag$t[jd], w, o)
    ub <- sort(unique(bi))
    t_stop0 <- if (length(rows) > 0L) max(tag$t[rows]) else if (!is.na(t_end)) t_end else Inf
    a <- pmax(o + ub * w, t0)
    b <- pmin(o + (ub + 1) * w, t_stop0)
    bins <- lapply(seq_along(ub), function(d) {
      jj <- jd[bi == ub[d]]
      list(a = a[d], b = max(b[d], tag$t[jj]),
           units = unique(data.frame(e = tag$.e[jj], k = tag$.det[jj])))
    })
  }

  ## end of the record: the last observation, or (no event until then) t_end
  t_obs <- c(tag$t[rows], unlist(lapply(bins, function(z) z$b)))
  t_last <- if (length(t_obs) > 0L) max(t_obs) else t0
  ec <- if (is.null(tag$.end_cause)) 0L else tag$.end_cause[1]
  trail <- is.finite(t_end) && t_end > t_last &&
    ((mon && ec == 0L) || (!is.null(eff) && n == 1L))
  t_stop <- if (trail) t_end else t_last
  if (!(t_stop > t0)) return(NULL)

  if (is.null(from)) from <- t0
  if (is.null(to)) to <- t_stop
  from <- max(from, t0)
  to <- min(to, t_stop)
  if (!(to > from)) {
    stop("Tag id ", tag$id[1], ": the window [from, to] does not overlap its record (",
         .fmt_num(t0), " to ", .fmt_num(t_stop), ").", call. = FALSE)
  }
  times_in <- if (is.null(times)) numeric(0) else times[times >= t0 & times <= t_stop]

  ## the evaluation grid
  dt_max <- if (is.null(dt)) (t_stop - t0) / 200 else dt
  pts <- c(t0, t_obs, unlist(lapply(bins, function(z) c(z$a, z$b))), t_stop,
           from, to, times_in)
  pts <- pts[pts >= t0 & pts <= t_stop]
  tg <- .time_grid(pts, dt_max, breaks)
  ts <- tg$ts
  K <- length(ts)
  near <- function(z) vapply(z, function(u) which.min(abs(ts - u)), integer(1))

  ## emission at each grid point (cells), NULL: none
  e_pt <- vector("list", K)
  for (j in rows) {
    k <- near(tag$t[j])
    e_pt[[k]] <- if (is.null(e_pt[[k]])) emit[[j]] else e_pt[[k]] * emit[[j]]
  }

  ## blocks: one step each, or a whole bin with its signed terms
  base_term <- list(list(ctx = ctx, gen = gen, sign = 1))
  blocks <- list()
  k <- 1L
  while (k < K) {
    d <- 0L
    for (q in seq_along(bins)) {
      if (abs(ts[k] - bins[[q]]$a) <= 1e-9 * max(1, abs(ts[k]))) d <- q
    }
    if (d > 0L) {
      k2 <- near(bins[[d]]$b)
      u <- bins[[d]]$units
      nS <- nrow(u)
      terms <- lapply(0:(2^nS - 1), function(m) {
        inA <- bitwAnd(m, 2^(seq_len(nS) - 1)) > 0
        ex <- u[!inA, , drop = FALSE]
        g <- det$sub(split(ex$k, as.character(ex$e)))
        list(ctx = g$ctx, gen = g$gen, sign = (-1)^sum(inA))
      })
      blocks[[length(blocks) + 1L]] <- list(k1 = k, k2 = k2, terms = terms)
      k <- k2
    } else {
      blocks[[length(blocks) + 1L]] <- list(k1 = k, k2 = k + 1L, terms = base_term)
      k <- k + 1L
    }
  }

  emit_full <- function(k) {
    e <- e_pt[[k]]
    if (is.null(e)) return(NULL)
    c(e, rep(0, n_abs))
  }
  zero_ev <- function(v) {
    if (length(ev_states) > 0L) v[ev_states] <- 0
    v
  }

  ## forward: alpha at the block ends (after their emission), and the terms'
  ## vectors inside multi-step blocks
  alpha <- matrix(0, N, K)
  a0 <- rep(0, N)
  a0[tag$ic[1]] <- 1
  alpha[, 1] <- a0
  inner_a <- vector("list", length(blocks))
  for (bb in seq_along(blocks)) {
    B <- blocks[[bb]]
    tot <- 0
    ia <- vector("list", length(B$terms))
    for (m in seq_along(B$terms)) {
      tm <- B$terms[[m]]
      v <- alpha[, B$k1]
      store <- matrix(0, N, B$k2 - B$k1 + 1L)
      store[, 1] <- v
      for (s in B$k1:(B$k2 - 1L)) {
        h <- ts[s + 1L] - ts[s]
        v <- zero_ev(.occ_step(tm$ctx, tm$gen$Q(ts[s], h), h, v, forward = TRUE))
        store[, s - B$k1 + 2L] <- v
      }
      ia[[m]] <- store
      tot <- tot + tm$sign * v
    }
    if (B$k2 - B$k1 > 1L) inner_a[[bb]] <- ia
    e <- emit_full(B$k2)
    if (!is.null(e)) tot <- tot * e
    sc <- sum(abs(tot))
    if (!(sc > 0)) {
      warning("Tag id ", tag$id[1], ": its data have probability zero under the ",
              "fitted model (at time ", .fmt_num(ts[B$k2]), "); no occupancy.",
              call. = FALSE)
      return(NULL)
    }
    alpha[, B$k2] <- tot / sc
  }

  ## backward, smoothing on the way: beta at each grid point is the
  ## probability of the data after it (its own emission excluded)
  term_vec <- if (trail) {
    v <- rep(1, N)
    v[ev_states] <- 0
    v
  } else rep(1, N)
  beta <- term_vec
  smooth <- matrix(0, nc, K)
  sm_full <- function(v) {
    v[!is.finite(v)] <- 0
    s <- sum(v)
    if (!(s > 0)) return(rep(0, nc))
    pmax(v[1:nc] / s, 0)
  }
  smooth[, K] <- sm_full(alpha[, K] * beta)
  for (bb in rev(seq_along(blocks))) {
    B <- blocks[[bb]]
    e <- emit_full(B$k2)
    b_end <- if (is.null(e)) beta else e * beta
    tot <- 0
    inner_s <- if (B$k2 - B$k1 > 1L) matrix(0, N, B$k2 - B$k1 - 1L) else NULL
    for (m in seq_along(B$terms)) {
      tm <- B$terms[[m]]
      v <- b_end
      for (s in (B$k2 - 1L):B$k1) {
        h <- ts[s + 1L] - ts[s]
        v <- .occ_step(tm$ctx, tm$gen$Q(ts[s], h), h, zero_ev(v), forward = FALSE)
        if (s > B$k1) {
          inner_s[, s - B$k1] <- inner_s[, s - B$k1] +
            tm$sign * inner_a[[bb]][[m]][, s - B$k1 + 1L] * v
        }
      }
      tot <- tot + tm$sign * v
    }
    sc <- max(abs(tot))
    beta <- if (sc > 0) tot / sc else tot
    if (!is.null(inner_s)) {
      for (s in seq_len(ncol(inner_s))) smooth[, B$k1 + s] <- sm_full(inner_s[, s])
    }
    smooth[, B$k1] <- sm_full(alpha[, B$k1] * beta)
  }

  ## summaries
  xc <- ctx$xygrid[, 1]
  yc <- ctx$xygrid[, 2]
  p_alive <- colSums(smooth)
  pa <- ifelse(p_alive > 0, p_alive, NA_real_)
  mx <- colSums(smooth * xc) / pa
  my <- colSums(smooth * yc) / pa
  sx <- sqrt(pmax(colSums(smooth * xc^2) / pa - mx^2, 0))
  sy <- sqrt(pmax(colSums(smooth * yc^2) / pa - my^2, 0))

  occ <- rep(0, nc)
  tol <- 1e-9 * pmax(1, abs(ts))
  for (s in seq_len(K - 1L)) {
    if (ts[s] >= from - tol[s] && ts[s + 1L] <= to + tol[s + 1L]) {
      occ <- occ + (ts[s + 1L] - ts[s]) * (smooth[, s] + smooth[, s + 1L]) / 2
    }
  }

  prob <- if (length(times_in) > 0L) {
    p <- smooth[, near(times_in), drop = FALSE]
    colnames(p) <- format(times_in)
    p
  } else NULL

  list(id = as.character(tag$id[1]),
       t0 = t0, t_stop = t_stop, from = from, to = to,
       track = data.frame(t = ts, p_alive = p_alive, mean_x = mx, mean_y = my,
                          sd_x = sx, sd_y = sy),
       occupancy = occ,
       prob = prob,
       times = times_in,
       obs = as.data.frame(tag))
}


## One step of the forward (v exp(dt Q)) or backward (exp(dt Q) v) pass, in
## plain numbers, with the matrix exponential of the likelihood
## (conf$ctmc_method; .ctmc_step() for the forward direction).
.occ_step <- function(ctx, Q, dt, v, forward = TRUE) {
  if (forward) return(as.numeric(.ctmc_step(ctx, Q, dt, v)))
  Mstar <- dt * Q
  if (identical(ctx$dat$ctmc_method, "expav")) {
    nmax <- if (is.null(ctx$dat$ctmc_nmax)) 2e9 else ctx$dat$ctmc_nmax
    out <- withCallingHandlers(
      RTMB::expAv(Mstar, v, transpose = FALSE, uniformization = TRUE,
                  tol = .ctmc_expav_tol, rescale_freq = 1, Nmax = nmax,
                  warn = FALSE, trace = FALSE),
      warning = function(w) {
        if (grepl("reduced to 'Nmax'", conditionMessage(w), fixed = TRUE))
          invokeRestart("muffleWarning")
      })
    return(as.numeric(out))
  }
  as.numeric(Matrix::expm(Mstar) %*% v)
}
