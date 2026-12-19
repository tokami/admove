## Main functions ---------------------------------------------------------------------

##' Group tags into release events for the CTMC engine
##'
##' @description
##' `set_release_events()` records which tags the CTMC engine may treat as one
##' release event. Tags released in the same place at the same time share a
##' single forward pass through the likelihood instead of repeating an identical
##' one each, which is where nearly all of the cost of a conventional-tag CTMC
##' fit sits.
##'
##' @param dat A data list of class `admove_data`, as produced by [setup_data()].
##' @param tag_types Tag types eligible for grouping, as the one-letter codes.
##'   Default `"c"` (mark-recapture).
##' @param t_tol Time tolerance for merging releases, in the model's time units
##'   (see [units_time()]). `0` (the default) merges only exactly simultaneous
##'   releases.
##' @param dist_tol Distance tolerance for merging releases, in the spatial
##'   units of the reference system (see [units_space()]). `0` (the default)
##'   merges only releases already in the same grid cell.
##' @param verbose Logical; if `TRUE`, informative messages may be printed.
##'
##' @details
##' Grouping is only valid for tags whose distribution is never conditioned on
##' an observation, i.e. tag types with `conf$do_update` set to `FALSE`. With
##' the default configuration that is mark-recapture tags: their position is a
##' pure forecast from release, so it depends on the release alone and every tag
##' released together follows the same trajectory. Archival and mark-resight
##' tags are updated at each observation and diverge immediately, so they are
##' never grouped whatever is set here. A model may mix both; the split is per
##' tag, not per model.
##'
##' **Calling this function is optional.** With the defaults
##' (`conf$ctmc_groups = "auto"`) the engine already groups exactly, on the
##' release cell and release time. It is needed only to widen the grouping with
##' `t_tol`/`dist_tol`, or to restrict `tag_types`.
##'
##' Exact grouping is free: it changes nothing but the arithmetic order, because
##' the tags really do share a trajectory. **Non-zero tolerances are an
##' approximation** — releases that differ are treated as if they did not, so
##' the likelihood changes. The function therefore warns, naming how many tags
##' were merged and the largest displacement it applied, so the size of the
##' approximation is visible rather than implied.
##'
##' What is stored is a policy, not a materialised grouping: [admove()] runs
##' [check_tags()] again, which can drop rows, recompute `ic` and rename ids, so
##' anything resolved earlier would go stale silently. Ids that cannot be found
##' at fit time fall back to exact grouping, with one message.
##'
##' @return
##' `dat` with a `release_events` element of class `"admove_release_events"`.
##'
##' @examples
##' dat <- set_release_events(skjepo$sim$dat)
##'
##' @export
set_release_events <- function(dat, tag_types = "c", t_tol = 0, dist_tol = 0,
                               verbose = TRUE) {

  .check_class(dat, "admove_data")

  if (!is.character(tag_types) || length(tag_types) == 0 ||
        !all(tag_types %in% c("d", "s", "c", "a"))) {
    stop("'tag_types' must be one or more of \"d\", \"s\", \"c\" and \"a\".",
         call. = FALSE)
  }
  .check_pos_or_zero <- function(v, nm) {
    if (!is.numeric(v) || length(v) != 1L || !is.finite(v) || v < 0) {
      stop("'", nm, "' must be a single finite number >= 0.", call. = FALSE)
    }
  }
  .check_pos_or_zero(t_tol, "t_tol")
  .check_pos_or_zero(dist_tol, "dist_tol")

  exact <- t_tol == 0 && dist_tol == 0
  keys <- NULL

  if (!exact) {

    tags <- dat$tags
    if (is.null(tags) || nrow(tags) == 0) {
      stop("'dat' holds no tags to group.", call. = FALSE)
    }
    rel <- do.call(rbind, lapply(split(tags, tags$id), function(z) z[1, ]))
    rel <- rel[as.character(rel$tag_type) %in% tag_types, , drop = FALSE]

    if (nrow(rel) > 0) {
      ## Greedy single pass in time order: each release joins the first open
      ## cluster within both tolerances, otherwise opens one. Order-dependent
      ## by construction, which is why the displacements are reported rather
      ## than assumed small.
      o <- order(rel$t)
      rel <- rel[o, , drop = FALSE]
      cl <- integer(nrow(rel))
      ct <- numeric(0); cx <- numeric(0); cy <- numeric(0)
      dmax <- 0; tmax <- 0
      for (k in seq_len(nrow(rel))) {
        hit <- 0L
        if (length(ct) > 0) {
          dt <- abs(rel$t[k] - ct)
          dd <- sqrt((rel$x[k] - cx)^2 + (rel$y[k] - cy)^2)
          ok <- which(dt <= t_tol & dd <= dist_tol)
          if (length(ok) > 0) {
            hit <- ok[which.min(dd[ok])]
            tmax <- max(tmax, dt[hit])
            dmax <- max(dmax, dd[hit])
          }
        }
        if (hit == 0L) {
          ct <- c(ct, rel$t[k]); cx <- c(cx, rel$x[k]); cy <- c(cy, rel$y[k])
          hit <- length(ct)
        }
        cl[k] <- hit
      }
      keys <- stats::setNames(paste0("re", cl), as.character(rel$id))

      nmerged <- sum(table(cl) > 1L)
      ntags_m <- sum(cl %in% as.integer(names(table(cl))[table(cl) > 1L]))
      if (nmerged > 0) {
        warning("set_release_events(): merged ", ntags_m, " tags into ",
                nmerged, " release event(s) that are not identical, moving ",
                "releases by up to ", signif(tmax, 3), " in time and ",
                signif(dmax, 3), " in distance. This changes the likelihood; ",
                "t_tol = 0 and dist_tol = 0 group only tags that really do ",
                "share a release.", call. = FALSE)
      }
    }
  }

  if (verbose && !any(tag_types %in% "c")) {
    message("tag_types does not include \"c\". With the default ",
            "conf$do_update, mark-recapture tags are the only ones that can ",
            "be grouped, so nothing will be.")
  }

  dat$release_events <- structure(list(tag_types = tag_types,
                                       t_tol = t_tol,
                                       dist_tol = dist_tol,
                                       exact = exact,
                                       keys = keys),
                                  class = "admove_release_events")
  return(dat)
}


##' @rdname print-admove
##' @method print admove_release_events
##' @export
print.admove_release_events <- function(x, ...) {
  cat("Release-event grouping for the CTMC engine\n")
  cat("  tag types :", paste(x$tag_types, collapse = ", "), "\n")
  if (isTRUE(x$exact)) {
    cat("  grouping  : exact (same release cell and time)\n")
  } else {
    cat("  grouping  : approximate, t_tol =", x$t_tol,
        " dist_tol =", x$dist_tol, "\n")
    cat("  tags mapped:", length(x$keys), "\n")
  }
  invisible(x)
}


## Internal functions ---------------------------------------------------------------------

## The CTMC engine of nll(), split into leaves so that the per-tag pass and
## the release-event pass can share them (.ctmc_generator, .ctmc_step,
## .ctmc_obs_dist) -- two loops evaluating the
## same model is a drift risk, and sharing the leaves is what contains it.
##
## Every function here re-declares the three RTMB overloads: they are local to
## the function that declares them, and R's JIT drops them otherwise. Leaving
## one out fails loudly, but only on a path a small fixture may not reach.


## The generator at dt = 1: the instantaneous rate matrix, mass-balanced.
##
## Every off-diagonal entry is exactly linear in dt -- the drift terms carry it
## as a factor, the diffusion as hD = D * dt, fill_inst_mat() applies either
## pos(v) = 0.5*(v + abs(v)) (positively homogeneous) or 0.5*v, and the diagonal
## is a row sum of those. So Mstar(slice, dt) == dt * Q(slice) and the step is
## applied in .ctmc_step() instead. Do not fold dt back in here: it is what
## makes the cache key the slice alone, and what makes a subdivided step exact.
## See dev/code_notes.org, "Caching the CTMC generator".
##
## Depends on the parameters and on t only through the covariate and spline
## slices t falls in -- never on the tag.
.ctmc_generator <- function(ctx, t, template) {

  "c" <- RTMB::ADoverload("c")
  "[<-" <- RTMB::ADoverload("[<-")
  "diag<-" <- RTMB::ADoverload("diag<-")

  dat <- ctx$dat
  nc <- ctx$nc
  xygrid <- ctx$xygrid
  nextTo <- ctx$nextTo
  next_dist <- ctx$next_dist
  ## effort module: absorbing states after the cells (see .eff_hazards())
  n_abs <- if (is.null(ctx$eff)) 0L else ctx$eff$n_abs

  ## Set to zero
  if (!is.null(template)) {
    Zstar <- Astar <- Dstar <- template
    Zstar@x[] <- Astar@x[] <- Dstar@x[] <- 0
  } else {
    Zstar <- Astar <- Dstar <- RTMB::matrix(0, nc + n_abs, nc + n_abs)
  }

  ## Scharfetter-Gummel: the rate of a link depends on drift and diffusion
  ## together (fill_sg_mat()), so the total drift goes in at once. Same rates
  ## as calc_mstar(), which must stay in step with this.
  if (identical(dat$drift_scheme, "sg")) {
    move <- 0
    if (dat$use_taxis) {
      move <- move + ctx$kappa * ctx$habi$tax$grad(xygrid, t)  ## distance / time
    }
    if (dat$use_transport) {
      move <- move + ctx$habi$transport$val(xygrid, t)  ## distance / time
    }
    if (!is.matrix(move)) move <- matrix(0, nc, 2)
    D <- exp(ctx$habi$dif$val(xygrid, t)) ## distance^2 / time
    ## no early return: the effort hazards and the mass balance below apply
    ## to SG as well
    Mstar <- fill_sg_mat(Dstar, move, D, nextTo, next_dist)
  } else {

    ## taxis
    if (dat$use_taxis) {
      move <- ctx$kappa * ctx$habi$tax$grad(xygrid, t)  ## distance / time
      Zstar <- fill_inst_mat(Zstar, move, nextTo, next_dist, dat$drift_scheme)
    }

    ## transport and constant drift
    if (dat$use_transport) {
      move <- ctx$habi$transport$val(xygrid, t)  ## distance / time
      Astar <- fill_inst_mat(Astar, move, nextTo, next_dist, dat$drift_scheme)
    }

    ## diffusion
    D <- exp(ctx$habi$dif$val(xygrid, t)) ## distance^2 / time
    for (k in 1:4) {
      j <- k + 1
      ind <- which(!is.na(nextTo[, j]))
      Dstar[cbind(ind, nextTo[ind, j])] <- D[ind] / next_dist[k]^2
      ## (distance^2 / time) / (distance^2) = 1 / time
    }

    ## Movement rates
    Mstar <- Zstar + Astar + Dstar
  }

  ## Competing risks (effort module), as rates at dt = 1 like the movement
  if (n_abs > 0L) Mstar <- .eff_hazards(Mstar, ctx$eff, t, nc)

  ## Mass balance; the absorbing states have empty rows
  Mstar[cbind(1:nc, 1:nc)] <- 0
  rs <- RTMB::rowSums(Mstar)
  if (n_abs > 0L) rs <- rs[1:nc]
  Mstar[cbind(1:nc, 1:nc)] <- -rs

  return(Mstar)
}


## Resolve the lattice / grouping mode. NULL-safe: a conf without the setting
## reaches nll() (admove() never calls check_conf()) and gets the default,
## "auto"; the per-tag lattice is always an explicit "off".
.ctmc_mode <- function(dat) {
  if (is.null(dat$ctmc_groups)) return("auto")
  return(dat$ctmc_groups)
}


## Every covariate, spline and flow slice boundary on the absolute time
## axis (transport: flow field times and season starts), so that
## no lattice step spans two slices and the generator is exactly constant
## within a step. That is what makes subdividing a step exact -- with Q constant,
## exp(Q*(a+b)) == exp(Q*a) %*% exp(Q*b) -- and hence what lets tags released
## together share one pass. See dev/code_notes.org, "The aligned CTMC lattice".
.ctmc_breaks <- function(dat) {

  ## effort slices (effort module); the capture rate is read per slice like
  ## the covariates, so its boundaries belong in the lattice as well
  br_eff <- if (isTRUE(dat$use_effort)) .effort_breaks(dat) else numeric(0)

  ## only the fields of a role (dat$roles, see .nll_data()); a field in no
  ## role must not cut the lattice. Without dat$roles, all fields.
  u <- .fields_in_use(dat)
  tv <- c(dat$time_cov[u$field], dat$time_spline[u$spline])
  seas <- c(dat$seasonal_cov[u$field], dat$seasonal_spline[u$spline])
  seas <- vapply(seq_along(tv), function(i) isTRUE(seas[i]), logical(1L))
  if (isTRUE(dat$use_transport)) {
    tv <- c(tv, unname(dat$time_flow[u$adv_comp]))
    ## time_flow holds u and v of each field; both carry the field's flag
    seas <- c(seas, vapply(u$adv_comp, function(k)
      isTRUE(dat$seasonal_flow[(k + 1L) %/% 2L]), logical(1L)))
    nsea_adv <- if (is.null(dat$n_seasons_transport)) 1L else dat$n_seasons_transport
    if (nsea_adv > 1L) {
      tv <- c(tv, list(.season_breaks(dat$period, nsea_adv)))
      seas <- c(seas, TRUE)
    }
  }
  if (length(tv) == 0) return(br_eff)

  ## nll() is handed the split() list, but this is also callable on the
  ## data.frame form setup_data() stores
  ## t_end: monitored tags are propagated past their last row (effort module)
  tt <- if (is.data.frame(dat$tags)) {
    c(dat$tags$t, dat$tags$t_end)
  } else {
    unlist(lapply(dat$tags, function(z) c(z$t, z$t_end)))
  }
  tt <- tt[is.finite(tt)]
  if (length(tt) == 0) return(br_eff)
  tmin <- min(tt)
  tmax <- max(tt)
  ## tags that were never recovered are propagated until the end of the
  ## effort data, beyond their last observation
  if (length(br_eff) > 0) tmax <- max(tmax, br_eff)

  per <- dat$period
  wrap <- !is.null(per) && length(per) == 1L && is.finite(per) && per > 0
  kseq <- if (wrap) floor(tmin / per):ceiling(tmax / per) else 0

  br <- numeric(0)
  any_seasonal <- FALSE
  for (i in seq_along(tv)) {
    v <- as.numeric(tv[[i]])
    if (length(v) == 0) next
    if (isTRUE(seas[i]) && wrap) {
      ## seasonal values are phases in [0, period): replicate them over the
      ## periods the tags span
      v <- as.numeric(outer(v, kseq * per, "+"))
      any_seasonal <- TRUE
    }
    br <- c(br, v)
  }

  ## t %% period is discontinuous at the period boundaries themselves, and
  ## seasonal_cov carries no guarantee that 0 is among its values
  if (any_seasonal) br <- c(br, kseq * per)

  br <- c(br, br_eff)
  br <- br[is.finite(br)]
  return(sort(unique(br)))
}


## The covariate and spline slice indices t falls in, plus the transport season
## and field slices, as one key. Taken from the habi objects themselves rather
## than from the breakpoints, so it cannot drift from what val()/grad() actually
## read. tax and dif can use different fields (conf$taxis, conf$diffusion), so
## both are in the key; transport has its own time axis and seasons and must be
## in it too. A slicing left out makes a generator from the wrong slice be
## reused silently.
.ctmc_slice_key <- function(habi, t) {
  key <- paste(base::c(if (!is.null(habi$tax)) habi$tax$slice(t), -1L,
                       habi$dif$slice(t)), collapse = ",")
  if (!is.null(habi$transport)) key <- paste0(key, "|", paste(habi$transport$slice(t), collapse = ","))
  key
}


## Memoise the dt = 1 generator on the slice t falls in.
##
## One cache per taping, and it must stay that way. A cached AD object holds
## handles into the tape that was active when it was built; replaying it under
## a different tape returns a silently wrong number -- no error, no warning.
## This is the same invariant the spline derivative tape depends on; see
## dev/code_notes.org, "Two invariants the cache depends on".
##
## The live trap here is that tmb_all <- c(dat, conf) is captured by the closure
## MakeADFun() tapes and persists across every obj$fn() call and every retape.
## Writing the cache into dat, into a package-level memo, or into anything else
## that outlives this call would therefore look like it works and be wrong.
.ctmc_gen_cache <- function(ctx, template) {

  cache <- new.env(parent = emptyenv())
  ## longest step taken with each slice's generator (plain numeric)
  dtmax <- new.env(parent = emptyenv())

  Qof <- function(t, dt) {
    key <- .ctmc_slice_key(ctx$habi, t)
    if (!is.null(ctx$eff)) key <- paste0(key, "|eff:", ctx$eff$key(t))
    dtmax[[key]] <- max(dtmax[[key]], dt)
    Q <- cache[[key]]
    if (!is.null(Q)) return(Q)
    Q <- .ctmc_generator(ctx, t, template)
    assign(key, Q, envir = cache)
    return(Q)
  }

  list(Q = Qof, env = cache, dtmax = dtmax)
}


## Exit rate times the longest step, per cell and cached slice. Its maximum is
## the uniformization rate RTMB::expAv() derives its term count from (the
## Gershgorin radius of dt * Q), so the post-fit check against conf$ctmc_nmax
## in admove() reads it. See dev/code_notes.org, "Cost, and what makes it
## expensive".
.ctmc_exit <- function(ctx, gen) {

  "c" <- RTMB::ADoverload("c")

  nc <- ctx$nc
  keys <- ls(gen$env)
  if (length(keys) == 0) return(0)
  ## a list first: RTMB's c() rejects NULL, so c(NULL, x) cannot accumulate
  out <- lapply(keys, function(key) {
    Q <- gen$env[[key]]
    -Q[cbind(1:nc, 1:nc)] * gen$dtmax[[key]]
  })
  return(do.call(c, out))
}


## Truncation tolerance passed to RTMB::expAv(). It bounds the probability mass
## lost per step, not the error in each cell, so RTMB's default 1e-8 leaves the
## log-probability of unlikely recapture cells, and with it the nll, visibly off
## (~1e-3 against expm on the test fixtures). See dev/code_notes.org,
## "Truncation tolerance".
.ctmc_expav_tol <- 1e-14


## Warn when the terms expAv needs at rate rho (same rule as RTMB) reach the cap.
.check_ctmc_nmax_binds <- function(rho, nmax) {
  need <- stats::qpois(.ctmc_expav_tol, rho, lower.tail = FALSE)
  if (need >= nmax) {
    warning("conf$ctmc_nmax = ", nmax, " binds at the estimates: the largest ",
            "exit rate x step is ", signif(rho, 3), ", which needs ", need,
            " uniformization terms. The matrix exponential is truncated, so ",
            "the likelihood and the estimates are wrong; raise ctmc_nmax.",
            call. = FALSE)
  }
  return(invisible(need))
}


## Propagate the cell distribution over one step of length dt.
.ctmc_step <- function(ctx, Q, dt, last_dist) {

  "c" <- RTMB::ADoverload("c")
  "[<-" <- RTMB::ADoverload("[<-")

  ## counters is an environment, so this counts across the whole call
  ctx$counters$nstep <- ctx$counters$nstep + 1L

  Mstar <- dt * Q

  if (identical(ctx$dat$ctmc_method, "expav")) {

    ## ctmc_nmax caps the term count, which otherwise follows the stiffest cell
    ## of the grid and can exhaust memory on one steep optimiser trial step. A
    ## truncated series loses mass, so a capped step gets a worse nll and is
    ## rejected; the cap is only safe if it does not bind at the estimates,
    ## which admove() checks. See dev/code_notes.org, "Cost, and what makes it
    ## expensive".
    ## RTMB's own "reduced to 'Nmax'" warning is muffled: it fires once per
    ## capped step, and the post-fit check is the one that matters.
    nmax <- if (is.null(ctx$dat$ctmc_nmax)) 2e9 else ctx$dat$ctmc_nmax
    pred_dist <- withCallingHandlers(
      as.vector(RTMB::expAv(Mstar,
                            last_dist,
                            transpose = TRUE,
                            uniformization = TRUE,
                            tol = .ctmc_expav_tol,
                            rescale_freq = 1,
                            Nmax = nmax,
                            warn = FALSE,
                            trace = FALSE)),
      warning = function(w) {
        if (grepl("reduced to 'Nmax'", conditionMessage(w), fixed = TRUE))
          invokeRestart("muffleWarning")
      })

  } else {

    M <- Matrix::expm(Mstar)
    pred_dist <- as.vector(RTMB::matrix(last_dist, 1, length(last_dist)) %*% M)

  }

  return(pred_dist)
}


## One step with the competing risks of the effort module: the cells are
## augmented by the absorbing states, the survivors renormalised. `s` is the
## probability of surviving the step (for a tag monitored by detection effort:
## surviving it undetected), `rec` that of a reported capture in it and `det`
## that of a detection (all given alive and undetected at its start).
.ctmc_step_eff <- function(ctx, Q, dt, last_dist) {

  "c" <- RTMB::ADoverload("c")
  "[<-" <- RTMB::ADoverload("[<-")

  nc <- ctx$nc
  eff <- ctx$eff
  v <- .ctmc_step(ctx, Q, dt, c(last_dist, rep(0, eff$n_abs)))
  alive <- v[1:nc]
  s <- sum(alive)
  rec <- if (length(eff$cap) > 0) sum(v[nc + eff$cap]) else 0
  det <- if (isTRUE(eff$monitor)) sum(v[nc + eff$det]) else 0
  list(dist = alive / s, s = s, rec = rec, det = det)
}


## The context and generator cache of the tags monitored by detection effort
## (see .eff_monitored()), or NULL without detection effort. Built next to the
## main ones; .ctmc_tag_pass() switches to them for a monitored tag. Never one
## cache for both: the unmonitored tags would lose mass into the detection
## states and the nll would stay finite.
.ctmc_det_ctx <- function(ctx, template) {
  if (is.null(ctx$eff)) return(NULL)
  eff_det <- .eff_monitored(ctx$eff)
  if (is.null(eff_det)) return(NULL)
  cd <- ctx
  cd$det <- NULL
  cd$eff <- eff_det

  ## binned detections: generators whose killers leave out some deployments
  ## (`excl`: per detection type, as.character(e), the deployment indices),
  ## each with its own context and cache, made on first use
  subs <- new.env(parent = emptyenv())
  sub <- function(excl) {
    sig <- .det_excl_sig(excl)
    g <- subs[[sig]]
    if (!is.null(g)) return(g)
    es <- eff_det
    es$excl <- excl
    key0 <- eff_det$key
    es$key <- function(tt) paste0("x", sig, "|", key0(tt))
    cs <- cd
    cs$eff <- es
    g <- list(ctx = cs, gen = .ctmc_gen_cache(cs, template))
    assign(sig, g, envir = subs)
    g
  }

  list(ctx = cd, gen = .ctmc_gen_cache(cd, template), sub = sub, subs = subs)
}


## Cache signature of a set of left-out deployments (see .ctmc_det_ctx())
.det_excl_sig <- function(excl) {
  if (length(excl) == 0) return("{}")
  parts <- unlist(lapply(names(excl), function(e) {
    if (length(excl[[e]]) == 0) return(character(0))
    paste0(e, ":", sort(excl[[e]]))
  }))
  paste0("{", paste(sort(parts), collapse = ","), "}")
}


## The distribution one observation row is scored against: an exact-cell
## indicator, or the cell-integrated normal when that row carries observation
## error. Depends on the row only, never on the tag's history, which is what
## lets members of a release event be scored off one shared forward pass.
.ctmc_obs_dist <- function(ctx, tag, ind_obs_j, ind_tt, ev, last_ev) {

  "c" <- RTMB::ADoverload("c")
  "[<-" <- RTMB::ADoverload("[<-")

  dat <- ctx$dat
  xygrid <- ctx$xygrid
  cs <- ctx$cs
  sdO <- ctx$sdO

  ## default
  this_dist <- rep(0, nrow(xygrid))
  this_dist[tag$ic[ind_obs_j]] <- 1

  ## obs uncertainty
  ## see the note in the KF branch: "all but the last observation" is
  ## a comparison against the last observation event, not against the
  ## number of integration time points
  if ((dat$obs_var_type[ind_tt] == 1 && ev[ind_obs_j] != last_ev) ||
        dat$obs_var_type[ind_tt] == 2 ||
        dat$obs_var_type[ind_tt] == 3) {

    xLo <- xygrid[,1] - cs[1] / 2
    xUp <- xygrid[,1] + cs[1] / 2
    yLo <- xygrid[,2] - cs[2] / 2
    yUp <- xygrid[,2] + cs[2] / 2

    xObs <- tag$x[ind_obs_j]
    yObs <- tag$y[ind_obs_j]
    if (dat$obs_var_type[ind_tt] == 3) {
      sdx <- tag$sdx[ind_obs_j]
      sdy <- tag$sdy[ind_obs_j]
    } else {
      sdx <- sdO[1,ind_tt]
      sdy <- sdO[2,ind_tt]
    }
    px <- RTMB::pnorm(xUp, mean = xObs, sd = sdx) -
      RTMB::pnorm(xLo, mean = xObs, sd = sdx)
    py <- RTMB::pnorm(yUp, mean = yObs, sd = sdy) -
      RTMB::pnorm(yLo, mean = yObs, sd = sdy)
    pxy <- px * py
    pxy <- pxy / sum(pxy)

    if (all(!is.na(pxy))) {
      this_dist <- pxy
    }
  }

  return(this_dist)
}


## Tag types eligible for release-event grouping. Only a policy, so it stays
## correct across check_tags(), which runs inside admove() and can drop rows,
## recompute ic and rename ids -- anything materialised earlier goes stale
## silently.
.ctmc_group_types <- function(dat) {
  re <- dat$release_events
  if (!is.null(re) && !is.null(re$tag_types)) return(re$tag_types)
  return("c")
}


## The release-event key of tag i, or NULL when the tag cannot share a pass.
##
## A tag is groupable only if its distribution is never conditioned on an
## observation: one update and its state leaves its group-mates', so the shared
## pass is invalid from that point on. That is a property of the tag TYPE via
## conf$do_update, tested over every row rather than row 1.
.ctmc_groupable <- function(ctx, i) {

  dat <- ctx$dat
  tag <- dat$tags[[i]]

  if (nrow(tag) < 2L) return(NULL)

  ## a deactivated or unlocated release makes the whole tag a no-op or an
  ## error in the per-tag pass; leave both there, unchanged
  if (isTRUE(tag$use[1] == 0)) return(NULL)
  if (is.na(tag$ic[1])) return(NULL)

  tt <- as.integer(tag$tag_type)
  if (any(is.na(tt))) return(NULL)

  ## %in% FALSE is NA-safe: an out-of-range tag type gives NA and is not
  ## grouped, which is the safe direction
  if (!all(dat$do_update[tt] %in% FALSE)) return(NULL)

  if (!all(as.character(tag$tag_type) %in% .ctmc_group_types(dat))) return(NULL)

  ## a tag with a single distinct time has nothing to propagate
  if (length(unique(tag$t)) < 2L) return(NULL)

  ## the lattice is the union of the members' times and the slice boundaries,
  ## split by the global min_dt, so members need only share release and cell
  re <- dat$release_events
  if (!is.null(re) && !is.null(re$keys)) {
    k <- re$keys[[as.character(tag$id[1])]]
    if (!is.null(k)) return(k)
  }

  return(paste(tag$ic[1],
               format(tag$t[1], digits = 15)))
}


## Split the tags into release events and everything else. Exact by default:
## same release cell, same release time, same dt_min.
.ctmc_partition <- function(ctx) {

  ntags <- length(ctx$dat$tags)

  keys <- vapply(seq_len(ntags), function(i) {
    k <- .ctmc_groupable(ctx, i)
    if (is.null(k)) NA_character_ else k
  }, character(1))

  singles <- which(is.na(keys))
  groups <- list()

  ok <- which(!is.na(keys))
  if (length(ok) > 0) {
    for (m in split(ok, keys[ok])) {
      ## a group of one costs exactly what the per-tag pass costs
      if (length(m) < 2L) {
        singles <- c(singles, m)
      } else {
        groups[[length(groups) + 1L]] <- list(members = m)
      }
    }
  }

  return(list(groups = groups, singles = sort(singles)))
}


## One tag, propagated on its own lattice. The reference implementation: the
## release-event pass must reproduce it exactly for the tags it takes over.
.ctmc_tag_pass <- function(ctx, i, loglik_tags, gen, time_mode, breaks,
                           record = NULL) {

  "c" <- RTMB::ADoverload("c")
  "[<-" <- RTMB::ADoverload("[<-")

  dat <- ctx$dat
  tag <- dat$tags[[i]]
  ## a tag monitored by detection effort steps with the generator whose
  ## detection states are filled (non-detection between its rows)
  if (!is.null(ctx$det) && .eff_is_monitored(tag)) {
    ## binned detections (conf$detection_bin): a pass of their own
    if (!is.null(dat[["det_bin"]]) &&
          any(vapply(seq_len(nrow(tag)), function(j) {
            j > 1L && tag$use[j] == 1 && .eff_is_det_row(ctx$det$ctx$eff, tag, j)
          }, logical(1)))) {
      return(.ctmc_tag_pass_binned(ctx$det, i, loglik_tags, time_mode, breaks, record))
    }
    gen <- ctx$det$gen
    ctx <- ctx$det$ctx
  }
  ## effort module: survival and the terminal capture or end-cause term. Only
  ## when the likelihood builds ctx; tag_predictions() propagates movement only.
  eff <- ctx$eff
  mon <- !is.null(eff) && isTRUE(eff$monitor)

  ## ambiguous final observation -- see the KF branch above
  ev <- .tag_events(tag)
  last_ev <- max(ev)
  amb <- sum(ev == last_ev) > 1L
  amb_lw <- NULL

  ## a monitored tag not detected after its last row until t_end (set by
  ## .prep_effort_model() only then; a never-detected tag has its release only)
  t_last <- max(tag$t)
  trail <- mon && !is.null(tag$t_end) && isTRUE(tag$t_end[1] > t_last)
  t_grid <- if (trail) c(tag$t, tag$t_end[1]) else tag$t

  ## unique(): candidate positions may share a time
  if (length(unique(t_grid)) < 2L) return(loglik_tags)

  out <- .ctmc_grid(t_grid, dat, breaks, time_mode)

  ts <- out$ts
  dts <- out$dts
  nts <- out$nts
  observed <- out$observed
  if (trail) observed <- observed[-length(observed)]
  if (length(observed) == 0 && !trail) return(loglik_tags)

  ind_tag_type <- as.integer(tag$tag_type)

  if (tag$use[1] == 0) return(loglik_tags)

  ## Distribution probability
  last_dist <- rep(0, ctx$nc)
  last_dist[tag$ic[1]] <- 1

  if (nts < 2) stop("Something went wrong (nts < 2).")

  ## survival (and non-detection) from release; under recapture conditioning
  ## only the non-detections of a monitored tag, without the release terms
  if (!is.null(eff)) logS <- if (eff$release_cond) eff$log_init else 0
  ## after the last row: cumulative probability of an observed event
  ## (detection or reported capture) given alive at t_last, and the survival
  ## from t_last
  C_tr <- 0
  logS_tr <- 0
  tol_tr <- 1e-9 * max(1, abs(t_last))

  ## tag_predictions() reads the distributions off this same pass, so that what
  ## it shows is what the likelihood scores. Plain numeric only: nll() never
  ## passes 'record', and nothing recorded may feed back into the likelihood.
  if (!is.null(record)) {
    record$ts <- ts
    record$dist <- vector("list", nrow(tag))
  }

  ## Loop over time
  for (t in 2:nts) {

    dt <- dts[t-1]

    ## dist prob after move
    if (is.null(eff)) {
      pred_dist <- .ctmc_step(ctx, gen$Q(ts[t-1], dt), dt, last_dist)
    } else {
      st <- .ctmc_step_eff(ctx, gen$Q(ts[t-1], dt), dt, last_dist)
      pred_dist <- st$dist
      if (trail && eff$release_cond && ts[t-1] >= t_last - tol_tr) {
        C_tr <- C_tr + exp(logS_tr) * (st$rec + st$det)
        logS_tr <- logS_tr + log(st$s)
      } else if (eff$release_cond) {
        logS <- logS + log(st$s)
      } else if (mon) {
        ## no detection, given survival (the survival itself cancels)
        logS <- logS + log(st$s) - log(st$s + st$det)
      }
    }

    if (t %in% observed) {

      ind_obs <- which(observed == t) + 1

      ## the distribution each of these rows is scored against: before its
      ## update, without observation error
      if (!is.null(record)) record$dist[ind_obs] <- list(pred_dist)

      ## multiple observation in same time
      for (j in seq_along(ind_obs)) {
        ind_obs_j <- ind_obs[j]
        ind_tt <- ind_tag_type[ind_obs_j]

        if (is.na(tag$ic[ind_obs_j]) || tag$use[ind_obs_j] == 0) {
          last_dist <- pred_dist
          next()
        }

        this_dist <- .ctmc_obs_dist(ctx, tag, ind_obs_j, ind_tt, ev, last_ev)

        ## a detection by detection effort: weighted by the detection rate,
        ## of its detector (kernel instead of the position) or of the field
        if (mon && .eff_is_det_row(eff, tag, ind_obs_j)) {
          r <- tag$.det[ind_obs_j]
          w <- eff$det_w(tag$.e[ind_obs_j], r, ts[t])
          this_dist <- if (r > 0L) w else this_dist * w
        }

        update_dist <- pred_dist * this_dist

        ## log-density of the observation; for the final observation with
        ## effort it includes the capture or end-cause term
        if (!is.null(eff) && ev[ind_obs_j] == last_ev) {
          l_obs <- .eff_terminal_ctmc(eff, tag, ind_obs_j, pred_dist, this_dist, ts[t])
        } else {
          l_obs <- log(sum(update_dist))
        }

        if (amb && ev[ind_obs_j] == last_ev) {

          ## mixture over the candidate positions; no update, exactly as in
          ## the KF branch (the ambiguous event is the last one)
          term <- log(tag$prob[ind_obs_j]) + l_obs
          amb_lw <- if (is.null(amb_lw)) term else c(amb_lw, term)
          last_dist <- pred_dist

        } else {

          ## likelihood
          loglik_tags[i] <- loglik_tags[i] + l_obs

          ## update
          if (isTRUE(dat$do_update[ind_tt])) {
            last_dist <- update_dist / sum(update_dist)
          } else {
            last_dist <- pred_dist
          }
        }
      }
    } else {
      last_dist <- pred_dist
    }
  }

  ## log sum_k prob_k * density_k, accumulated stably (see .logsumexp_ad)
  if (amb && !is.null(amb_lw)) {
    loglik_tags[i] <- loglik_tags[i] + .logsumexp_ad(amb_lw)
  }

  ## survival from release to the final observation (with detection effort
  ## also the non-detections in between)
  if (!is.null(eff) && (eff$release_cond || mon)) {
    if (trail && eff$release_cond) {
      ## never detected: the release terms are part of the non-detection
      ## (dead or tagless from the start is not detected either)
      if (length(observed) == 0) {
        loglik_tags[i] <- loglik_tags[i] + log1p(-exp(logS) * C_tr)
      } else {
        loglik_tags[i] <- loglik_tags[i] + logS + log1p(-C_tr)
      }
    } else {
      loglik_tags[i] <- loglik_tags[i] + logS
    }
  }

  return(loglik_tags)
}


## log(x) with a smooth floor at about eps: eps * log(1 + exp(x / eps)),
## identity (value and derivative) for x >> eps, positive for x <= 0. For
## the round-off of the inclusion-exclusion sums of .ctmc_tag_pass_binned():
## eps must stay well above that round-off and well below any real bin
## probability.
.det_bin_floor <- 1e-10
.log_floor_ad <- function(x, eps) {
  log(eps) + log(RTMB::logspace_add(0 * x, x / eps))
}


## A monitored tag with binned detections (conf$detection_bin): one signed
## propagation per subset of the bin's detectors (inclusion-exclusion). The
## signed sums cancel to the bin's probability, so it can round to zero or
## below: every log() of one goes through .log_floor_ad(), never log().
## Must give the same terms as .ctmc_tag_pass() outside the detection bins
## (tested).
.ctmc_tag_pass_binned <- function(det, i, loglik_tags, time_mode, breaks,
                                  record = NULL) {

  "c" <- RTMB::ADoverload("c")
  "[<-" <- RTMB::ADoverload("[<-")

  ctx <- det$ctx
  gen <- det$gen
  dat <- ctx$dat
  eff <- ctx$eff
  tag <- dat$tags[[i]]
  nc <- ctx$nc
  ne <- eff$ne
  n <- nrow(tag)

  if (tag$use[1] == 0) return(loglik_tags)

  is_det <- vapply(seq_len(n), function(j) {
    j > 1L && tag$use[j] == 1 && .eff_is_det_row(eff, tag, j)
  }, logical(1))
  ## a last row that is not a detection ends the record (a capture, or a
  ## position without effort, after which a scheduled tag is still monitored)
  ## several rows of that last event: candidate positions (tag$prob), a
  ## mixture as in .ctmc_tag_pass(), without an update
  ev <- .tag_events(tag)
  term_js <- if (n > 1L && !is_det[n] && tag$use[n] == 1) {
    which(ev == max(ev) & !is_det & tag$use == 1 & seq_len(n) > 1L)
  } else integer(0)
  term_j <- if (length(term_js) > 0) term_js[length(term_js)] else 0L
  amb <- length(term_js) > 1L
  if (amb && length(unique(tag$t[term_js])) > 1L) {
    stop("Tag id ", tag$id[1], ": the candidate positions of the last event must ",
         "share one time.", call. = FALSE)
  }
  upd <- isTRUE(dat$do_update[as.integer(tag$tag_type[1])])
  mid <- setdiff(seq_len(n)[-1], c(which(is_det), term_js))
  if (length(mid) > 0 && any(tag$use[mid] == 1)) {
    stop("Tag id ", tag$id[1], ": with conf$detection_bin, the rows of a monitored ",
         "tag are its release, its detections and possibly a final capture.",
         call. = FALSE)
  }
  if (term_j == 0L && tag$.end_cause[1] != 0L) {
    stop("Tag id ", tag$id[1], ": with conf$detection_bin, an end cause other than ",
         "\"scheduled\" needs its own last row.", call. = FALSE)
  }

  ## the bins with detections, clipped to the release and the end of the record
  w <- dat[["det_bin"]]
  o <- dat$det_bin_origin
  jd <- which(is_det)
  bins <- .det_bin_index(tag$t[jd], w, o)
  ub <- sort(unique(bins))
  nd <- length(ub)
  t0 <- tag$t[1]
  t_end <- if (is.null(tag$t_end)) NA_real_ else tag$t_end[1]
  t_stop <- if (term_j > 0L) tag$t[term_j] else if (!is.na(t_end)) t_end else Inf
  a <- pmax(o + ub * w, t0)
  b <- pmin(o + (ub + 1) * w, t_stop)
  units <- vector("list", nd)
  for (d in seq_len(nd)) {
    jj <- jd[bins == ub[d]]
    b[d] <- max(b[d], tag$t[jj])
    if (!(b[d] > a[d])) {
      stop("Tag id ", tag$id[1], ": a detection bin of zero length (detection at ",
           "the release or the end of the record).", call. = FALSE)
    }
    u <- unique(data.frame(e = tag$.e[jj], k = tag$.det[jj]))
    units[[d]] <- u
  }
  ## no detection after the last row until t_end
  t_after <- if (term_j > 0L) t_stop else if (nd > 0L) b[nd] else t0
  trail <- tag$.end_cause[1] == 0L && !is.na(t_end) && t_end > t_after

  pts <- sort(unique(c(t0, a, b, if (term_j > 0L) t_stop, if (trail) t_end)))
  out <- .ctmc_grid(pts, dat, breaks, time_mode)
  ts <- out$ts
  dts <- out$dts
  nts <- out$nts
  near <- function(tt) vapply(tt, function(z) which.min(abs(ts - z)), integer(1))
  ia <- near(a)
  ib <- near(b)
  i_term <- if (term_j > 0L) near(t_stop) else 0L
  i_last <- if (term_j > 0L) i_term else if (nd > 0L) ib[nd] else 1L

  if (!is.null(record)) {
    record$ts <- ts
    record$dist <- vector("list", n)
  }

  dist <- rep(0, nc)
  dist[tag$ic[1]] <- 1
  logS <- if (eff$release_cond) eff$log_init else 0
  C_tr <- 0
  logS_tr <- 0
  last_W <- NULL
  last_D <- NULL
  last_eps <- NULL

  ## the bin in progress: one propagated vector per subset A, its dead mass
  ## (mortality, tag loss, unreported capture: not observed), the detection
  ## mass of A = {} (recapture conditioning)
  vs <- NULL
  ds <- NULL
  sg <- NULL
  gs <- NULL
  dd <- 0

  for (k in 2:nts) {

    dt <- dts[k - 1]
    tp <- ts[k - 1]
    d <- which(ia <= k - 1L & k - 1L < ib)

    if (length(d) == 1L) {

      if (k - 1L == ia[d]) {
        u <- units[[d]]
        nS <- nrow(u)
        m_all <- 0:(2^nS - 1)
        gs <- vector("list", length(m_all))
        sg <- numeric(length(m_all))
        vs <- vector("list", length(m_all))
        ds <- vector("list", length(m_all))
        for (m in seq_along(m_all)) {
          inA <- bitwAnd(m_all[m], 2^(seq_len(nS) - 1)) > 0
          ex <- u[!inA, , drop = FALSE]
          excl <- split(ex$k, as.character(ex$e))
          gs[[m]] <- det$sub(excl)
          sg[m] <- (-1)^sum(inA)
          vs[[m]] <- dist
          ds[[m]] <- 0
        }
        dd <- 0
        if (!is.null(record)) record$dist[jd[bins == ub[d]]] <- list(dist)
      }

      for (m in seq_along(vs)) {
        g <- gs[[m]]
        v <- .ctmc_step(g$ctx, g$gen$Q(tp, dt), dt, c(vs[[m]], rep(0, eff$n_abs)))
        vs[[m]] <- v[1:nc]
        ds[[m]] <- ds[[m]] + v[nc + ne + 1L] + v[nc + ne + 2L] + v[nc + ne + 3L]
        if (m == 1L) dd <- dd + sum(v[nc + eff$det])
      }

      if (k == ib[d]) {
        wv <- sg[1] * vs[[1]]
        wd <- sg[1] * ds[[1]]
        if (length(vs) > 1L) {
          for (m in 2:length(vs)) {
            wv <- wv + sg[m] * vs[[m]]
            wd <- wd + sg[m] * ds[[m]]
          }
        }
        W <- sum(wv)
        ## round-off scale: the largest term (A = {}, the fewest killers)
        eps <- .det_bin_floor * (sum(vs[[1]]) + ds[[1]])
        lW <- .log_floor_ad(W, eps)
        if (eff$release_cond) {
          if (d == nd && term_j == 0L) {
            last_W <- W
            last_D <- wd
            last_eps <- eps
          } else {
            logS <- logS + lW
          }
        } else {
          ## given survival over the bin (approximately: the alive and detected
          ## mass of A = {})
          logS <- logS + lW - log(sum(vs[[1]]) + dd)
        }
        ## do_update = FALSE: the bin's detections do not condition the state,
        ## its non-detections by the other detectors do (as .ctmc_tag_pass())
        dist <- if (upd) wv / exp(lW) else vs[[1]] / sum(vs[[1]])
      }

    } else {

      st <- .ctmc_step_eff(ctx, gen$Q(tp, dt), dt, dist)
      if (trail && eff$release_cond && k - 1L >= i_last) {
        C_tr <- C_tr + exp(logS_tr) * (st$rec + st$det)
        logS_tr <- logS_tr + log(st$s)
      } else if (eff$release_cond) {
        logS <- logS + log(st$s)
      } else {
        logS <- logS + log(st$s) - log(st$s + st$det)
      }
      dist <- st$dist
    }

    if (term_j > 0L && k == i_term) {
      if (!is.null(record)) record$dist[term_js] <- list(dist)
      lw <- NULL
      for (j in term_js) {
        this_dist <- .ctmc_obs_dist(ctx, tag, j, as.integer(tag$tag_type[j]), ev, max(ev))
        term <- .eff_terminal_ctmc(eff, tag, j, dist, this_dist, ts[k])
        if (amb) term <- log(tag$prob[j]) + term
        lw <- if (is.null(lw)) term else c(lw, term)
      }
      loglik_tags[i] <- loglik_tags[i] + .logsumexp_ad(lw)
      if (trail && upd && !amb) {
        dist <- dist * this_dist
        dist <- dist / sum(dist)
      }
    }
  }

  ## the last bin: the event, then (alive) no observation until t_end or
  ## (dead, tagless) none at all
  if (!is.null(last_W)) {
    logS <- logS + .log_floor_ad(last_D + last_W * (1 - C_tr), last_eps)
  } else if (trail && eff$release_cond) {
    ## a last row that is not a detection: alive then, no observation after
    logS <- logS + log1p(-C_tr)
  }
  loglik_tags[i] <- loglik_tags[i] + logS

  return(loglik_tags)
}


## One release group of the effort module (see .make_release_groups()): tags
## never updated between release and recovery, and tags never recovered, share
## one pass. Survival and the cumulative probability of a reported recovery are
## carried along; every recovery adds its capture term, every non-recovered tag
## the probability of no reported recovery until its end of observation.
## Returns the group's log-likelihood.
.ctmc_effort_group_pass <- function(ctx, grp, gen) {

  "c" <- RTMB::ADoverload("c")
  "[<-" <- RTMB::ADoverload("[<-")

  dat <- ctx$dat
  eff <- ctx$eff
  ts <- grp$ts
  dts <- grp$dts
  rec <- grp$rec
  rec_lw <- list()
  ll <- 0

  logS <- eff$log_init
  C <- 0

  last_dist <- rep(0, ctx$nc)
  last_dist[grp$ic0] <- 1

  for (k in 2:grp$nts) {

    st <- .ctmc_step_eff(ctx, gen$Q(ts[k-1], dts[k-1]), dts[k-1], last_dist)
    if (eff$release_cond) {
      C <- C + exp(logS) * st$rec
      logS <- logS + log(st$s)
    }
    last_dist <- st$dist

    ## tags never recovered whose observation ends here
    if (eff$release_cond && grp$nonrec_n[k] > 0) {
      ll <- ll + grp$nonrec_n[k] * log1p(-C)
    }

    ## recoveries (and candidate recoveries) at this time
    if (!is.null(rec)) {
      for (r in which(rec$k == k)) {

        tag <- dat$tags[[rec$ti[r]]]
        j <- rec$row[r]
        e <- rec$e[r]
        ev <- .tag_events(tag)
        this_dist <- .ctmc_obs_dist(ctx, tag, j, rec$tt[r], ev, max(ev))
        ## e = 0: effort type unknown, caught by any type
        if (eff$release_cond) {
          lterm <- logS + log(sum(last_dist * this_dist * .eff_F_pick(eff, eff$F_cells(ts[k]), e, TRUE)))
        } else {
          Fe <- .eff_F_pick(eff, eff$F_cells(ts[k]), e, FALSE)
          lterm <- log(sum(last_dist * this_dist * Fe)) - log(sum(last_dist * Fe))
        }

        key <- as.character(rec$ti[r])
        term <- log(rec$prob[r]) + lterm
        rec_lw[[key]] <- if (is.null(rec_lw[[key]])) term else c(rec_lw[[key]], term)
      }
    }
  }

  for (key in names(rec_lw)) {
    ll <- ll + .logsumexp_ad(rec_lw[[key]])
  }

  return(ll)
}


## One release event: a single forward pass serving every member.
##
## Valid only because no member is ever updated (.ctmc_groupable()), so the
## distribution depends on the release alone and each member just reads its own
## likelihood off the shared trajectory at its own observation times.
##
## The lattice is built from the UNION of the members' observation times, so it
## refines the lattice each member would get alone. That refinement is exact
## rather than approximate only because the lattice is aligned to the slice
## boundaries: with Q constant across a step, exp(Q*(a+b)) == exp(Q*a) exp(Q*b).
## See dev/code_notes.org, "The aligned CTMC lattice".
.ctmc_event_pass <- function(ctx, grp, loglik_tags, gen, time_mode, breaks) {

  "c" <- RTMB::ADoverload("c")
  "[<-" <- RTMB::ADoverload("[<-")

  dat <- ctx$dat
  members <- grp$members
  nm <- length(members)

  ## per-member bookkeeping, all off the tape
  info <- lapply(members, function(i) {
    tg <- dat$tags[[i]]
    ev <- .tag_events(tg)
    list(tag = tg, ev = ev, last_ev = max(ev),
         amb = sum(ev == max(ev)) > 1L,
         tt = as.integer(tg$tag_type))
  })

  first <- info[[1]]$tag

  ## the union of every member's times: the shared lattice
  t_all <- sort(unique(unlist(lapply(info, function(z) z$tag$t))))

  out <- .ctmc_grid(t_all, dat, breaks, time_mode)

  ts <- out$ts
  dts <- out$dts
  nts <- out$nts
  if (nts < 2) stop("Something went wrong (nts < 2).")

  ## Which rows are scored at which lattice index. Sorted by (k, member, row)
  ## so the floating-point summation order is reproducible.
  obs <- list()
  for (m in seq_len(nm)) {
    tg <- info[[m]]$tag
    for (r in seq_len(nrow(tg))[-1]) {
      obs[[length(obs) + 1L]] <- c(k = which.min(abs(ts - tg$t[r])),
                                   m = m, r = r)
    }
  }
  obs <- do.call(rbind, obs)
  obs <- obs[order(obs[, "k"], obs[, "m"], obs[, "r"]), , drop = FALSE]

  by_k <- vector("list", nts)
  for (q in seq_len(nrow(obs))) {
    kk <- obs[q, "k"]
    by_k[[kk]] <- c(by_k[[kk]], q)
  }

  ## Distribution probability
  last_dist <- rep(0, ctx$nc)
  last_dist[first$ic[1]] <- 1

  ## one slot per member: a shared vector would pool the mixtures across
  ## members and give a finite, plausible, wrong likelihood
  amb_lw <- vector("list", nm)

  for (t in 2:nts) {

    ## dist prob after move
    pred_dist <- .ctmc_step(ctx, gen$Q(ts[t-1], dts[t-1]), dts[t-1], last_dist)

    for (q in by_k[[t]]) {

      m <- obs[q, "m"]
      r <- obs[q, "r"]
      z <- info[[m]]
      tg <- z$tag
      ind_tt <- z$tt[r]

      if (is.na(tg$ic[r]) || tg$use[r] == 0) next()

      this_dist <- .ctmc_obs_dist(ctx, tg, r, ind_tt, z$ev, z$last_ev)

      update_dist <- pred_dist * this_dist

      if (z$amb && z$ev[r] == z$last_ev) {

        ## mixture over the candidate positions; no update, exactly as in
        ## the per-tag pass
        term <- log(tg$prob[r]) + log(sum(update_dist))
        amb_lw[[m]] <- if (is.null(amb_lw[[m]])) term else c(amb_lw[[m]], term)

      } else {

        ## straight into the member's own entry: identical to the statement in
        ## .ctmc_tag_pass(), so there is no index mapping to get wrong
        loglik_tags[members[m]] <- loglik_tags[members[m]] +
          log(sum(update_dist))
      }
    }

    ## never updated: groupability guarantees no member conditions the state
    last_dist <- pred_dist
  }

  ## log sum_k prob_k * density_k, accumulated stably (see .logsumexp_ad)
  for (m in seq_len(nm)) {
    if (info[[m]]$amb && !is.null(amb_lw[[m]])) {
      loglik_tags[members[m]] <- loglik_tags[members[m]] +
        .logsumexp_ad(amb_lw[[m]])
    }
  }

  return(loglik_tags)
}


## The CTMC context of nll(), rebuilt from a fit's estimates in plain numbers,
## with its generator cache: what tag_predictions() and release_predictions()
## step with. `tmb_all` is .nll_data() of the fit, possibly edited (e.g.
## do_update switched off). Must build the same pieces as the ctx in nll().
## With effort = TRUE also the effort module (ctx$eff, absorbing states), as
## nll() builds it; `tmb_all` must then come from .nll_data_effort().
.ctmc_ctx_from_fit <- function(fit, tmb_all, effort = FALSE) {

  grid <- fit$dat$grid
  if (is.null(grid)) {
    stop("The fit has no grid (fit$dat$grid), which the CTMC needs.",
         call. = FALSE)
  }
  par_est <- get_par_est(fit$par, fit$map, fit$opt)
  nextTo <- get_neighbours(grid)
  ctx <- list(dat = tmb_all,
              nc = nrow(grid$xygrid),
              xygrid = grid$xygrid,
              cs = grid$cellsize,
              nextTo = nextTo,
              next_dist = .next_dist(grid),
              kappa = exp(par_est$logKappa),
              sdO = exp(par_est$logSdO),
              habi = .get_habi(fit))
  if (effort) ctx$eff <- .effort_ctx(par_est, tmb_all, grid$xygrid)
  ctx$counters <- new.env(parent = emptyenv())
  ctx$counters$nstep <- 0L

  n_abs <- if (is.null(ctx$eff)) 0L else ctx$eff$n_abs
  template <- if (identical(tmb_all$ctmc_method, "expav")) {
    make_mstar_template(nextTo, n_extra = n_abs)
  } else {
    NULL
  }

  ctx$det <- .ctmc_det_ctx(ctx, template)
  list(ctx = ctx, gen = .ctmc_gen_cache(ctx, template))
}


## Time-lattice settings of the CTMC passes, shared by .ctmc_loglik() and
## tag_predictions(): a distribution shown there must be the one the likelihood
## scores, so both have to step on the same lattice.
.ctmc_lattice <- function(dat) {
  ## time_mode: "legacy" for "off" (the per-tag lattice), else "aligned"
  ## (see .ctmc_grid())
  mode <- .ctmc_mode(dat)
  time_mode <- if (identical(mode, "off")) "legacy" else "aligned"
  ## "off" keeps the effort slice boundaries: the capture rate is read per
  ## effort slice, so no step may span two of them
  breaks <- if (identical(mode, "off")) {
    if (isTRUE(dat$use_effort)) .effort_breaks(dat) else numeric(0)
  } else {
    .ctmc_breaks(dat)
  }
  list(time_mode = time_mode, mode = mode, breaks = breaks)
}


## Entry point from nll(). Returns loglik_tags with the CTMC contributions added.
.ctmc_loglik <- function(ctx, loglik_tags) {

  "c" <- RTMB::ADoverload("c")
  "[<-" <- RTMB::ADoverload("[<-")

  dat <- ctx$dat

  lat <- .ctmc_lattice(dat)
  time_mode <- lat$time_mode
  breaks <- lat$breaks
  mode <- lat$mode

  n_abs <- if (is.null(ctx$eff)) 0L else ctx$eff$n_abs
  template <- if (identical(dat$ctmc_method, "expav")) {
    make_mstar_template(ctx$nextTo, ad = TRUE, n_extra = n_abs)
  } else {
    NULL
  }

  ## Plain integers, not AD: only non-AD code writes them, so they are free.
  ## They make the cache and the partition testable on their mechanism rather
  ## than on wall time, which cannot be asserted without flakiness.
  ctx$counters <- new.env(parent = emptyenv())
  ctx$counters$nstep <- 0L

  gen <- .ctmc_gen_cache(ctx, template)
  ctx$det <- .ctmc_det_ctx(ctx, template)

  part <- if (!is.null(ctx$eff)) {
    ## with effort, the release groups of the effort module take the place of
    ## the release events (dat$groups, .ctmc_effort_group_pass())
    list(groups = list(), singles = which(dat$eff_single))
  } else if (identical(mode, "auto")) {
    .ctmc_partition(ctx)
  } else {
    list(groups = list(), singles = seq_len(length(dat$tags)))
  }

  ctx$counters$ngroup <- length(part$groups)
  ctx$counters$ngrouped <- sum(vapply(part$groups,
                                      function(g) length(g$members),
                                      integer(1)))

  if (isTRUE(dat$dbg) && is.null(ctx$eff)) {
    ## every tag in exactly one place, and every tag somewhere: an index that
    ## drifts here moves a likelihood term onto the wrong tag without changing
    ## the total, so only per-tag output would show it
    all_ix <- sort(c(unlist(lapply(part$groups, function(g) g$members)),
                     part$singles))
    stopifnot(identical(as.integer(all_ix), seq_len(length(dat$tags))))
  }

  for (g in part$groups) {
    loglik_tags <- .ctmc_event_pass(ctx, g, loglik_tags, gen, time_mode, breaks)
  }

  for (i in part$singles) {
    loglik_tags <- .ctmc_tag_pass(ctx, i, loglik_tags, gen, time_mode, breaks)
  }

  loglik_groups <- 0
  if (!is.null(ctx$eff)) {
    loglik_groups <- rep(0, length(dat$groups))
    for (g in seq_along(dat$groups)) {
      loglik_groups[g] <- .ctmc_effort_group_pass(ctx, dat$groups[[g]], gen)
    }
  }

  exit <- .ctmc_exit(ctx, gen)
  ngen <- length(ls(gen$env))
  if (!is.null(ctx$det)) {
    exit <- c(exit, .ctmc_exit(ctx$det$ctx, ctx$det$gen))
    ngen <- ngen + length(ls(ctx$det$gen$env))
    for (sig in ls(ctx$det$subs)) {
      g <- ctx$det$subs[[sig]]
      exit <- c(exit, .ctmc_exit(g$ctx, g$gen))
      ngen <- ngen + length(ls(g$gen$env))
    }
  }

  return(list(loglik_tags = loglik_tags,
              loglik_groups = loglik_groups,
              exit = exit,
              ngen = ngen,
              nstep = ctx$counters$nstep,
              ngroup = ctx$counters$ngroup,
              ngrouped = ctx$counters$ngrouped))
}


## The fields whose time slices count (time grid, lattice, automatic min_dt):
## 'field' the scalar fields of taxis and diffusion, 'spline' those whose
## spline breakpoints are read (plus the breakpoints a constant diffusion uses),
## 'adv_comp' the components (u, v) of the flow fields. 'roles' as
## .roles(); NULL (data without roles, e.g. built by hand) means all fields.
.fields_in_use <- function(dat, roles = dat$roles) {
  ncov <- length(dat$time_cov)
  nadv <- length(dat$time_flow)
  if (is.null(roles)) {
    return(list(field = seq_len(ncov), spline = seq_along(dat$time_spline),
                adv_comp = seq_len(nadv)))
  }
  field <- sort(unique(c(roles$tax, roles$dif)))
  list(field = field,
       spline = sort(unique(c(field, roles$dif_sea))),
       adv_comp = as.vector(rbind(2L * roles$transport - 1L, 2L * roles$transport)))
}
