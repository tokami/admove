## Time grid of the likelihood and the simulator: conf$min_dt, the aligned
## lattice and the KF step check. See dev/code_notes.org, "Time steps".

## KF default step: this fraction of the shortest slice of any time-varying
## field (covariates, flow fields, seasons).
.kf_slice_frac <- 1 / 8
## KF default step with static fields: the time over which a typical
## displacement spreads over half a cell, sqrt(2 D0 dt) = h / 2.
.kf_space_frac <- 0.25
## KF step when neither rule applies (no grid, no tags).
.min_dt_fallback <- 0.1
## Default step of the per-tag CTMC lattice (conf$ctmc_groups = "off").
.min_dt_legacy <- 0.1
## admove() warns when the KF step error (Euler-Heun gap accumulated between
## observations) exceeds this fraction of the predicted SD at an observation.
.kf_step_tol <- 0.5


## The largest step of the time grid. Precedence: a number in conf$min_dt, a
## number in dat$min_dt (scripts set it there), then automatic (NULL or
## "auto"): KF a fraction of the shortest field slice, or with static fields
## h^2 / (8 D0), or no sub-steps without any drift; CTMC no sub-steps (the
## exponential is exact within a slice). Inf means no sub-steps. Returns the
## value with how it was chosen in attr(, "how").
.resolve_min_dt <- function(dat, conf) {

  .check_min_dt(conf$min_dt)

  if (is.numeric(conf$min_dt)) {
    return(structure(conf$min_dt, how = list(source = "conf")))
  }
  if (is.numeric(dat$min_dt) && length(dat$min_dt) == 1L) {
    return(structure(dat$min_dt, how = list(source = "dat")))
  }

  engine <- if (is.null(conf$engine)) "kf" else .get_engine_name(conf$engine)
  if (identical(engine, "ctmc")) {
    return(structure(Inf, how = list(source = "ctmc")))
  }

  drift <- .use_taxis(dat, conf) || .use_transport(dat, conf)
  ## without drift the KF mean does not move and the variance accumulates
  ## exactly, so only the observation times and slice boundaries matter
  if (!drift) return(structure(Inf, how = list(source = "no_drift")))

  slice <- .min_slice_length(dat, effort = isTRUE(conf$use_effort),
                             roles = .roles(dat, conf))
  if (is.finite(slice)) {
    return(structure(.kf_slice_frac * slice,
                     how = list(source = "slice", slice = slice)))
  }

  h <- .kf_cellsize(dat)
  d0 <- .kf_d0(dat, conf)
  if (is.finite(h) && is.finite(d0) && d0 > 0) {
    return(structure(.kf_space_frac * h^2 / (2 * d0),
                     how = list(source = "space", h = h, d0 = d0)))
  }

  structure(.min_dt_fallback, how = list(source = "fallback"))
}


.check_min_dt <- function(x) {
  if (is.null(x) || identical(x, "auto")) return(invisible(TRUE))
  if (!is.numeric(x) || length(x) != 1L || is.na(x) || x <= 0) {
    stop("'conf$min_dt' must be NULL, \"auto\" or a single positive number ",
         "(Inf for no sub-steps), not ", deparse(x), ".", call. = FALSE)
  }
  invisible(TRUE)
}


## Length scale of the interpolated fields: the smallest grid cell side.
.kf_cellsize <- function(dat) {
  cs <- dat$grid$cellsize
  if (is.null(cs) || !any(is.finite(cs) & cs > 0)) return(NA_real_)
  min(cs[is.finite(cs) & cs > 0])
}


## D0 as default_par() starts the diffusion: geometric mean over the tag types
## in use of the displacement-based estimate (which includes drift).
.kf_d0 <- function(dat, conf) {
  tags <- dat$tags
  if (is.list(tags) && !is.data.frame(tags)) tags <- do.call(rbind, tags)
  tags <- tryCatch(.get_tags_in_use(c(dat[names(dat) != "tags"],
                                      list(tags = tags)), conf),
                   error = function(e) tags)
  d0 <- .diffusion_by_tag_type(tags)
  if (length(d0) == 0) return(NA_real_)
  exp(mean(log(d0)))
}


## Shortest interval between slice starts of the fields in a role, the
## seasons and (with effort) the effort fields; Inf when nothing varies in time
## (static fields).
.min_slice_length <- function(dat, effort = isTRUE(dat$use_effort),
                              roles = dat$roles) {
  ## only the fields of a role (see .fields_in_use())
  u <- .fields_in_use(dat, roles)
  tv <- c(as.list(dat$time_cov[u$field]),
          if (isTRUE(dat$use_transport) || is.null(dat$use_transport)) {
            as.list(dat$time_flow[u$adv_comp])
          },
          as.list(dat$time_spline[u$spline]),
          if (effort) as.list(dat$time_eff))
  d <- unlist(lapply(tv, function(x) {
    x <- sort(unique(as.numeric(x)))
    if (length(x) < 2L) return(numeric(0))
    diff(x)
  }))
  d <- d[is.finite(d) & d > 0]
  if (length(d) == 0) return(Inf)
  min(d)
}


## The time grid of one track. Cut points are the observation times and the
## slice boundaries (breaks) inside the track, so that no step spans two field
## slices; each segment is split into n = ceiling(length / dt_max) equal steps
## (dt_max = Inf: none). `observed` maps t_obs[-1] (sorted, with repeats for
## candidate positions) to indices of ts.
.time_grid <- function(t_obs, dt_max, breaks = NULL) {
  t_obs <- sort(as.numeric(t_obs))
  tu <- unique(t_obs)
  if (length(tu) < 2) stop("Need at least 2 distinct observation times.")
  cuts <- tu
  if (length(breaks) > 0) {
    tol <- 1e-9 * max(1, abs(tu))
    br <- breaks[breaks > tu[1] + tol & breaks < tu[length(tu)] - tol]
    ## a break within round-off of an observation would leave a ~0 step
    if (length(br) > 0) {
      near <- vapply(br, function(b) any(abs(tu - b) <= tol), logical(1))
      cuts <- sort(c(tu, br[!near]))
    }
  }
  seg <- diff(cuts)
  n <- if (is.finite(dt_max)) pmax(1, ceiling(seg / dt_max * (1 - 1e-12))) else
    rep(1, length(seg))
  extra <- unlist(lapply(seq_along(seg), function(i) {
    if (n[i] <= 1) return(numeric(0))
    cuts[i] + seq_len(n[i] - 1) * seg[i] / n[i]
  }), use.names = FALSE)
  ts <- sort(c(cuts, extra))
  observed <- match(t_obs[-1], ts)
  if (anyNA(observed)) stop("Failed to place observation times on the time grid.")
  list(ts = ts, dts = diff(ts), nts = length(ts), observed = observed)
}


## The CTMC lattice of one track or of a release event's pooled times.
## "aligned": .time_grid() with the global min_dt (Inf by default: one exact
## exponential per segment). "legacy" (conf$ctmc_groups = "off"): a per-tag
## lattice anchored at the release, steps of at most min(min_dt, median gap),
## min_dt 0.1 unless set; the pinned constants of test-ctmc-events.R use it.
## It takes `breaks`: .ctmc_lattice() passes the effort slice boundaries there
## with effort and nothing without.
.ctmc_grid <- function(t_obs, dat, breaks, time_mode) {
  if (identical(time_mode, "legacy")) {
    md <- if (is.finite(dat$min_dt)) dat$min_dt else .min_dt_legacy
    dt_min <- min(md, stats::median(diff(sort(unique(t_obs)))))
    return(.build_time_breaks(t_obs, mode = "fill_gaps", dt_min = dt_min,
                              dt = NULL, eps = 0.1, breaks = breaks))
  }
  .time_grid(t_obs, dat$min_dt, breaks)
}


## Slice boundaries over a time range (the simulator and release predictions,
## which have no tags to take the range from).
.breaks_over <- function(dat, trange) {
  d <- dat
  d$tags <- data.frame(t = range(trange))
  .ctmc_breaks(d)
}


.min_dt_message <- function(min_dt) {
  how <- attr(min_dt, "how")
  val <- signif(as.numeric(min_dt), 3)
  switch(how$source,
         slice = paste0("KF time step min_dt = ", val, " (1/8 of the shortest ",
                        "field slice, ", signif(how$slice, 3), ")."),
         space = paste0("KF time step min_dt = ", val, " (static fields: ",
                        "h^2 / (8 D0) with cell size ", signif(how$h, 3),
                        " and D0 = ", signif(how$d0, 3), ")."),
         fallback = paste0("KF time step min_dt = ", val, " (no field slices, ",
                           "cell size or tag displacements to derive it from)."),
         NULL)
}


## Step error at the estimates, per tag: nll() reports the largest squared
## ratio of the accumulated Euler-Heun gap of the mean to the predicted SD at
## an observation (kf_step_err).
.kf_step_check <- function(step_err2, ids, min_dt) {
  if (is.null(step_err2) || length(step_err2) != length(ids)) return(NULL)
  ratio <- sqrt(pmax(as.numeric(step_err2), 0))
  names(ratio) <- ids
  list(min_dt = as.numeric(min_dt), ratio = ratio, tol = .kf_step_tol)
}


.kf_step_warning <- function(chk) {
  r <- chk$ratio
  bad <- which(is.finite(r) & r > chk$tol)
  if (length(bad) == 0) return(NULL)
  mx <- max(r[bad])
  ## the indicator (Euler's error) is first order in the step
  suggest <- signif(chk$min_dt * chk$tol / mx, 2)
  paste0("At the estimates, the KF time step error reaches ", signif(mx, 2),
         " predicted SDs at an observation (", length(bad), " of ", length(r),
         " tag(s) above ", chk$tol, "; min_dt = ", signif(chk$min_dt, 3),
         "). Refit with conf$min_dt = ", suggest, " and compare the estimates ",
         "and the nll. Large values in only a few tags can also point to an ",
         "extreme taxis or flow field where those tags go.")
}
