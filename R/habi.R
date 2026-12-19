
.dxfield <- function(field, xr) {
  nr <- nrow(field)
  nc <- ncol(field)
  ret <- matrix(NA_real_, nr, nc)

  ## xr = ranges correspond to cell midpoints (thus nr-1)
  onedx <- (xr[2] - xr[1]) / (nr - 1)

  for (i in 1:nr) {
    for (j in 1:nc) {
      val <- field[i, j]
      if (is.na(val)) next

      left <- if (i > 1) field[i - 1, j] else NA_real_
      right <- if (i < nr) field[i + 1, j] else NA_real_

      if (!is.na(left) && !is.na(right)) {
        ret[i, j] <- (right - left) / (2 * onedx)
      } else if (!is.na(right)) {
        ret[i, j] <- (right - val) / onedx
      } else if (!is.na(left)) {
        ret[i, j] <- (val - left) / onedx
      } else {
        ## no neighbour on either side (one-node-wide water): zero, not NA.
        ## interpol2Dfun() skips NA nodes, so the value is defined here and an
        ## NA gradient made taxis -- and the CTMC generator -- NaN at a valid
        ## cell. NA covariate nodes must stay NA (see test-kf-boundary.R). See
        ## dev/code_notes.org, "Grid cells at the covariate edge".
        ret[i, j] <- 0
      }
    }
  }

  ## ret[is.na(ret)] <- 0  ## this is bad

  return(ret)
}



.dyfield <- function(field, yr){
  t(.dxfield(t(field), yr))
}


## deriv = FALSE skips the gradient interpolants (liv_dx, liv_dy are then NULL):
## the flow fields are only ever evaluated, never differentiated.
.get_liv <- function(fields, r = 1, deriv = TRUE) {

  ncov <- length(fields)
  nts <- sapply(fields, function(x) dim(x)[3])

  xyrange <- .get_cov_xyrange(fields)
  xr <- xyrange$xr
  yr <- xyrange$yr

  liv <- lapply(seq_len(ncov), function(i) {
    lapply(seq_len(nts[i]), function(j) {
      RTMB::interpol2Dfun(
        fields[[i]][, , j],
        xlim = xr[i, ],
        ylim = yr[i, ],
        R = r
      )
    })
  })

  if (!deriv) return(list(liv = liv, liv_dx = NULL, liv_dy = NULL))

  liv_dx <- lapply(seq_len(ncov), function(i) {
    lapply(seq_len(nts[i]), function(j) {
      RTMB::interpol2Dfun(
        .dxfield(fields[[i]][, , j], xr[i, ]),
        xlim = xr[i, ],
        ylim = yr[i, ],
        R = r
      )
    })
  })

  liv_dy <- lapply(seq_len(ncov), function(i) {
    lapply(seq_len(nts[i]), function(j) {
      RTMB::interpol2Dfun(
        .dyfield(fields[[i]][, , j], yr[i, ]),
        xlim = xr[i, ],
        ylim = yr[i, ],
        R = r
      )
    })
  })

  list(
    liv = liv,
    liv_dx = liv_dx,
    liv_dy = liv_dy
  )
}


.make_habi <- function(liv_obj, xr, yr, time_cov,
                       s, ds, time_spline,
                       seasonal_period = NULL,
                       seasonal_cov = NULL,
                       seasonal_spline = NULL,
                       season_basis = "block") {
  "c" <- ADoverload("c")
  "[<-" <- ADoverload("[<-")

  liv <- liv_obj$liv
  liv_dx <- liv_obj$liv_dx
  liv_dy <- liv_obj$liv_dy

  ncov <- length(liv)
  if (is.null(seasonal_period)) seasonal_period <- 1
  if (is.null(seasonal_cov)) seasonal_cov <- rep(FALSE, ncov)
  if (is.null(seasonal_spline)) seasonal_spline <- rep(FALSE, ncov)
  if (is.null(season_basis)) season_basis <- "block"

  ## smooth season basis (conf$season_basis): covariate i mixes its seasonal
  ## splines with the weights C_m(t); block covariates keep the indexed path.
  ## See dev/code_notes.org, "Smooth seasonal basis".
  nsea_i <- vapply(time_spline, length, integer(1L))
  smooth <- season_basis != "block" & seasonal_spline & nsea_i > 1L
  sea_w <- function(t, i) {
    w <- .season_weights(t, seasonal_period, nsea_i[i], season_basis)
    which_w <- which(w > 0)
    list(m = which_w, w = w[which_w])
  }

  ## The covariate and spline slice indices val() and grad() select on, as one
  ## vector. The CTMC generator depends on t only through these, so they are
  ## its cache key -- derived here rather than from the breakpoints so that the
  ## key cannot drift from what val()/grad() actually read. See
  ## dev/code_notes.org, "Caching the CTMC generator".
  slice <- function(t){
    k <- integer(2L * ncov)
    for(i in seq_len(ncov)){
      k[i] <- t2index(t, time_cov[[i]], period = seasonal_period,
                      seasonal = seasonal_cov[i])
      k[ncov + i] <- t2index(t, time_spline[[i]], period = seasonal_period,
                             seasonal = seasonal_spline[i])
    }
    return(k)
  }

  val <- function(xy, t){
    h <- rep(0, nrow(xy))
    for(i in seq_len(ncov)){
      it <- t2index(t, time_cov[[i]], period = seasonal_period,
                    seasonal = seasonal_cov[i])
      is <- t2index(t, time_spline[[i]], period = seasonal_period,
                    seasonal = seasonal_spline[i])
      if (smooth[i]) {
        if (it > 0 && !.is_empty(s[[i]])) {
          z <- liv[[i]][[it]](xy[,1], xy[,2])
          sw <- sea_w(t, i)
          for (k in seq_along(sw$m)) {
            h <- h + sw$w[k] * s[[i]][[sw$m[k]]](z)
          }
        }
      } else if(it > 0 && is > 0 && !.is_empty(s[[i]]) && !.is_empty(s[[i]][[is]])){
        h <- h + s[[i]][[is]](liv[[i]][[it]](xy[,1], xy[,2]))
      }
    }
    return(h)
  }

  grad <- function(xy, t){
    dh <- dxytmp <- RTMB::matrix(0, nrow(xy), 2)
    for(i in seq_len(ncov)){
      it <- t2index(t, time_cov[[i]], period = seasonal_period,
                    seasonal = seasonal_cov[i])
      is <- t2index(t, time_spline[[i]], period = seasonal_period,
                    seasonal = seasonal_spline[i])
      if (smooth[i]) {
        if (it > 0 && !.is_empty(ds[[i]])) {
          dxytmp[,1] <- liv_dx[[i]][[it]](xy[,1], xy[,2])
          dxytmp[,2] <- liv_dy[[i]][[it]](xy[,1], xy[,2])
          z <- liv[[i]][[it]](xy[,1], xy[,2])
          sw <- sea_w(t, i)
          dz <- sw$w[1L] * ds[[i]][[sw$m[1L]]](z)
          for (k in seq_along(sw$m)[-1L]) {
            dz <- dz + sw$w[k] * ds[[i]][[sw$m[k]]](z)
          }
          dh <- dh + dz * dxytmp
        }
      } else if(it > 0 && is > 0 && !.is_empty(ds[[i]]) && !.is_empty(ds[[i]][[is]])){
        dxytmp[,1] <- liv_dx[[i]][[it]](xy[,1], xy[,2])
        dxytmp[,2] <- liv_dy[[i]][[it]](xy[,1], xy[,2])
        dh <- dh + ds[[i]][[is]](liv[[i]][[it]](xy[,1], xy[,2])) * dxytmp
      }
    }
    return(dh)
  }

  valF <- function(xy, t){
    h <- 0
    for(i in seq_len(ncov)){
      it <- t2index(t, time_cov[[i]], period = seasonal_period,
                    seasonal = seasonal_cov[i])
      h <- h + liv[[i]][[it]](xy[,1], xy[,2])
    }
    return(h)
  }

  cov2val <- function(cov, combine = FALSE){
    if (ncol(cov) == 0L) return(array(0, dim = c(nrow(cov), 0L, 1L)))
    nsea <- vapply(time_spline, length, integer(1L))
    h <- array(0, dim = c(nrow(cov), ncol(cov), max(nsea)))
    for (i in 1:ncol(cov)) {
      for (j in 1:nsea[i]) {
        is <- j
        if(!.is_empty(s[[i]]) && !.is_empty(s[[i]][[is]])){
          h[,i,j] <- h[,i,j] + s[[i]][[is]](cov[,i])
        }
      }
      if(combine){
        h <- apply(h, c(1,3), sum)
      }
    }
    return(h)
  }

  res <- list(
    val = val,
    grad = grad,
    valF = valF,
    cov2val = cov2val,
    slice = slice
  )
  return(res)
}


## The preference functions, the taxis and diffusion habi objects and the
## flow field of a model, each over the fields of its role (.roles()).
## Shared by nll(), .build_habi() and default_sim_funcs(), so that the
## likelihood, the predictions and the simulator build them the same way. Runs
## inside nll(): alpha, beta, gamma and drift_const can be advectors. alpha and
## gamma are NULL without taxis / flow fields; 'adv' is NULL when
## use_transport is FALSE, so that callers can tell "no drift" from "zero".
.role_habi <- function(dat, roles, alpha, beta, gamma, drift_const, period,
                       seasonal_spline, smooth_method, use_transport,
                       season_basis = "block") {

  kn <- .role_knots(dat, roles)
  pref_funcs <- .make_pref_funcs(alpha, if (!roles$dif_const) beta, kn$tax,
                                 kn$dif, method = smooth_method)

  ## interpolants only for the scalar fields some role uses; a constant
  ## diffusion uses none
  used <- sort(unique(c(roles$tax, roles$dif)))
  liv_all <- if (length(used) > 0L) .get_liv(unclass(dat$cov)[used]) else
    list(liv = list(), liv_dx = list(), liv_dy = list())

  mk <- function(idx, s, ds) {
    pos <- match(idx, used)
    .make_habi(list(liv = liv_all$liv[pos],
                    liv_dx = liv_all$liv_dx[pos],
                    liv_dy = liv_all$liv_dy[pos]),
               dat$xrange_cov[idx, , drop = FALSE],
               dat$yrange_cov[idx, , drop = FALSE],
               dat$time_cov[idx], s, ds,
               dat$time_spline[idx], period,
               dat$seasonal_cov[idx],
               seasonal_spline[idx],
               season_basis)
  }

  adv <- if (isTRUE(use_transport)) .role_transport(dat, roles, gamma, drift_const, period)

  list(pref_funcs = pref_funcs,
       habi = list(tax = mk(roles$tax, pref_funcs$tax, pref_funcs$dtax),
                   dif = if (roles$dif_const) {
                     .make_habi_const(beta, dat$time_spline[roles$dif_sea],
                                      period, seasonal_spline[roles$dif_sea],
                                      season_basis)
                   } else mk(roles$dif, pref_funcs$dif, pref_funcs$ddif),
                   transport = adv),
       liv = liv_all,
       used = used)
}


## A constant (log) diffusion, conf$diffusion = character(0): beta[1, 1, s] in
## season s, read off the spline breakpoints 'time_spline' (a list of at most
## one; none: a single season). It reads no field, so it adds no extent, NA
## cells or time slices. Same interface as .make_habi(); runs inside nll(), so
## beta can be an advector.
.make_habi_const <- function(beta, time_spline, seasonal_period = NULL,
                             seasonal_spline = NULL, season_basis = "block") {
  "[<-" <- ADoverload("[<-")

  if (is.null(seasonal_period)) seasonal_period <- 1
  ts <- if (length(time_spline) > 0L) time_spline[[1L]] else 0
  ss <- isTRUE(seasonal_spline[1L])
  nsea <- dim(beta)[3L]
  season <- function(t) {
    min(nsea, t2index(t, ts, period = seasonal_period, seasonal = ss))
  }

  ## smooth season basis: log D mixes the seasons with the weights C_m(t)
  smooth <- !is.null(season_basis) && season_basis != "block" && ss &&
    length(ts) > 1L && nsea > 1L
  val <- function(xy, t) {
    h <- rep(0, nrow(xy))
    if (smooth) {
      w <- .season_weights(t, seasonal_period, min(nsea, length(ts)),
                           season_basis)
      for (m in which(w > 0)) h <- h + w[m] * beta[1L, 1L, m]
      return(h)
    }
    is <- season(t)
    if (is > 0) h <- h + beta[1L, 1L, is]
    h
  }
  grad <- function(xy, t) matrix(0, nrow(xy), 2L)
  valF <- function(xy, t) rep(0, nrow(xy))
  slice <- function(t) as.integer(season(t))
  ## one column (the constant) per season, for every row of 'cov'
  cov2val <- function(cov, combine = FALSE) {
    h <- array(0, dim = c(max(1L, NROW(cov)), 1L, nsea))
    for (j in seq_len(nsea)) h[, 1L, j] <- beta[1L, 1L, j]
    h
  }

  list(val = val, grad = grad, valF = valF, cov2val = cov2val, slice = slice)
}


## The transport over the flow fields of conf$transport, plus the
## constant drift (see .make_transport()).
.role_transport <- function(dat, roles, gamma, drift_const, period) {
  ## u and v of field f are components 2f - 1 and 2f of dat$time_flow
  comp <- as.vector(rbind(2L * roles$transport - 1L, 2L * roles$transport))
  .make_transport(dat$flow[roles$transport], dat$time_flow[comp],
            if (length(roles$transport) > 0L) gamma, drift_const, period,
            dat$seasonal_flow[roles$transport])
}


## Build the preference functions, the habi objects (taxis, diffusion) and the
## flow field from data, configuration and parameter estimates, for
## add_predictions() and .get_habi().
.build_habi <- function(dat, conf, par_est, per) {
  .role_habi(dat, .roles(dat, conf), par_est$alpha, par_est$beta,
             par_est$gamma, par_est$drift_const, per,
             conf$seasonal_spline, conf$smooth_method,
             .use_transport(dat, conf), conf$season_basis)
}


## The habi objects are closures over RTMB::interpol2Dfun() interpolants, and
## those hold an external pointer to a C++ object. R does not serialise external
## pointers: after save()/load() (or saveRDS()/readRDS()) they come back as nil
## and any call fails with "external pointer is not valid". Probe the stored
## objects with a single evaluation and, if they are stale, rebuild them from
## the data and estimates the fit carries. Everything needed is stored, so this
## is always possible -- it just costs the interpolant setup again.
.get_habi <- function(x) {

  habi <- x$pred$habi

  if (.habi_usable(habi, x)) return(habi)

  if (is.null(x$dat$cov))
    stop("The fitted object has no covariates, so habitat fields are not ",
         "available.", call. = FALSE)

  par_est <- get_par_est(x$par, x$map, x$opt)

  .build_habi(x$dat, x$conf, par_est, period(x))$habi
}


## TRUE when the stored habi objects can still be evaluated. The probe uses the
## first prediction cell and time so that at least one covariate interpolant is
## actually hit (a time outside every covariate's range would short-circuit the
## loop in val() and hide a dead pointer).
.habi_usable <- function(habi, x) {

  if (is.null(habi) || !is.function(habi$tax$val)) return(FALSE)

  xy <- x$dat$pred$grid$xygrid
  tt <- x$dat$pred$time
  if (is.null(xy) || nrow(xy) < 1L || length(tt) < 1L) return(FALSE)

  isTRUE(tryCatch({
    habi$tax$val(xy[1L, , drop = FALSE], tt[1L])
    TRUE
  }, error = function(e) FALSE))
}
