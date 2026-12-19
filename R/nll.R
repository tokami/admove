##' Negative log-likelihood for the admove model
##'
##' @description
##' Computes the negative log-likelihood of the admove movement model given
##' parameter values and input data.
##'
##' @param par A named list of model parameters. The structure should match the
##'   output of [default_par()].
##' @param dat A list containing model input data and configuration settings,
##'   as returned by [setup_data()] and [default_conf()], respectively.
##'
##' @details
##' Two estimation engines are currently implemented:
##'
##' \itemize{
##'   \item \strong{Kalman filter (KF):} continuous space, discrete time formulation
##'   \item \strong{Continuous-time Markov chain (CTMC):} discrete space, continuous time formulation
##' }
##'
##' Both engines operate on the same input data structure. The choice of engine
##' is controlled via \code{conf$engine}, where \code{1} selects the Kalman filter
##' and \code{2} selects the CTMC approach.
##'
##'
##' @return A numeric value representing the negative log-likelihood.
##'
##' @importFrom Matrix expm
##'
##' @keywords internal
nll <- function(par, dat) {


  ## R's JIT does not preserve a few specific definitions made by RTMB
  "c" <- RTMB::ADoverload("c")
  "[<-" <- RTMB::ADoverload("[<-")
  "diag<-" <- RTMB::ADoverload("diag<-")


  nll <- 0
  loglik_tags <- rep(0, length(dat$tags))


  ## Conversions
  sdO <- exp(par$logSdO)
  varO <- sdO^2
  kappa <- exp(par$logKappa)


  ## Dimensions
  ncov <- length(dat$cov)
  nt <- length(dat$time_cont)
  nc <- nrow(dat$grid$igrid)


  ## Variables
  move0 <- matrix(0, 1, 2)
  xygrid <- dat$grid$xygrid
  cs <- dat$grid$cellsize
  nextTo <- get_neighbours(dat$grid)
  next_dist <- .next_dist(dat$grid)
  ntags <- length(dat$tags)
  boundary_excess <- rep(0, ntags)
  ## KF step error per tag: the largest squared ratio of the Euler-Heun gap of
  ## the mean, accumulated since the last update, to the predicted SD at an
  ## observation (admove() checks it). Squared, not sqrt(): the reverse sweep
  ## would meet sqrt'(0) = Inf on a zero drift.
  kf_step_err <- rep(0, ntags)

  ## KF release groups; stay 0 for the CTMC
  kf_ngroup <- 0
  kf_ngrouped <- 0

  ## CTMC diagnostics; stay 0 for the KF (see the CTMC branch below)
  ctmc_exit <- 0
  ctmc_ngen <- 0
  ctmc_nstep <- 0
  ctmc_ngroup <- 0
  ctmc_ngrouped <- 0

  ## Predicted observation distribution, one entry per tag row in split() order;
  ## pred_set is plain numeric because only non-AD code writes it. Layout and
  ## meaning: dev/code_notes.org, "Predicted vs observed positions".
  nobs_tags <- vapply(dat$tags, nrow, integer(1))
  obs_offset <- c(0L, cumsum(nobs_tags))
  nobs_all <- sum(nobs_tags)
  pred_x <- pred_y <- pred_var_x <- pred_var_y <- rep(0, nobs_all)
  pred_set <- rep(0, nobs_all)


  ## Covariate field limits for the KF: one predicted position outside the field
  ## turns the whole likelihood NaN, so kf_boundary = "clamp" holds positions at
  ## the edge. See dev/code_notes.org, "Bounding-box clamp".
  ## The flow fields count as fields here too: they are interpolated the
  ## same way and are undefined outside their extent.
  ## The effort fields too (effort module): the mean of a release group runs
  ## until the end of the effort data and must not leave them.
  ## Only the fields of a role (.roles(), set by .nll_data()) count.
  use_eff <- isTRUE(dat$use_effort)
  roles <- dat$roles
  cov_used <- sort(unique(base::c(roles$tax, roles$dif)))
  adv_comp <- as.vector(rbind(2L * roles$transport - 1L, 2L * roles$transport))
  fields_all <- base::c(unclass(dat$cov)[cov_used],
                        unclass(.flow_flatten(dat$flow))[adv_comp],
                        if (use_eff) unclass(dat$effort))
  xr_all <- rbind(dat$xrange_cov[cov_used, , drop = FALSE],
                  dat$xrange_flow[adv_comp, , drop = FALSE],
                  if (use_eff) dat$xrange_eff)
  yr_all <- rbind(dat$yrange_cov[cov_used, , drop = FALSE],
                  dat$yrange_flow[adv_comp, , drop = FALSE],
                  if (use_eff) dat$yrange_eff)
  kf_clamp <- dat$engine == 1 && !is.null(xr_all) &&
    !identical(dat$kf_boundary, "none")
  if (kf_clamp) {
    ## eps_field is load-bearing, not cosmetic: clamping in both coordinates
    ## lands on a corner cell centre, usually land, and the interpolant is NaN
    ## within ~1e-4 cells of an NA cell centre.
    cs_field <- min(sapply(seq_along(fields_all), function(k) {
      c(diff(xr_all[k, ]) / max(1, dim(fields_all[[k]])[1] - 1),
        diff(yr_all[k, ]) / max(1, dim(fields_all[[k]])[2] - 1))
    }))
    eps_field <- 1e-3 * cs_field
    xlim_field <- c(max(xr_all[, 1]), min(xr_all[, 2])) +
      c(eps_field, -eps_field)
    ylim_field <- c(max(yr_all[, 1]), min(yr_all[, 2])) +
      c(eps_field, -eps_field)
    clamp_xy <- function(xy) {
      out <- xy
      out[, 1] <- .clamp_ad(xy[, 1], xlim_field[1], xlim_field[2])
      out[, 2] <- .clamp_ad(xy[, 2], ylim_field[1], ylim_field[2])
      out
    }
  }


  ## Preference functions and habi objects over the fields of each role;
  ## flow fields (see ?prep_flow) get no splines, only an entrainment
  ## coefficient per field and a constant drift
  rh <- .role_habi(dat, roles, par$alpha, par$beta, par$gamma, par$drift_const,
                   dat$period, dat$seasonal_spline, dat$smooth_method,
                   dat$use_transport, dat$season_basis)
  habi_tax <- rh$habi$tax
  habi_dif <- rh$habi$dif
  adv <- rh$habi$transport

  ## Effort module: capture, mortality, tag loss and reporting (R/effort.R).
  ## Without effort fields the likelihood is unchanged.
  eff <- if (use_eff) .effort_ctx(par, dat, xygrid) else NULL
  groups <- if (use_eff) dat$groups else NULL
  loglik_groups <- rep(0, length(groups))


  ## Estimate movement ------------------------------------
  if (dat$engine == 1) { ## KF

    ## Time grid: observation times and field slice boundaries, each segment
    ## split into equal steps of at most min_dt; Heun step for the mean. See
    ## dev/code_notes.org, "Time steps".
    kf_breaks <- .ctmc_breaks(dat)
    kf_drift <- isTRUE(dat$use_taxis) || isTRUE(dat$use_transport)
    kf_m <- list(kappa = kappa, tax = habi_tax, dif = habi_dif, adv = adv,
                 use_taxis = isTRUE(dat$use_taxis),
                 use_transport = isTRUE(dat$use_transport), drift = kf_drift,
                 clamp = if (kf_clamp) clamp_xy, move0 = move0)

    ## Tags released together that are never updated share one forecast path
    ## (the KF release groups, below); every other tag gets its own pass. See
    ## dev/code_notes.org, "KF release groups".
    kf_part <- .kf_partition(dat)
    kf_ngroup <- length(kf_part$groups)
    kf_ngrouped <- length(unlist(lapply(kf_part$groups, function(g) g$members)))

    for (i in kf_part$singles) {

      ## with effort, tags in release groups are handled below
      if (use_eff && !dat$eff_single[i]) next()

      tag <- dat$tags[[i]]
      last_xy <- as.matrix(tag[1,2:3,drop = FALSE])

      ind_tag_type <- as.integer(tag$tag_type)

      ## Ambiguous final observation: several candidate positions, exactly one
      ## of which is the true one, with known probabilities. Their log-densities
      ## are collected here and combined into a single mixture term after the
      ## time loop.
      ev <- .tag_events(tag)
      last_ev <- max(ev)
      amb <- sum(ev == last_ev) > 1L
      amb_lw <- NULL

      ## unique(): candidate positions may share a time; a tag with a single
      ## distinct time has nothing to predict
      if (length(unique(tag$t)) < 2L) next()

      out <- .time_grid(tag$t, dat$min_dt, kf_breaks)
      if (use_eff) logS <- eff$log_init

      ts <- out$ts
      dts <- out$dts
      nts <- out$nts
      observed <- out$observed
      if (length(observed) == 0) next()

      if (nts < 2) stop("Something went wrong (nts < 2).")

      ## initial uncertainty
      P <- dat$p_init
      ## Euler-Heun gap of the mean since the last update
      err_xy <- c(0, 0)

      for (t in 2:nts) {

        dt <- dts[t-1]

        ## the updated position can lie just outside the field when an
        ## observation does (outer half of a boundary cell)
        if (kf_clamp) last_xy <- clamp_xy(last_xy)

        st <- .kf_step(kf_m, last_xy, P, ts[t-1], dt)
        err_xy <- err_xy + st$gap
        pred_xy <- st$xy
        if (kf_clamp) {
          pred_in <- clamp_xy(pred_xy)
          boundary_excess[i] <- boundary_excess[i] +
            sum(abs(pred_xy - pred_in))
          pred_xy <- pred_in
        }
        PP <- st$P

        ## survival over the step, hazards at the mean at the start of the step
        if (use_eff && eff$release_cond) {
          logS <- logS - .eff_Z(eff, eff$F_xy(last_xy, ts[t-1])) * dt
        }

        if (t %in% observed) {

          ind_obs <- which(observed == t) + 1

          ## multiple observation in same time
          for (j in seq_along(ind_obs)) {
            ind_obs_j <- ind_obs[j]
            ind_tt <- ind_tag_type[ind_obs_j]

            if (is.na(tag$ic[ind_obs_j]) || tag$use[ind_obs_j] == 0) {
              last_xy <- pred_xy
              P <- PP
              next()
            }

            F <- .kf_obs_var(dat, tag, ind_obs_j, ind_tt, ev, last_ev, PP, varO)

            this_xy <- c(tag$x[ind_obs_j], tag$y[ind_obs_j])
            w <- this_xy - pred_xy

            ## step error relative to the predicted SD of this observation
            if (kf_drift) {
              kf_step_err[i] <- max(c(kf_step_err[i], sum(err_xy^2 / F)))
            }

            ind_pred <- obs_offset[i] + ind_obs_j
            pred_x[ind_pred] <- pred_xy[1]
            pred_y[ind_pred] <- pred_xy[2]
            pred_var_x[ind_pred] <- F[1]
            pred_var_y[ind_pred] <- F[2]
            pred_set[ind_pred] <- 1

            ld <- RTMB::dnorm(w[1], 0, sqrt(F[1]), TRUE) +
              RTMB::dnorm(w[2], 0, sqrt(F[2]), TRUE)

            ## capture or end-cause term of the final observation
            if (use_eff && ev[ind_obs_j] == last_ev) {
              ld <- ld + .eff_terminal_kf(eff, tag, ind_obs_j, pred_xy, ts[t])
            }

            if (amb && ev[ind_obs_j] == last_ev) {

              ## Densities are summed (weighted), not multiplied, and the state
              ## is deliberately NOT updated -- see dev/code_notes.org,
              ## "Ambiguous recapture locations".
              ## RTMB's c() coerces with advector(), which rejects NULL, so the
              ## first term has to seed the vector.
              term <- log(tag$prob[ind_obs_j]) + ld
              amb_lw <- if (is.null(amb_lw)) term else c(amb_lw, term)
              last_xy <- pred_xy
              P <- PP

            } else {

              ## likelihood
              loglik_tags[i] <- loglik_tags[i] + ld

              ## update
              if (isTRUE(dat$do_update[ind_tt])) {
                last_xy <- pred_xy + PP / F * w
                P <- PP - PP / F * PP
                ## the update corrects the mean, and with it the step error
                err_xy <- c(0, 0)
              } else {
                last_xy <- pred_xy
                P <- PP
              }
            }

          }
        } else {
          last_xy <- pred_xy
          P <- PP
        }
      }

      ## log sum_k prob_k * density_k, accumulated stably (see .logsumexp_ad)
      if (amb && !is.null(amb_lw)) {
        loglik_tags[i] <- loglik_tags[i] + .logsumexp_ad(amb_lw)
      }

      ## survival from release to the final observation
      if (use_eff && eff$release_cond) {
        loglik_tags[i] <- loglik_tags[i] + logS
      }
    }

    ## Release groups (effort module) ------------------------
    ## Mark-recapture tags and tags that were never recovered are not updated
    ## between release and recovery, so all tags released at the same place and
    ## time share one propagation. Survival and the cumulative probability of a
    ## reported recovery are carried along; every recovery adds its capture
    ## term, every non-recovered tag the probability of no reported recovery
    ## until its end of observation. CTMC counterpart:
    ## .ctmc_effort_group_pass().
    for (g in seq_along(groups)) {

      grp <- groups[[g]]
      ts <- grp$ts
      dts <- grp$dts
      rec <- grp$rec
      rec_lw <- list()

      logS <- eff$log_init
      C <- 0
      last_xy <- matrix(c(grp$x0, grp$y0), 1, 2)
      P <- dat$p_init
      ## Euler-Heun gap of the mean since release (the group is never updated)
      err_xy <- c(0, 0)

      for (k in 2:grp$nts) {

        dt <- dts[k-1]
        tt <- ts[k-1]

        if (kf_clamp) last_xy <- clamp_xy(last_xy)
        st <- .kf_step(kf_m, last_xy, P, tt, dt)
        err_xy <- err_xy + st$gap
        pred_xy <- st$xy
        if (kf_clamp) {
          pred_in <- clamp_xy(pred_xy)
          boundary_excess[grp$members] <- boundary_excess[grp$members] +
            sum(abs(pred_xy - pred_in))
          pred_xy <- pred_in
        }
        PP <- st$P

        if (eff$release_cond) {
          Fl <- eff$F_xy(last_xy, tt)
          Z <- .eff_Z(eff, Fl)
          C <- C + exp(logS) * .eff_F_pick(eff, Fl, 0, TRUE) / Z * (1 - exp(-Z * dt))
          logS <- logS - Z * dt
        }

        last_xy <- pred_xy
        P <- PP

        ## tags never recovered whose observation ends here
        if (eff$release_cond && grp$nonrec_n[k] > 0) {
          loglik_groups[g] <- loglik_groups[g] + grp$nonrec_n[k] * log1p(-C)
        }

        ## recoveries (and candidate recoveries) at this time
        if (!is.null(rec)) {
          for (r in which(rec$k == k)) {

            ti <- rec$ti[r]
            tag <- dat$tags[[ti]]
            j <- rec$row[r]
            e <- rec$e[r]
            tk <- ts[k]
            ovt <- dat$obs_var_type[rec$tt[r]]

            Fv <- P
            if (ovt == 2) Fv <- P + varO[1:2, rec$tt[r]]
            if (ovt == 3) Fv <- P + c(tag$sdx[j], tag$sdy[j])^2
            w <- c(tag$x[j], tag$y[j]) - last_xy

            if (kf_drift) {
              kf_step_err[ti] <- max(c(kf_step_err[ti], sum(err_xy^2 / Fv)))
            }

            ind_pred <- obs_offset[ti] + j
            pred_x[ind_pred] <- last_xy[1]
            pred_y[ind_pred] <- last_xy[2]
            pred_var_x[ind_pred] <- Fv[1]
            pred_var_y[ind_pred] <- Fv[2]
            pred_set[ind_pred] <- 1

            ld <- RTMB::dnorm(w[1], 0, sqrt(Fv[1]), TRUE) +
              RTMB::dnorm(w[2], 0, sqrt(Fv[2]), TRUE)
            xy_obs <- matrix(c(tag$x[j], tag$y[j]), 1, 2)
            ## e = 0: effort type unknown, caught by any type
            if (eff$release_cond) {
              lterm <- ld + logS + log(.eff_F_pick(eff, eff$F_xy(xy_obs, tk), e, TRUE))
            } else {
              lterm <- ld + log(.eff_F_pick(eff, eff$F_xy(xy_obs, tk), e, FALSE)) -
                log(.eff_F_pick(eff, eff$F_xy(last_xy, tk), e, FALSE))
            }

            key <- as.character(ti)
            term <- log(rec$prob[r]) + lterm
            rec_lw[[key]] <- if (is.null(rec_lw[[key]])) term else c(rec_lw[[key]], term)
          }
        }
      }

      for (key in names(rec_lw)) {
        loglik_groups[g] <- loglik_groups[g] + .logsumexp_ad(rec_lw[[key]])
      }
    }

    ## KF release groups: one mean/variance path from the common release on
    ## the union of the members' times, each member's rows scored against it.
    ## Without updates a member's own pass computes the same path, only cut at
    ## fewer times, so the two agree up to the time-step error. All loops step
    ## with .kf_step() (R/kf.R).
    for (grp in kf_part$groups) {

      members <- grp$members
      nm <- length(members)
      info <- lapply(members, function(i) {
        tg <- dat$tags[[i]]
        ev <- .tag_events(tg)
        list(tag = tg, ev = ev, last_ev = max(ev),
             amb = sum(ev == max(ev)) > 1L, tt = as.integer(tg$tag_type))
      })
      first <- info[[1]]$tag

      t_all <- sort(unique(unlist(lapply(info, function(z) z$tag$t))))
      out <- .time_grid(t_all, dat$min_dt, kf_breaks)
      ts <- out$ts
      dts <- out$dts
      nts <- out$nts

      ## rows scored at each grid index, in (index, member, row) order
      obs <- do.call(rbind, lapply(seq_len(nm), function(m) {
        tg <- info[[m]]$tag
        r <- seq_len(nrow(tg))[-1]
        cbind(k = match(tg$t[r], ts), m = m, r = r)
      }))
      if (anyNA(obs[, "k"])) stop("Failed to place a group member's times on the grid.")
      obs <- obs[order(obs[, "k"], obs[, "m"], obs[, "r"]), , drop = FALSE]
      by_k <- split(seq_len(nrow(obs)), factor(obs[, "k"], levels = seq_len(nts)))

      last_xy <- as.matrix(first[1, 2:3, drop = FALSE])
      P <- dat$p_init
      err_xy <- c(0, 0)
      excess <- 0
      amb_lw <- vector("list", nm)

      for (t in 2:nts) {

        dt <- dts[t-1]
        if (kf_clamp) last_xy <- clamp_xy(last_xy)

        st <- .kf_step(kf_m, last_xy, P, ts[t-1], dt)
        err_xy <- err_xy + st$gap
        pred_xy <- st$xy
        if (kf_clamp) {
          pred_in <- clamp_xy(pred_xy)
          excess <- excess + sum(abs(pred_xy - pred_in))
          pred_xy <- pred_in
        }
        PP <- st$P

        for (q in by_k[[t]]) {

          m <- obs[q, "m"]
          r <- obs[q, "r"]
          z <- info[[m]]
          tg <- z$tag
          i <- members[m]
          ind_tt <- z$tt[r]

          ## a member's path ends at its last row: what the per-tag pass
          ## accumulates (rows sorted by index, so the last write is that one)
          if (kf_clamp) boundary_excess[i] <- excess

          if (is.na(tg$ic[r]) || tg$use[r] == 0) next()

          F <- .kf_obs_var(dat, tg, r, ind_tt, z$ev, z$last_ev, PP, varO)
          w <- c(tg$x[r], tg$y[r]) - pred_xy

          if (kf_drift) {
            kf_step_err[i] <- max(c(kf_step_err[i], sum(err_xy^2 / F)))
          }

          ind_pred <- obs_offset[i] + r
          pred_x[ind_pred] <- pred_xy[1]
          pred_y[ind_pred] <- pred_xy[2]
          pred_var_x[ind_pred] <- F[1]
          pred_var_y[ind_pred] <- F[2]
          pred_set[ind_pred] <- 1

          ld <- RTMB::dnorm(w[1], 0, sqrt(F[1]), TRUE) +
            RTMB::dnorm(w[2], 0, sqrt(F[2]), TRUE)

          if (z$amb && z$ev[r] == z$last_ev) {
            term <- log(tg$prob[r]) + ld
            amb_lw[[m]] <- if (is.null(amb_lw[[m]])) term else c(amb_lw[[m]], term)
          } else {
            loglik_tags[i] <- loglik_tags[i] + ld
          }
        }

        ## never updated: groupability guarantees no member conditions the state
        last_xy <- pred_xy
        P <- PP
      }

      for (m in seq_len(nm)) {
        if (info[[m]]$amb && !is.null(amb_lw[[m]])) {
          loglik_tags[members[m]] <- loglik_tags[members[m]] +
            .logsumexp_ad(amb_lw[[m]])
        }
      }
    }

  } else if (dat$engine == 2) {  ## CTMC

    ## The engine lives in R/ctmc.R. ctx carries the tag-independent pieces the
    ## generator is built from, so the per-tag and release-event passes share
    ## one construction rather than two copies of it.
    ctx <- list(dat = dat,
                nc = nc,
                xygrid = xygrid,
                cs = cs,
                nextTo = nextTo,
                next_dist = next_dist,
                kappa = kappa,
                sdO = sdO,
                eff = eff,
                habi = list(tax = habi_tax,
                            dif = habi_dif,
                            transport = if (dat$use_transport) adv))

    ctmc_out <- .ctmc_loglik(ctx, loglik_tags)
    loglik_tags <- ctmc_out$loglik_tags
    if (use_eff) loglik_groups <- ctmc_out$loglik_groups
    ctmc_exit <- ctmc_out$exit
    ctmc_ngen <- ctmc_out$ngen
    ctmc_nstep <- ctmc_out$nstep
    ctmc_ngroup <- ctmc_out$ngroup
    ctmc_ngrouped <- ctmc_out$ngrouped

  } else {

    stop("This engine is not yet implemented. Select \"kf\" for the Kalman filter or \"ctmc\" for the CTMC.")

  }

  nll <- nll - sum(loglik_tags) - sum(loglik_groups)

  REPORT(loglik_tags)
  if (use_eff) {
    REPORT(loglik_groups)
    M <- eff$rate_M
    ## q of detectors with a ping rate is ping rate x detection probability
    q <- exp(par$logQ)
    for (e in which(is.finite(dat$effort_ping))) q[e] <- .eff_q(e, dat$t_ref_eff, par, dat)
    b <- exp(par$logB)
    REPORT(M)
    REPORT(q)
    REPORT(b)
    ADREPORT(M)
    ADREPORT(q)
  }


  ## Predicted habi preference functions ------------------------------
  ## one column per field of the role, in the order of conf$taxis and
  ## conf$diffusion (no taxis: not reported)
  pred_cov <- if (is.null(dat$pred$cov)) matrix(0, 1L, 0L) else
    as.matrix(dat$pred$cov)
  if (dat$use_taxis) {
    pref_taxis_pred <- habi_tax$cov2val(pred_cov[, roles$tax, drop = FALSE])
    REPORT(pref_taxis_pred)
    ADREPORT(pref_taxis_pred)
  }
  pref_dif_pred <- habi_dif$cov2val(pred_cov[, roles$dif, drop = FALSE])
  REPORT(pref_dif_pred)
  ADREPORT(pref_dif_pred)
  ## per tag: summed distance by which predicted positions were moved back to
  ## the edge of the covariate field (KF, conf$kf_boundary = "clamp")
  REPORT(boundary_excess)
  REPORT(kf_step_err)

  ## CTMC only: generators actually built against propagation steps taken. The
  ## first is the cache working, and both are 0 for the KF.
  ## CTMC only: exit rate x step per cell and slice; its max sets the expAv
  ## term count (checked against conf$ctmc_nmax in admove())
  REPORT(ctmc_exit)
  REPORT(ctmc_ngen)
  REPORT(ctmc_nstep)
  REPORT(ctmc_ngroup)
  REPORT(ctmc_ngrouped)
  ## KF only: release groups and the tags in them (see .kf_partition())
  REPORT(kf_ngroup)
  REPORT(kf_ngrouped)

  ## predicted observation distribution per tag row (KF only; see above)
  REPORT(pred_x)
  REPORT(pred_y)
  REPORT(pred_var_x)
  REPORT(pred_var_y)
  REPORT(pred_set)


  return(nll)
}
