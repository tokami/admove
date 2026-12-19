## Kalman filter helpers used inside nll(). See dev/code_notes.org, "KF release
## groups".


## One KF prediction step of length dt from the mean last_xy (already clamped)
## and variance P, with the fields of the slice of t0. Heun (trapezoid) step:
## drift and diffusion at the start and at the Euler end point (clamped),
## averaged; the grid has no step that spans two slices, so the slice of t0 is
## the slice of the whole step. Every KF loop of nll() (per tag, release groups,
## effort release groups) steps with this function, so they cannot differ.
## `m` bundles the model pieces built once per taping in nll(): kappa, tax,
## dif, adv (habi objects), use_taxis, use_transport, drift (either of them),
## clamp (a function, or NULL without the clamp) and move0 (a 1 x 2 zero).
## Returns the predicted mean before the final clamp (the caller books the
## excess), the variance and the Euler-Heun gap of the mean (zero without
## drift). See dev/code_notes.org, "Time steps".
.kf_step <- function(m, last_xy, P, t0, dt) {

  moveT <- moveA <- m$move0
  D <- exp(m$dif$val(last_xy, t0))
  if (m$use_taxis) moveT <- m$kappa * m$tax$grad(last_xy, t0) * dt
  if (m$use_transport) moveA <- m$adv$val(last_xy, t0) * dt
  gap <- m$move0

  if (m$drift) {
    move_euler <- moveT + moveA
    end_xy <- last_xy + move_euler
    if (!is.null(m$clamp)) end_xy <- m$clamp(end_xy)
    if (m$use_taxis) {
      moveT <- 0.5 * (moveT + m$kappa * m$tax$grad(end_xy, t0) * dt)
    }
    if (m$use_transport) {
      moveA <- 0.5 * (moveA + m$adv$val(end_xy, t0) * dt)
    }
    D <- 0.5 * (D + exp(m$dif$val(end_xy, t0)))
    gap <- move_euler - moveT - moveA
  }

  list(xy = last_xy + moveT + moveA, P = P + (2 * D * dt), gap = gap)
}


## Predicted observation variance (x, y) of row j of a tag: the state variance
## PP plus the observation variance of its tag type where conf$obs_var_type
## asks for it. Shared by the per-tag pass and the release-group pass of nll(),
## which must score a row identically.
## Type 1 compares against the last observation EVENT, never against the
## number of time points -- that made type 1 behave like type 2. See
## dev/code_notes.org, "Observation variance from the data".
.kf_obs_var <- function(dat, tag, j, ind_tt, ev, last_ev, PP, varO) {

  "c" <- RTMB::ADoverload("c")

  ovt <- dat$obs_var_type[ind_tt]
  if (!((ovt == 1 && ev[j] != last_ev) || ovt == 2 || ovt == 3)) return(PP)

  pxy <- if (ovt == 3) {
    PP + c(tag$sdx[j], tag$sdy[j])^2
  } else {
    PP + varO[1:2, ind_tt]
  }
  if (all(!is.na(pxy))) pxy else PP
}


## Split the tags into KF release groups and single tags. A group shares one
## forecast path, so its members must have the same release position and time
## and never be updated: the CTMC rule (.ctmc_groupable(): conf$do_update and
## the groupable tag types), keyed on the exact release position instead of
## the release cell, since the KF moves in continuous space. With
## set_release_events() the groups are its events, and every member starts
## from the first member's release, as the CTMC starts from its cell.
## conf$kf_groups = "off" puts every tag in its own pass.
## With effort, the release groups of the effort module (dat$groups) take the
## place of these, as they do for the CTMC: nll() skips the grouped tags in the
## per-tag loop, so a tag in both kinds of group would be scored twice.
.kf_partition <- function(dat) {

  ntags <- length(dat$tags)
  if (isTRUE(dat$use_effort)) {
    return(list(groups = list(), singles = which(dat$eff_single)))
  }
  none <- list(groups = list(), singles = seq_len(ntags))
  if (identical(dat$kf_groups, "off") || ntags < 2L) return(none)

  ctx <- list(dat = dat)
  re <- dat$release_events
  keys <- vapply(seq_len(ntags), function(i) {
    k <- .ctmc_groupable(ctx, i)
    if (is.null(k)) return(NA_character_)
    tag <- dat$tags[[i]]
    if (!is.null(re) && !is.null(re$keys) &&
          !is.null(re$keys[[as.character(tag$id[1])]])) {
      return(k)
    }
    paste(format(tag$x[1], digits = 15), format(tag$y[1], digits = 15),
          format(tag$t[1], digits = 15))
  }, character(1))

  singles <- which(is.na(keys))
  groups <- list()
  ok <- which(!is.na(keys))
  for (m in split(ok, keys[ok])) {
    ## a group of one costs what the per-tag pass costs
    if (length(m) < 2L) {
      singles <- c(singles, m)
    } else {
      groups[[length(groups) + 1L]] <- list(members = m)
    }
  }

  list(groups = groups, singles = sort(singles))
}
