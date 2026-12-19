## Advection: the drift of the movement model and its components ----------------
##
## advection (the drift mu) = taxis + transport + constant drift, where taxis is
## kappa * grad(h) (covariates), transport sum_f gamma_f * w_f (flow fields) and
## the constant drift c. With a spatially varying diffusion the population also
## moves down the gradient of D ("diffusion_gradient", -grad(D)); it is not part
## of mu and is only computed on request.

.advection_component_names <- c("taxis", "transport", "constant",
                                 "diffusion_gradient")

.advection_component_labels <- c(taxis = "Taxis", transport = "Transport",
                                 constant = "Constant drift",
                                 diffusion_gradient = "Diffusion gradient")


.check_advection_components <- function(components) {
  if (!is.character(components) || length(components) == 0L ||
        anyNA(components) || anyDuplicated(components)) {
    stop("'components' must be distinct names out of ",
         paste0('"', .advection_component_names, '"', collapse = ", "), ".",
         call. = FALSE)
  }
  bad <- setdiff(components, .advection_component_names)
  if (length(bad)) {
    stop("Unknown advection component(s): ", paste(bad, collapse = ", "),
         ". Use ", paste0('"', .advection_component_names, '"', collapse = ", "),
         ".", call. = FALSE)
  }
  components
}


## Parameters of a fit (estimates) or simulation (true values) and the
## configuration matching them.
.advection_par <- function(x) {
  if (inherits(x, "admove")) {
    par <- if (!is.null(x$opt)) get_par_est(x$par, x$map, x$opt)
           else if (!is.null(x$pl)) x$pl else x$par
    return(list(par = par, conf = x$conf))
  }
  if (is.null(x$par_true)) {
    stop("The simulation carries no true parameters (x$par_true).", call. = FALSE)
  }
  par <- default_sim_par(x$par_true)
  conf <- x$conf
  conf$n_seasons_transport <- .transport_nsea(par)
  list(par = par, conf = conf)
}


## Whether the constant drift is part of the advection: the rule of the
## likelihood (.role_transport() adds par$drift_const whenever
## .use_transport()), also for a fixed drift with conf$drift_const = FALSE.
.advection_has_const <- function(dat, conf, par) {
  .use_transport(dat, conf) &&
    (isTRUE(conf$drift_const) || isTRUE(any(par$drift_const != 0)))
}


## Which components a fit or simulation has: taxis fields, flow fields in the
## transport role, a constant drift, a diffusion that varies in space.
.advection_has <- function(x) {
  pc <- .advection_par(x)
  roles <- .roles(x$dat, pc$conf)
  c(taxis = length(roles$tax) > 0L,
    transport = length(roles$transport) > 0L,
    constant = .advection_has_const(x$dat, pc$conf, pc$par),
    diffusion_gradient = !roles$dif_const)
}


## Functions of (xy, t) for each component, at the cells xy (n x 2): velocities
## as n x 2 matrices. Fits evaluate the closures of their predictions
## (.get_habi(), which rebuilds them after save/load), simulations those of
## default_sim_funcs(); both share .role_habi() and .role_transport() with the
## likelihood, so the components add up to the drift of the generator.
.advection_source <- function(x) {

  pc <- .advection_par(x)
  par <- pc$par
  conf <- pc$conf
  res <- .resolve_seasons(x$dat, conf)
  dat <- res$dat
  conf <- res$conf
  roles <- .roles(dat, conf)
  per <- .get_period(dat)
  kappa <- exp(par$logKappa)

  nx2 <- function(v, n) {
    if (is.null(dim(v))) matrix(rep_len(as.numeric(v), 2L), n, 2L, byrow = TRUE)
    else v
  }

  if (inherits(x, "admove")) {
    habi <- .get_habi(x)
    tax <- habi$tax
    dif <- habi$dif
  } else {
    funcs <- default_sim_funcs(dat, conf, par)
    tax <- list(grad = funcs$tax)
    dif <- list(val = funcs$dif, grad = funcs$ddif)
  }
  tr <- if (length(roles$transport) > 0L) {
    .role_transport(dat, roles, par$gamma, NULL, per)
  }
  dc <- if (.advection_has_const(dat, conf, par)) par$drift_const

  list(
    taxis = function(xy, t) {
      if (length(roles$tax) == 0L || is.null(tax)) return(matrix(0, nrow(xy), 2L))
      kappa * nx2(tax$grad(xy, t), nrow(xy))
    },
    transport = function(xy, t) {
      if (is.null(tr)) return(matrix(0, nrow(xy), 2L))
      tr$val(xy, t)
    },
    constant = function(xy, t) {
      matrix(.drift_const_at(dc, t, per)[, 1L], nrow(xy), 2L, byrow = TRUE)
    },
    diffusion_gradient = function(xy, t) {
      if (roles$dif_const) return(matrix(0, nrow(xy), 2L))
      ## dif$val is log D, so grad(D) = D * grad(log D)
      -exp(rep_len(dif$val(xy, t), nrow(xy))) * nx2(dif$grad(xy, t), nrow(xy))
    })
}


## The components at the prediction cells and the times t: one
## ncell x length(t) x 2 array (x and y velocity) per component.
.advection_components <- function(x, t, components) {
  xy <- x$dat$pred$grid$xygrid
  src <- .advection_source(x)
  out <- lapply(components, function(comp) {
    a <- array(0, c(nrow(xy), length(t), 2L))
    for (k in seq_along(t)) a[, k, ] <- src[[comp]](xy, t[k])
    a
  })
  names(out) <- components
  out
}


## Largest speed of the summed components at the prediction cells over the
## times t, as plot_advection() draws them (averaged over t with 'average'), for
## an arrow scale shared by several calls.
.advection_max_speed <- function(x, components, t, average = FALSE) {
  tot <- Reduce(`+`, .advection_components(x, t, components))
  u <- matrix(tot[, , 1L], dim(tot)[1L])
  v <- matrix(tot[, , 2L], dim(tot)[1L])
  if (average && ncol(u) > 1L) {
    u <- rowMeans(u)
    v <- rowMeans(v)
  }
  suppressWarnings(max(sqrt(u^2 + v^2), na.rm = TRUE))
}


## Seasonal panels of the components: the union of the seasonal breakpoints of
## the taxis fields, the transport coefficients (also the constant drift) and,
## for the diffusion gradient, the diffusion fields. Returns n = 1 (no seasons)
## or the breaks, the upper ends and one representative time per season (its
## middle, shifted into the time range of the data).
.advection_seasons <- function(x, components) {

  pc <- .advection_par(x)
  res <- .resolve_seasons(x$dat, pc$conf)
  dat <- res$dat
  conf <- res$conf
  roles <- .roles(dat, conf)
  per <- .get_period(dat)
  if (is.null(per)) return(list(n = 1L))

  sea_breaks <- function(ts) {
    unlist(lapply(ts, function(b) if (length(b) > 1L && isTRUE(attr(b, "seasonal"))) b))
  }
  br <- numeric(0)
  if ("taxis" %in% components) br <- c(br, sea_breaks(dat$time_spline[roles$tax]))
  if (any(c("transport", "constant") %in% components)) {
    ns <- .transport_nsea(pc$par)
    if (ns > 1L) br <- c(br, .season_breaks(per, ns))
  }
  if ("diffusion_gradient" %in% components && !roles$dif_const) {
    br <- c(br, sea_breaks(dat$time_spline[roles$dif]))
  }
  br <- sort(unique(round(as.numeric(br) %% per, 10)))
  if (length(br) <= 1L) return(list(n = 1L))

  upper <- c(br[-1L], br[1L] + per)
  t_mid <- (br + upper) / 2
  t_ref <- dat$trange[1L]
  list(n = length(br), breaks = br, upper = upper,
       t = t_ref + (t_mid - t_ref %% per + per) %% per)
}


##' Advection and its components
##'
##' @description
##' `get_advection()` returns the advection of a fitted or simulated model, the
##' drift of the movement model, on its prediction grid: the total and its
##' components
##' \itemize{
##'   \item `"taxis"`: directed movement up the gradient of the habitat
##'     preference, \eqn{\kappa \nabla h}, from the covariates in `conf$taxis`;
##'   \item `"transport"`: movement with the flow fields in `conf$transport`
##'     (e.g. currents, wind), \eqn{\sum_f \gamma_f \odot w_f} (see
##'     [prep_flow()]);
##'   \item `"constant"`: the constant drift \eqn{c} (`conf$drift_const`).
##' }
##' Advection is the sum of the three. With a diffusion that varies in space,
##' animals also collect where the diffusion is low: the population as a whole
##' moves by the advection plus \eqn{-\nabla D}, which `"diffusion_gradient"`
##' adds (it is not part of the drift of the individual movement model).
##'
##' @param x A fitted model (`admove`) or a simulation (`admove_sim`, whose true
##'   parameters are used).
##' @param components The components to return and to add up, out of
##'   `"taxis"`, `"transport"`, `"constant"` and `"diffusion_gradient"`.
##'   Default: the three components of the advection.
##' @param times Model times to evaluate at. Default: `NULL`, the prediction
##'   times of the model (`x$dat$pred$time`).
##' @param average Logical; if `TRUE`, the components are averaged over `times`
##'   (`time` is then `NA`). Default: `FALSE`.
##'
##' @return A data frame with one row per prediction cell, time and component:
##'   `x`, `y` (cell centre), `time`, `component` (the requested components and,
##'   with more than one, `"total"`, their sum) and `u`, `v`, the velocity
##'   along x and y in space units per time unit of the model.
##'
##' @seealso [plot_advection()], [plot_taxis()], [plot_transport()]
##'
##' @examples
##' \dontrun{
##' fit <- admove(northsea$sim)
##' adv <- get_advection(fit, average = TRUE)
##' head(adv[adv$component == "total", ])
##' }
##'
##' @export
get_advection <- function(x,
                          components = c("taxis", "transport", "constant"),
                          times = NULL,
                          average = FALSE) {

  if (!inherits(x, c("admove", "admove_sim"))) {
    stop("'x' must be a fitted model (admove) or a simulation (admove_sim).",
         call. = FALSE)
  }
  components <- .check_advection_components(components)
  if (is.null(times)) times <- x$dat$pred$time
  if (!is.numeric(times) || length(times) == 0L || anyNA(times)) {
    stop("'times' must be numeric model times.", call. = FALSE)
  }

  comp <- .advection_components(x, times, components)
  if (length(components) > 1L) comp$total <- Reduce(`+`, comp)
  xy <- x$dat$pred$grid$xygrid

  rows <- lapply(names(comp), function(nm) {
    a <- comp[[nm]]
    if (average) {
      data.frame(x = xy[, 1], y = xy[, 2], time = NA_real_, component = nm,
                 u = rowMeans(matrix(a[, , 1L], nrow(xy))),
                 v = rowMeans(matrix(a[, , 2L], nrow(xy))))
    } else {
      data.frame(x = rep(xy[, 1], length(times)), y = rep(xy[, 2], length(times)),
                 time = rep(times, each = nrow(xy)), component = nm,
                 u = as.vector(a[, , 1L]), v = as.vector(a[, , 2L]))
    }
  })
  out <- do.call(rbind, rows)
  out$component <- factor(out$component, levels = names(comp))
  rownames(out) <- NULL
  out
}


##' Plot advection on a spatial grid
##'
##' @description
##' `plot_advection()` draws the advection of a fitted or simulated model, the
##' drift of the movement model, as arrows over the prediction grid, with its
##' speed as a colour image underneath: by default the sum of taxis, transport
##' by the flow fields and constant drift, or any of them, added up or one panel
##' each (see [get_advection()] for the components). `plot_taxis()` and
##' `plot_transport()` draw a single component.
##'
##' The flow fields that enter the transport are drawn by [plot_flow()], the
##' diffusion by [plot_diffusion()].
##'
##' @param x An object of class `admove` or `admove_sim` (true parameters).
##' @param components Components to draw, out of `"taxis"`, `"transport"`,
##'   `"constant"` and `"diffusion_gradient"` (\eqn{-\nabla D}, off by default;
##'   adding it shows the movement of the population as a whole, see
##'   [get_advection()]). Default: the three components of the advection.
##' @param separate Logical; if `TRUE`, one panel per component (and season or
##'   time step) instead of their sum. Components the model does not have are
##'   left out. Default: `FALSE`.
##' @param select Optional index vector of prediction time steps. If `NULL`, all
##'   prediction time steps are used. Ignored for a seasonal model, which is
##'   drawn per season (see `select_sea`).
##' @param select_sea Optional index vector of the seasons to draw when a
##'   drawn component is seasonal (the seasons of all drawn components
##'   combined). If `NULL`, all seasons.
##' @param times Optional model times to draw at, averaged (`average = TRUE`)
##'   or one panel each; overrides `select` and the seasons. Used to overlay
##'   several models at the same times.
##' @param average Logical; if `TRUE` (default), the arrows are averaged over
##'   the selected time steps. If `FALSE`, one panel per time step.
##' @param cor Optional scaling factor for arrow lengths. If `NULL`, the longest
##'   arrow is scaled to one grid cell width.
##' @param col Colour of the arrows. Default is `"black"`.
##' @param alpha Transparency value. Currently not used directly in the plotting
##'   call. Default is `0.5`.
##' @param lwd Line width of the arrows. Default is `1`.
##' @param main Main title. Default: `NULL`, the name of the component, or
##'   `"Advection"` for the sum of all three. With several panels it is drawn
##'   once above them, and a vector with one entry per panel replaces the
##'   per-panel titles instead. `""` draws no titles at all, also none of the
##'   per-panel labels (component, time or season), e.g. to add your own with
##'   [graphics::title()].
##' @param plot_land Logical; if `TRUE`, land masses are added using
##'   [plot_land()]. Default is `FALSE`.
##' @param image_bg Logical; if `TRUE` (default), a colour image of the speed is
##'   drawn underneath the arrows. It is skipped when the speed is the same in
##'   every cell (e.g. a constant drift alone), since a flat raster carries no
##'   information; the value is stated above the panel instead.
##' @param col_bg Colour palette for the image of the speed. Default: `NULL`, a
##'   light teal sequential palette shared by the plots of estimated quantities
##'   ([plot_advection()], [plot_diffusion()], [plot_pref_grid()]), so that they
##'   are set apart from the input data drawn by [plot_cov()] and [plot_flow()].
##' @param legend Logical; if `TRUE`, a colour bar is drawn (see `scale`),
##'   labelled with the units (space units per time unit, e.g. `km/month`).
##'   Default: `NULL`, `TRUE` when `auto_layout = TRUE`. Never drawn with
##'   `add = TRUE` or `image_bg = FALSE`.
##' @param scale Colour scale of a figure with several panels: `"shared"`
##'   (default), one range for all panels and a single colour bar; `"panel"`,
##'   one range and colour bar per panel. The arrow lengths stay on one scale
##'   either way.
##' @param auto_layout Logical; if `TRUE` (default), the panel layout is set and
##'   restored afterwards.
##' @param add Logical; if `TRUE`, the arrows are added to an existing plot.
##'   Default: `FALSE`.
##' @param xlab,ylab Axis labels. If `NULL` (default), `"x"` and `"y"` with the
##'   spatial units in brackets, e.g. `"x [km]"` (`"lon [°]"` for degrees).
##' @param xaxt,yaxt Axis types, passed to [base::plot()]. Default: `"s"`.
##' @param bg Optional background colour for the plotting device.
##' @param ... Additional arguments passed to [base::plot()] when a new plot is
##'   created.
##'
##' @details
##' The arrows show velocities in space units per time unit of the model. The
##' taxis includes the scaling parameter `kappa`; since only the product
##' `kappa * alpha` is identifiable (see [default_par()]), it is invariant to the
##' value `kappa` was fixed at, unlike the preference curve drawn by
##' [plot_pref_func()].
##'
##' When a drawn component varies by season (seasonal preference functions,
##' `conf$n_seasons`, or seasonal transport and constant drift,
##' `conf$n_seasons_transport`), one panel per season is drawn at the middle of
##' the season, over the seasons of all drawn components combined. Otherwise
##' the components are evaluated at the prediction times, averaged
##' (`average = TRUE`) or one panel each. The panels share their axes, the arrow
##' scale and (with `scale = "shared"`) the colour scale.
##'
##' @return Invisibly `NULL`. Called for its side effect of producing a plot.
##'
##' @seealso [get_advection()], [plot_flow()], [plot_diffusion()]
##'
##' @export
plot_advection <- function(x,
                           components = c("taxis", "transport", "constant"),
                           separate = FALSE,
                           select = NULL,
                           select_sea = NULL,
                           times = NULL,
                           average = TRUE,
                           cor = NULL,
                           col = "black",
                           alpha = 0.5,
                           lwd = 1,
                           main = NULL,
                           plot_land = FALSE,
                           image_bg = TRUE,
                           col_bg = NULL,
                           legend = NULL,
                           scale = c("shared", "panel"),
                           auto_layout = TRUE,
                           add = FALSE,
                           xlab = NULL,
                           ylab = NULL,
                           xaxt = "s",
                           yaxt = "s",
                           bg = NULL,
                           ...) {

  if (!inherits(x, c("admove", "admove_sim"))) {
    stop("'x' must be a fitted model (admove) or a simulation (admove_sim).",
         call. = FALSE)
  }
  components <- .check_advection_components(components)
  scale <- match.arg(scale)
  map_labs <- .map_labs(x)
  if (is.null(xlab)) xlab <- map_labs[1]
  if (is.null(ylab)) ylab <- map_labs[2]
  if (is.null(col_bg)) col_bg <- .est_col()
  if (is.null(legend)) legend <- isTRUE(auto_layout)
  legend <- legend && image_bg && !add

  dat <- x$dat
  pgrid <- dat$pred$grid
  if (separate) {
    has <- .advection_has(x)
    components <- components[has[components]]
    if (length(components) == 0L) {
      stop("The model has none of the requested components.", call. = FALSE)
    }
  }

  ## the times of the panels: given, seasons, or prediction times
  sea <- list(n = 1L)
  if (!is.null(times)) {
    t_panel <- times
    avg <- isTRUE(average) && length(t_panel) > 1L
    t_lab <- if (avg) "" else .time_labels(times, tref(dat))
  } else {
    sea <- .advection_seasons(x, components)
    if (sea$n > 1L) {
      if (is.null(select_sea)) select_sea <- seq_len(sea$n)
      if (any(select_sea < 1L | select_sea > sea$n)) {
        stop("'select_sea' must be seasons 1 to ", sea$n, ".", call. = FALSE)
      }
      t_panel <- sea$t[select_sea]
      t_lab <- paste0("Season ", select_sea, " [",
                      round(sea$breaks[select_sea], 2), ", ",
                      round(sea$upper[select_sea], 2), ")")
      avg <- FALSE
    } else {
      if (is.null(select)) select <- seq_along(dat$pred$time)
      t_panel <- dat$pred$time[select]
      avg <- isTRUE(average) && length(t_panel) > 1L
      t_lab <- if (avg) "" else .time_labels(t_panel, tref(dat))
    }
  }

  comp <- .advection_components(x, t_panel, components)
  if (avg) {
    comp <- lapply(comp, function(a) {
      array(c(rowMeans(a[, , 1L, drop = FALSE]), rowMeans(a[, , 2L, drop = FALSE])),
            c(dim(a)[1L], 1L, 2L))
    })
    t_lab <- ""
  }
  nt <- dim(comp[[1L]])[2L]

  ## the vectors of the panels: ncell x npanel, time-major (all components of
  ## the first time, then the second time, ...)
  if (separate) {
    vx <- do.call(cbind, lapply(seq_len(nt), function(k)
      vapply(comp, function(a) a[, k, 1L], numeric(nrow(pgrid$xygrid)))))
    vy <- do.call(cbind, lapply(seq_len(nt), function(k)
      vapply(comp, function(a) a[, k, 2L], numeric(nrow(pgrid$xygrid)))))
    vx <- matrix(vx, nrow(pgrid$xygrid))
    vy <- matrix(vy, nrow(pgrid$xygrid))
    lab_comp <- rep(unname(.advection_component_labels[components]), nt)
    lab_time <- rep(t_lab, each = length(components))
  } else {
    tot <- Reduce(`+`, comp)
    vx <- matrix(tot[, , 1L], nrow(pgrid$xygrid))
    vy <- matrix(tot[, , 2L], nrow(pgrid$xygrid))
    lab_comp <- NULL
    lab_time <- t_lab
  }
  n_panels <- ncol(vx)

  ## main = "" from the caller: no titles at all (the NULL default below can
  ## also become "", which keeps the per-panel labels)
  no_titles <- identical(main, "")
  if (is.null(main)) {
    main <- if (separate) "" else if (setequal(components, c("taxis", "transport", "constant"))) {
      "Advection"
    } else paste(.advection_component_labels[components], collapse = " + ")
  }

  ## the panels share their limits: axes and axis labels only on the outer
  ## panels, the main title once above the whole figure
  shared <- auto_layout && !add && n_panels > 1L
  main_outer <- shared && length(main) != n_panels && nzchar(main[1L])
  bar_outer <- shared && legend && scale == "shared"
  panel_lab <- vapply(seq_len(n_panels), function(i) {
    parts <- c(if (!is.null(lab_comp)) lab_comp[i], lab_time[i])
    parts <- parts[nzchar(parts)]
    paste(parts, collapse = ", ")
  }, character(1L))
  mains <- .advection_panel_titles(main, panel_lab, shared, no_titles)

  if (auto_layout && !add) {
    opar <- par(no.readonly = TRUE)
    on.exit(suppressWarnings(graphics::par(opar)))
    mfrow <- if (n_panels == 1L) c(1, 1) else if (separate && nt > 1L) {
      c(nt, length(components))
    } else n2mfrow(n_panels, asp = 2)
    if (shared) {
      par(mfrow = mfrow,
          mar = c(0.3, 0.3, 1.4, if (legend && !bar_outer) 4.5 else 0.3),
          oma = c(3, 3.5, if (main_outer) 2 else 0, if (bar_outer) 5 else 0.5),
          mgp = c(2, 0.5, 0),
          tcl = -0.3)
    } else {
      par(mfrow = mfrow)
      if (legend) .mar_legend()
    }
  }

  mag_all <- sqrt(vx^2 + vy^2)
  if (is.null(cor)) {
    max_mag <- suppressWarnings(max(mag_all, na.rm = TRUE))
    cor <- if (is.finite(max_mag) && max_mag > 0) dat$grid$cellsize[1] / max_mag else 1
  }
  zlim_mag <- .field_zlim(mag_all)
  ncol_lay <- par("mfrow")[2L]
  units_lab <- .rate_units(x)

  for (i in seq_len(n_panels)) {

    if (add && i > 1L) {
      ## advance to the next panel in the caller's layout, so that each panel
      ## is overlaid on its own
      mfg <- par("mfg")
      nc <- mfg[4L]; nr <- mfg[3L]
      r <- mfg[1L]; co <- mfg[2L] + 1L
      if (co > nc) { co <- 1L; r <- r + 1L }
      if (r <= nr) par(mfg = c(r, co, nr, nc))
    }

    mag <- mag_all[, i]
    mag_const <- .is_constant_field(mag)

    if (!add) {
      if (!is.null(bg)) graphics::par(bg = bg)
      plot(NA,
           xlim = pgrid$xrange,
           ylim = pgrid$yrange,
           xlab = if (shared) "" else xlab,
           ylab = if (shared) "" else ylab,
           xaxt = if (shared) "n" else xaxt,
           yaxt = if (shared) "n" else yaxt,
           main = if (shared) "" else mains[i],
           asp = 1,
           ...)
      if (shared) {
        ## x axis on the lowest panel of each column, y axis on the first
        if (xaxt != "n" && i + ncol_lay > n_panels) axis(1)
        if (yaxt != "n" && (i - 1L) %% ncol_lay == 0L) axis(2)
        title(main = mains[i], line = 0.3, font.main = 1, cex.main = 1)
      }
      lg <- if (plot_land) .land_under(sref(dat))
      ## a spatially constant speed (e.g. a constant drift alone, or a model
      ## without any of the components) would colour every cell the same;
      ## state the value instead of drawing a flat raster
      if (image_bg && !mag_const) {
        ig <- pgrid$igrid
        z <- matrix(NA_real_, length(pgrid$xgr) - 1L, length(pgrid$ygr) - 1L)
        z[cbind(ig$idx, ig$idy)] <- mag
        zlim_i <- if (scale == "panel") .field_zlim(mag) else zlim_mag
        if (!is.null(zlim_i)) {
          image(pgrid$xgr, pgrid$ygr, z, col = col_bg, zlim = zlim_i, add = TRUE)
          if (legend && !bar_outer) .color_bar(col_bg, zlim_i, lab = units_lab)
        }
      }
    }
    if (plot_land) {
      ## added to a plot whose values are drawn: coastline only
      .land_coast(if (add) .land_pieces(sref(dat)) else lg)
    }

    if (all(mag == 0, na.rm = TRUE)) {
      ## zero-length arrows draw a degenerate dot and warn once per cell; mark
      ## the cells instead so that the grid stays visible
      points(pgrid$xygrid[, 1], pgrid$xygrid[, 2], col = col, pch = 16, cex = 0.2)
    } else {
      ## cells with (near) zero speed draw nothing; drop the per-arrow warning
      withCallingHandlers(
        arrows(pgrid$xygrid[, 1],
               pgrid$xygrid[, 2],
               pgrid$xygrid[, 1] + vx[, i] * cor,
               pgrid$xygrid[, 2] + vy[, i] * cor,
               col = col,
               lwd = lwd,
               length = .1),
        warning = function(w) {
          if (grepl("zero-length arrow", conditionMessage(w)))
            invokeRestart("muffleWarning")
        })
    }
    if (mag_const && !add) .add_const_note(mag[1L], "|speed|", inside = shared)
    if (!add) box(lwd = 1.5)
  }

  if (bar_outer && !is.null(zlim_mag)) .color_bar_outer(col_bg, zlim_mag, lab = units_lab)
  if (shared) {
    if (main_outer) mtext(main[1L], 3, 0.5, outer = TRUE, font = 2)
    mtext(xlab, 1, 2, outer = TRUE)
    mtext(ylab, 2, 2.2, outer = TRUE)
  }

  invisible(NULL)
}


## Title of each panel of plot_advection(): main with the panel's label
## (component, time or season) in brackets, the label alone when the main
## title is drawn once above shared panels, main itself when it has one entry
## per panel, and nothing when the caller passed main = "".
.advection_panel_titles <- function(main, panel_lab, shared, no_titles = FALSE) {
  n_panels <- length(panel_lab)
  if (no_titles) return(rep("", n_panels))
  if (length(main) == n_panels && n_panels > 1L) return(main)
  vapply(panel_lab, function(pl) {
    if (shared || !nzchar(main[1L])) pl
    else if (nzchar(pl)) paste0(main[1L], " (", pl, ")") else main[1L]
  }, character(1L), USE.NAMES = FALSE)
}


##' @rdname plot_advection
##' @export
plot_taxis <- function(x, select = NULL, select_sea = NULL, average = TRUE,
                       main = "Taxis", ...) {
  if (!inherits(x, c("admove", "admove_sim"))) {
    stop("'x' must be a fitted model (admove) or a simulation (admove_sim).",
         call. = FALSE)
  }
  if (!.use_taxis(x$dat, x$conf)) {
    stop("The model has no taxis (conf$taxis is empty).", call. = FALSE)
  }
  plot_advection(x, components = "taxis", select = select,
                 select_sea = select_sea, average = average, main = main, ...)
}


##' @rdname plot_advection
##' @param constant Logical; if `TRUE` (default), `plot_transport()` adds the
##'   constant drift to the transport by the flow fields.
##' @export
plot_transport <- function(x, select = NULL, select_sea = NULL, average = TRUE,
                           constant = TRUE, main = NULL, ...) {
  if (!inherits(x, c("admove", "admove_sim"))) {
    stop("'x' must be a fitted model (admove) or a simulation (admove_sim).",
         call. = FALSE)
  }
  has <- .advection_has(x)
  comps <- c(if (has[["transport"]]) "transport",
             if (constant && has[["constant"]]) "constant")
  if (length(comps) == 0L) {
    stop("The model has no transport (no field in conf$transport",
         if (constant) " and no constant drift", ").", call. = FALSE)
  }
  if (is.null(main)) {
    main <- if (length(comps) == 2L) "Transport + constant drift"
            else unname(.advection_component_labels[comps])
  }
  plot_advection(x, components = comps, select = select,
                 select_sea = select_sea, average = average, main = main, ...)
}


## The components a quantity of plot_fit(), plot_compare() and
## plot_compare_one() draws.
.quantity_components <- function(quantity) {
  switch(quantity,
         taxis = "taxis",
         transport = c("transport", "constant"),
         advection = c("taxis", "transport", "constant"))
}
