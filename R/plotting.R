

##' Plot land masses in the current plotting region
##'
##' @description
##' Add land polygons to an existing plot, using the spatial reference stored in
##' `sref`. Land is transformed to the requested coordinate reference system,
##' optionally rescaled to match the plotting units, cropped to the current plot
##' extent, and then added to the active graphics device.
##'
##' @param sref Optional spatial reference object, typically as returned by
##'   [sref()]. It should contain at least a valid CRS in `sref$crs`, and may
##'   also contain plotting units in `sref$units` and a scaling factor in
##'   `sref$crs_scale`.
##' @param col Fill colour for land polygons. Default is
##'   `grDevices::adjustcolor(grey(0.7), 0.5)`.
##' @param border Border colour for land polygons. Default is `grey(0.5)`.
##' @param download_map Logical; if `TRUE`, the land map is downloaded if needed.
##'   Otherwise, a locally available map is used when possible. Default is
##'   `FALSE`.
##' @param scale Numeric map scale passed to the internal land-data loader.
##'   Default is `110`.
##' @param verbose Logical; if `TRUE`, informative messages are printed.
##'   Default is `TRUE`.
##' @param warn_once Logical; if `TRUE`, warnings about missing CRS information
##'   are printed only once per session. Default is `TRUE`.
##'
##' @details
##' The function requires package \pkg{sf}. If `sref` does not contain a valid
##' CRS, no land is plotted. The land polygons are transformed to the requested
##' CRS, optionally multiplied by `sref$crs_scale`, and cropped to the current
##' plotting region defined by `par("usr")`.
##'
##' For geographic coordinate systems, the plotting extent is truncated to valid
##' longitude and latitude ranges before cropping.
##'
##' To add land to a map of values, such as a gridded covariate, draw the land
##' before the values and only its coastline (`col = NA`) after them. Filled
##' land drawn on top hides values near the coast and suggests there are none.
##'
##' For projected coordinate systems, the land is first cut down to the
##' geographic footprint of the plotting region and only then transformed.
##' Projecting the whole world into a local CRS is not safe: polygon rings that
##' cross the projection's antimeridian come out as degenerate shapes spanning
##' the map, which can leave the entire region drawn as land.
##'
##' @return
##' Invisibly returns `NULL`. Called for its side effect of adding land masses
##' to an existing plot.
##'
##' @export
plot_land <- function(sref = NULL,
                      col = grDevices::adjustcolor(grey(0.7), 0.5),
                      border = grey(0.5),
                      download_map = FALSE,
                      scale = 110,
                      verbose = TRUE,
                      warn_once = TRUE) {
  g <- .land_pieces(sref, download_map = download_map, scale = scale,
                    verbose = verbose, warn_once = warn_once)
  .draw_land(g, col = col, border = border)
  invisible(NULL)
}


## Land under a field of values: the fill is drawn now, and the coastline only
## after the values with .land_coast(g, border). Filled land drawn over a
## raster hides the values of cells that straddle the coast and suggests there
## are none. Returns the land pieces for .land_coast(); NULL when there are
## none, which .land_coast() then ignores. See dev/code_notes.org, "Land in
## spatial plots".
.land_under <- function(sref, col = grDevices::adjustcolor(grey(0.7), 0.5),
                        verbose = TRUE) {
  g <- .land_pieces(sref, verbose = verbose)
  .draw_land(g, col = col, border = NA)
  invisible(g)
}

.land_coast <- function(g, border = grey(0.5)) {
  .draw_land(g, col = NA, border = border)
}

.draw_land <- function(g, col, border) {
  for (gi in g) plot(gi, add = TRUE, col = col, border = border)
  invisible(NULL)
}


## Land polygons in the current plotting window (par("usr")), in grid units,
## as a list of geometries ready to draw (NULL when there is no land to draw).
.land_pieces <- local({
  warned_no_crs <- FALSE

  function(sref = NULL,
           download_map = FALSE,
           scale = 110,
           verbose = TRUE,
           warn_once = TRUE) {

    if (!requireNamespace("sf", quietly = TRUE)) {
      stop("Package 'sf' is required to plot land with CRS support. Please install it.")
    }

    crs <- if (!is.null(sref)) sref$crs else NULL
    units <- if (!is.null(sref)) sref$units else NULL
    crs_scale <- if (!is.null(sref)) sref$crs_scale else NULL

    if (is.null(crs) || all(is.na(crs)) || all(!nzchar(as.character(crs)))) {
      if (isTRUE(verbose) && (!isTRUE(warn_once) || !isTRUE(warned_no_crs))) {
        message("No valid crs provided in sref. Don't know how to plot land.")
        warned_no_crs <<- TRUE
      }
      return(invisible(NULL))
    } else {
      crs <- sf::st_crs(crs)
      if (is.na(crs)) stop("Invalid 'crs' provided.")
    }

    if (is.null(units)) units <- "degree"
    if (is.null(crs_scale)) crs_scale <- 1

    usr <- par("usr")  ## c(x1, x2, y1, y2)

    is_longlat <- isTRUE(sf::st_is_longlat(crs))


    ## Work on the bare geometry: cropping an sf data frame fails when one row
    ## splits into several features, which is exactly what happens to the single
    ## global land feature.
    land_g <- sf::st_geometry(.get_land(download_map, scale = scale))

    ## Never project the whole world into a local CRS: every polygon ring that
    ## crosses the projection's antimeridian (lon_0 + 180) comes out as a
    ## degenerate shape spanning the map, and st_make_valid() then merges those
    ## into one blob that can cover the entire plotting window -- the map is then
    ## drawn as all land, no sea. Cut the land down to the window's geographic
    ## footprint first, so only nearby polygons are ever projected.
    if (!is_longlat) {
      land_g <- .crop_land_to_window(land_g, usr, crs, crs_scale)
    }

    land_fix <- sf::st_make_valid(sf::st_transform(land_g, crs))

    ## crs_scale maps: CRS-units -> grid-units
    ## For CRS in meters and grid in km: crs_scale = 0.001
    if (!isTRUE(all.equal(crs_scale, 1))) {
      land_fix <- land_fix * crs_scale
    }

    if (is_longlat) {
      usr[3] <- max(-90, usr[3])
      usr[4] <- min( 90, usr[4])

      ## Split any polygon crossing the antimeridian (e.g. Fiji) at +/-180 so
      ## none spans the whole globe; otherwise such a polygon is drawn as a
      ## full-width horizontal sliver.
      land_fix <- suppressWarnings(sf::st_wrap_dateline(land_fix))

      ## Crop with planar semantics, as .crop_land_to_window() does: under s2
      ## the edges of the crop box are geodesics, so in a wide window the
      ## southern edge bows north and land below it disappears (Central America
      ## in the wide map panels of plot_tag_resid()). Only the crop: splitting
      ## at the dateline above needs s2, else Fiji is drawn as a band across
      ## the map. Polygons made valid under s2 need not be valid to GEOS.
      s2_old <- suppressMessages(sf::sf_use_s2(FALSE))
      on.exit(suppressMessages(sf::sf_use_s2(s2_old)), add = TRUE)
      land_fix <- suppressMessages(suppressWarnings(sf::st_make_valid(land_fix)))
    }

    ## Crop land to a longitude window [x1, x2] (in the [-180, 180] frame for
    ## geographic coordinates), shifting the result east by `offset` degrees.
    ## The offset lets the region east of +180 be taken from its [-180, 180]
    ## equivalent and drawn continuously across the dateline.
    draw_window <- function(x1, x2, offset) {
      if (x2 <= x1) return(NULL)
      bb <- sf::st_bbox(c(
        xmin = x1, xmax = x2,
        ymin = usr[3], ymax = usr[4]
      ), crs = sf::st_crs(land_fix))
      ## planar lon/lat is intended (s2 off above): drop sf's notice about it
      cr <- try(suppressMessages(suppressWarnings(
        sf::st_crop(land_fix, sf::st_as_sfc(bb)))), silent = TRUE)
      if (inherits(cr, "try-error")) {
        warning("Couldn't plot land masses. Check the spatial reference info: sref(x).")
        return(NULL)
      }
      if (length(cr) == 0) return(NULL)
      if (offset != 0) cr <- cr + c(offset, 0)
      cr
    }

    pieces <- if (is_longlat && usr[2] > 180) {
      ## Window crosses the antimeridian: the part up to +180, then the part
      ## beyond it from its negative-longitude equivalent, shifted east.
      list(draw_window(max(-180, usr[1]), 180, 0),
           draw_window(max(-180, usr[1] - 360), usr[2] - 360, 360))
    } else if (is_longlat) {
      list(draw_window(max(-180, usr[1]), min(180, usr[2]), 0))
    } else {
      list(draw_window(usr[1], usr[2], 0))
    }
    pieces <- Filter(Negate(is.null), pieces)
    if (length(pieces)) pieces
  }
})


## Restrict geographic land polygons to the part of the world covered by the
## current plotting window, so that only that part is ever projected into a
## local CRS. See the comment in plot_land() for why projecting the whole world
## is not an option.
##
## `usr` is par("usr") in grid units, `crs` the target CRS and `crs_scale` the
## CRS-units -> grid-units factor. The window rectangle is densified before
## being transformed back to lon/lat, because in a projected CRS the geographic
## footprint of a rectangle is curved and its corners alone understate it.
##
## Returns `land_g` unchanged whenever the window cannot be mapped back to
## lon/lat, so a failure here costs accuracy rather than the whole plot.
.crop_land_to_window <- function(land_g, usr, crs, crs_scale = 1) {

  if (!requireNamespace("sf", quietly = TRUE)) return(land_g)

  win <- try(sf::st_as_sfc(sf::st_bbox(c(xmin = usr[1L] / crs_scale,
                                         xmax = usr[2L] / crs_scale,
                                         ymin = usr[3L] / crs_scale,
                                         ymax = usr[4L] / crs_scale),
                                       crs = crs)),
             silent = TRUE)
  if (inherits(win, "try-error")) return(land_g)

  step <- max(diff(usr[1:2]), diff(usr[3:4])) / (50 * crs_scale)
  if (is.finite(step) && step > 0) {
    seg <- try(sf::st_segmentize(win, dfMaxLength = step), silent = TRUE)
    if (!inherits(seg, "try-error")) win <- seg
  }

  win_ll <- try(suppressWarnings(sf::st_transform(win, sf::st_crs(land_g))),
                silent = TRUE)
  if (inherits(win_ll, "try-error") || length(win_ll) == 0L) return(land_g)

  bb <- sf::st_bbox(win_ll)
  if (any(!is.finite(as.numeric(bb)))) return(land_g)

  ## The footprint splits into an eastern and a western part when it straddles
  ## the antimeridian; each part gets its own longitude window, since their
  ## common bounding box would span the globe and crop nothing at all.
  wrapped <- try(suppressWarnings(sf::st_wrap_dateline(win_ll)), silent = TRUE)
  if (!inherits(wrapped, "try-error")) win_ll <- wrapped
  parts <- try(suppressWarnings(sf::st_cast(win_ll, "POLYGON")), silent = TRUE)
  if (inherits(parts, "try-error")) parts <- win_ll

  pad <- 2
  lon_windows <- lapply(seq_along(parts), function(i) {
    b <- sf::st_bbox(parts[i])
    c(max(-180, b[["xmin"]] - pad), min(180, b[["xmax"]] + pad))
  })

  ymin <- max(-90, bb[["ymin"]] - pad)
  ymax <- min( 90, bb[["ymax"]] + pad)

  ## Crop with planar rather than spherical semantics: under s2 the edges of a
  ## lon/lat "rectangle" are geodesics, so a wide box bows towards the pole and
  ## silently drops land (a full-width box degenerates altogether). Planar
  ## semantics are what a lon/lat bounding box is meant to mean here.
  s2_old <- suppressMessages(sf::sf_use_s2(FALSE))
  on.exit(suppressMessages(sf::sf_use_s2(s2_old)), add = TRUE)

  ## Split polygons that cross +/-180 (e.g. Fiji) before doing anything planar
  ## with them: in the [-180, 180] frame such a polygon is a sliver reaching
  ## right across the map, which survives cropping as a band of "land" through
  ## open ocean. The geographic branch of plot_land() splits them for the same
  ## reason.
  wrap <- try(suppressWarnings(sf::st_wrap_dateline(land_g)), silent = TRUE)
  if (!inherits(wrap, "try-error")) land_g <- wrap

  ## polygons made valid under s2 need not be valid to GEOS
  land_p <- try(suppressWarnings(sf::st_make_valid(land_g)), silent = TRUE)
  if (inherits(land_p, "try-error")) return(land_g)

  ## Covering every longitude means the window wraps right around a pole-centred
  ## projection. The pole is then inside the window but outside the latitude
  ## range of the window edges, so the band has to be extended to reach it --
  ## and the land must not be cut at all: a cut along any meridian leaves a
  ## boundary that closes across the pole, filling the polar ocean with land.
  ## Whole polygons are safe here, because an azimuthal projection about the
  ## pole has no seam line for them to cross, only the opposite pole.
  if (sum(vapply(lon_windows, diff, numeric(1L))) >= 350) {
    if (ymax > 0) ymax <- 90 else ymin <- -90
    return(.land_in_lat_band(land_p, ymin, ymax))
  }

  failed <- FALSE
  crops <- lapply(lon_windows, function(w) {
    if (w[2L] <= w[1L]) return(NULL)
    box <- .lonlat_box(w[1L], w[2L], ymin, ymax, crs = sf::st_crs(land_p))
    cr <- try(suppressMessages(suppressWarnings(sf::st_intersection(land_p, box))),
              silent = TRUE)
    if (inherits(cr, "try-error")) {
      failed <<- TRUE
      return(NULL)
    }
    if (length(cr) == 0L) NULL else cr
  })
  crops <- crops[!vapply(crops, is.null, logical(1L))]

  ## no crops because the window holds no land is a valid answer; no crops
  ## because cropping failed is not, and falls back to the uncropped land
  if (length(crops) == 0L) return(if (failed) land_g else land_p[0L])

  do.call(c, crops)
}


## Whole land polygons reaching into a latitude band, selected by bounding box
## and returned uncut. Used where cutting is not an option (see the pole-wrapping
## case in .crop_land_to_window()); the polygons that survive still exclude the
## far hemisphere, which is what keeps the projection well behaved.
.land_in_lat_band <- function(land_p, ymin, ymax) {

  polys <- try(suppressWarnings(sf::st_cast(land_p, "POLYGON")), silent = TRUE)
  if (inherits(polys, "try-error")) return(land_p)

  lat <- vapply(seq_along(polys), function(i) {
    b <- sf::st_bbox(polys[i])
    c(b[["ymin"]], b[["ymax"]])
  }, numeric(2L))

  keep <- lat[2L, ] >= ymin & lat[1L, ] <= ymax
  if (!any(keep)) return(polys[0L])

  polys[keep]
}


## A lon/lat rectangle whose edges are followed in small steps rather than drawn
## corner to corner. Cutting land along a single long edge would leave a segment
## that projects to a straight line across the map -- a parallel is not straight
## in a projected CRS -- which makes the projected polygon self-intersect and
## come back from st_make_valid() as wedge-shaped artefacts.
##
## The steps are built here rather than with st_segmentize(), whose dfMaxLength
## is metres on geographic coordinates: a value meant as degrees silently asks
## for millions of points.
.lonlat_box <- function(x1, x2, y1, y2, crs, step = 1) {

  nx <- max(2L, ceiling(abs(x2 - x1) / step) + 1L)
  ny <- max(2L, ceiling(abs(y2 - y1) / step) + 1L)
  xs <- seq(x1, x2, length.out = nx)
  ys <- seq(y1, y2, length.out = ny)

  ring <- rbind(cbind(xs, y1),
                cbind(x2, ys[-1L]),
                cbind(rev(xs)[-1L], y2),
                cbind(x1, rev(ys)[-1L]))
  dimnames(ring) <- NULL

  sf::st_sfc(sf::st_polygon(list(ring)), crs = crs)
}



##' Plot diffusion on a spatial grid
##'
##' @description
##' `plot_diffusion()` plots the diffusion component over the spatial prediction
##' grid for a fitted or simulated `admove` object.
##'
##' For fitted `admove` objects, the function plots the predicted diffusion at
##' the selected prediction times, or their average. For `admove_sim` objects,
##' diffusion is reconstructed from the simulated covariates and parameter
##' values.
##'
##' @param x An object of class `admove` or `admove_sim`.
##' @param select Optional index vector specifying which prediction time steps to
##'   plot. If `NULL` (default), all available prediction time steps are used.
##' @param average Logical; if `TRUE` (default), diffusion is averaged over the
##'   selected time steps (geometric mean for fitted objects, arithmetic mean for
##'   simulated ones). If `FALSE`, one panel per selected time step is produced.
##' @param cor Optional scaling factor controlling the size of the diffusion
##'   symbols. If `NULL`, the largest circle is automatically scaled so that its
##'   diameter equals one grid cell width.
##' @param col Colour of the plotted diffusion symbols. Default: `"black"`.
##' @param alpha Transparency value. Currently not used directly in the plotting
##'   call. Default: `0.5`.
##' @param lwd Line width used for the plotted symbols. Default: `1`.
##' @param main Main title of the plot. Default: `"Diffusion"`. With several
##'   panels it is drawn once above them, and a vector with one entry per panel
##'   replaces the per-panel titles instead.
##' @param plot_land Logical; if `TRUE`, land masses are added using
##'   [plot_land()]. Default: `FALSE`.
##' @param image_bg Logical; if `TRUE` (default), a colour image of diffusion
##'   intensity is drawn underneath the circles. It is skipped when diffusion is
##'   the same in every cell (e.g. a single-knot, covariate-independent
##'   diffusion), since a flat raster carries no information; the constant value
##'   is stated above the panel instead.
##' @param col_bg Colour palette for the image of diffusion. Default: `NULL`, a
##'   light teal sequential palette shared by [plot_taxis()],
##'   [plot_advection()], [plot_diffusion()] and [plot_pref_grid()], so that
##'   estimated quantities are set apart from the input data drawn by [plot_cov()]
##'   and [plot_flow()].
##' @param legend Logical; if `TRUE`, a colour bar is drawn (see `scale`),
##'   labelled with the units (squared space units per time unit, e.g.
##'   `km²/month`). Default: `NULL`, which means `TRUE` when `auto_layout = TRUE`
##'   and `FALSE` otherwise (when the caller controls the margins, there may be no
##'   room for the bar). Never drawn with `add = TRUE` or `image_bg = FALSE`.
##' @param scale Colour scale of a figure with several panels: `"shared"`
##'   (default), one range for all panels and a single colour bar to the right
##'   of the figure; `"panel"`, each panel coloured over its own range with its
##'   own colour bar, e.g. when one time step is much weaker than the others
##'   and would look flat on the shared scale. The circle sizes stay on one
##'   scale either way.
##' @param auto_layout Logical; if `TRUE`, graphical parameters are set and
##'   restored automatically; multiple panels are arranged using [n2mfrow()].
##'   Default: `TRUE`.
##' @param add Logical; if `TRUE`, diffusion is added to an existing plot. If
##'   `FALSE` (default), a new plot is created.
##' @param xlab Label for the x-axis. If `NULL` (default), `"x"` with the
##'   spatial units in brackets, e.g. `"x [km]"` (`"lon [°]"` for degrees).
##' @param ylab Label for the y-axis. If `NULL` (default), `"y"` with the
##'   spatial units in brackets, e.g. `"y [km]"` (`"lat [°]"` for degrees).
##' @param xaxt A character specifying the x-axis type, passed to [base::plot()].
##'   Default: `"s"`.
##' @param yaxt A character specifying the y-axis type, passed to [base::plot()].
##'   Default: `"s"`.
##' @param bg Optional background colour for the plotting device. If `NULL`
##'   (default), the current background setting is used.
##' @param ... Additional graphical arguments passed to [base::plot()] when a new plot
##'   is created.
##'
##' @details
##' Diffusion is represented by point sizes on the prediction grid, with larger
##' symbols indicating higher diffusion. For fitted objects, diffusion is based
##' on `x$pred$hD`. For simulated objects, diffusion is reconstructed from the
##' simulation setup using [default_sim_funcs()].
##'
##' If `average = FALSE`, one panel per selected time step is produced, titled
##' with its prediction time as a date at the resolution of the time units (e.g.
##' `"Jan 2007"` for monthly units; `"t = 48.45"` if the time reference has no
##' origin). The panels share their axes, the circle scale and (with
##' `scale = "shared"`) the colour scale of diffusion, so they can be compared
##' directly.
##'
##' @return
##' Invisibly returns `NULL`. Called for its side effect of producing a plot.
##'
##' @export
plot_diffusion <- function(x,
                           select = NULL,
                           average = TRUE,
                           cor = NULL,
                           col = "black",
                           alpha = 0.5,
                           lwd = 1,
                           main = "Diffusion",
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

  map_labs <- .map_labs(x)
  if (is.null(xlab)) xlab <- map_labs[1]
  if (is.null(ylab)) ylab <- map_labs[2]
  if (is.null(col_bg)) col_bg <- .est_col()
  ## the bar needs the right margin, which is only set with auto_layout
  if (is.null(legend)) legend <- isTRUE(auto_layout)
  legend <- legend && image_bg && !add
  scale <- match.arg(scale)

  if (!inherits(x, c("admove", "admove_sim")))
    stop("Don't know how to plot diffusion for this object. Only implemented yet for objects of class `admove` or `admove_sim`.")

  if (inherits(x, "admove")) {

    if (is.null(x$pred$hD))
      stop("No diffusion predictions in 'x'; run add_predictions() first.")
    if (is.null(select)) select <- seq_along(x$dat$pred$time)
    pgrid <- x$dat$pred$grid
    ptime <- x$dat$pred$time
    ## average on the log scale (geometric mean over time)
    logD <- x$pred$hD[, select, drop = FALSE]
    D <- if (average) as.matrix(exp(rowMeans(logD))) else exp(logD)

  } else {

    grid <- x$grid
    cov <- x$cov
    par <- x$par_true
    dat <- x$dat
    funcs <- NULL

    if(is.null(par)) stop("No parameters provided! Use par = list() to specify parameters for diffusion.")

    par <- default_sim_par(par)
    pgrid <- dat$pred$grid
    ptime <- dat$pred$time
    if (is.null(select)) select <- seq_along(ptime)

    conf <- x$conf
    funcs <- default_sim_funcs(dat, conf, par, funcs)

    D <- sapply(ptime[select],
                function(t) apply(pgrid$xygrid, 1,
                                  function(x) exp(funcs$dif(as.matrix(x),t)[1])))
    D <- if (average) as.matrix(rowMeans(as.matrix(D))) else as.matrix(D)
  }

  n_panels <- ncol(D)
  ## a constant D gets no image, so no colour bar (and no margin for it)
  if (.is_constant_field(D)) legend <- FALSE

  ## the panels share their limits: draw axes and axis labels only on the outer
  ## panels and the main title once above the whole figure
  shared <- auto_layout && !add && n_panels > 1L
  main_outer <- shared && length(main) != n_panels && nzchar(main[1L])
  ## one colour bar for all panels, in the right outer margin
  bar_outer <- shared && legend && scale == "shared"

  if (average) {
    mains <- main[1L]
  } else {
    t_lab <- .time_labels(ptime[select], tref(x$dat))
    mains <- if (n_panels > 1L && length(main) == n_panels) {
      main
    } else if (shared) {
      t_lab
    } else if (nzchar(main[1L])) {
      paste0(main[1L], " (", t_lab, ")")
    } else {
      rep(main[1L], n_panels)
    }
  }

  if(auto_layout){
    opar <- par(no.readonly = TRUE)
    on.exit(suppressWarnings(graphics::par(opar)))
    mfrow <- if (n_panels == 1L || add) c(1, 1) else n2mfrow(n_panels, asp = 2)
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

  ## one colour scale for D in all panels (scale = "shared"), like the circle
  ## sizes, which stay common with scale = "panel" too
  zlim_dif <- .field_zlim(D)
  ncol_lay <- par("mfrow")[2L]

  for (i in seq_len(n_panels)) {

    dif <- D[, i]
    dif_const <- .is_constant_field(dif)

    if (!add) {
      if(!is.null(bg)){
        graphics::par(bg = bg)
      }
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
    }

    ## one scale for all panels (so circle sizes compare across time steps);
    ## needs an open plot for the character size, hence set in the first panel
    if (is.null(cor)) {
      max_size <- max(sqrt(D), na.rm = TRUE)
      char_u <- graphics::par("cxy")[1]
      cor <- if (is.finite(max_size) && max_size > 0 && is.finite(char_u) && char_u > 0)
        (pgrid$cellsize[1] / char_u) / max_size else 1
    }

    lg <- if (plot_land && !add) .land_under(sref(x$dat$grid))
    ## a spatially constant D would colour every cell identically; state the
    ## value instead of drawing a flat raster that reads as "no signal"
    if (image_bg && !add && !dif_const) {
      ig <- pgrid$igrid
      z <- matrix(NA_real_, length(pgrid$xgr) - 1L,
                  length(pgrid$ygr) - 1L)
      z[cbind(ig$idx, ig$idy)] <- dif
      zlim_i <- if (scale == "panel") .field_zlim(dif) else zlim_dif
      image_args <- list(pgrid$xgr, pgrid$ygr, z,
                         col = col_bg,
                         add = TRUE)
      image_args$zlim <- zlim_i
      do.call(image, image_args)
      if (legend && !bar_outer && !is.null(zlim_i))
        .color_bar(col_bg, zlim_i, lab = .rate_units(x, sq = TRUE))
    }

    if (plot_land) {
      ## added to a plot whose values are drawn: coastline only
      .land_coast(if (add) .land_pieces(sref(x$dat$grid)) else lg)
    }

    points(pgrid$xygrid[,1],
           pgrid$xygrid[,2],
           col = col,
           lwd = lwd,
           cex = sqrt(dif) * cor)

    if (dif_const && !add) {
      .add_const_note(dif[1L], "D")
    }

    if(!add) box(lwd = 1.5)
  }

  if (bar_outer && !is.null(zlim_dif))
    .color_bar_outer(col_bg, zlim_dif, lab = .rate_units(x, sq = TRUE))
  if (shared) {
    if (main_outer) mtext(main[1L], 3, 0.5, outer = TRUE, font = 2)
    mtext(xlab, 1, 2, outer = TRUE)
    mtext(ylab, 2, 2.2, outer = TRUE)
  }
}





##' Compare a single quantity across fitted or simulated admove objects
##'
##' @description
##' `plot_compare_one()` provides a compact plotting interface for comparing a
##' single quantity across multiple fitted or simulated \emph{admove} objects.
##' Depending on the selected `quantity`, the function compares habitat
##' preference functions, taxis, diffusion, or parameter estimates.
##'
##' The input can be supplied either as individual `admove` / `admove_sim`
##' objects or as a list of such objects.
##'
##' @param fit An object of class `admove` or `admove_sim`, or a list of such
##'   objects.
##' @param ... Additional `admove` or `admove_sim` objects to compare.
##' @param quantity Character string specifying which quantity to compare.
##'   Currently implemented options are:
##'   \itemize{
##'     \item `"pref"` for habitat preference functions,
##'     \item `"taxis"` for taxis,
##'     \item `"transport"` for transport by the flow fields plus the constant
##'       drift,
##'     \item `"advection"` for the advection (taxis, transport and constant
##'       drift; see [plot_advection()]),
##'     \item `"pref_dif"` for the diffusion as a function of the covariates,
##'     \item `"dif"` for diffusion, and
##'     \item `"par"` for parameter estimates.
##'   }
##' @param plot_land Logical; if `TRUE`, add land masses to spatial plots using
##'   [plot_land()]. Default: `FALSE`.
##' @param auto_layout Logical; if `TRUE`, restore graphical parameters on exit.
##'   Default: `TRUE`.
##' @param asp Positive numeric value giving the target aspect ratio
##'   (columns / rows) of the plot arrangement. Default: `2`.
##' @param col Vector of colours used for the different objects being compared.
##'   By default, colours are taken from `.est_line_cols(10)`, starting
##'   with black.
##' @param lty Vector of line types used for the different objects being
##'   compared. Default: `1:10`.
##' @param cor_tax Optional scaling factor for taxis arrows. If `NULL`
##'   (default), the longest arrow over all objects and panels is scaled to
##'   one grid cell width, so that arrow lengths compare.
##' @param cor_dif Optional scaling factor for diffusion symbols. If `NULL`
##'   (default), the largest circle is automatically scaled to one grid cell
##'   width.
##' @param cor_transport,cor_adv Optional scaling factors for the transport
##'   and the advection arrows. If `NULL` (default), the longest arrow over
##'   all objects and panels is scaled to one grid cell width.
##' @param plot.legend Logical or integer indicating whether, or which, legend
##'   should be plotted. Default: `1`.
##' @param bg Optional background colour for the plotting device. Default:
##'   `NULL`.
##' @param panel_lab Optional character string added as a panel label in the
##'   top-left corner of the plot. Default: `NULL`.
##' @param select Optional index vector specifying which prediction time steps to
##'   use for spatial quantities. If `NULL` (default), all available prediction
##'   time steps are used.
##'
##' @return
##' No return value. Called for its side effect of producing a comparison plot.
##'
##' @details
##' For `quantity = "pref"`, habitat preference curves are overlaid in a single
##' panel. For `"taxis"`, `"transport"`, `"advection"` and `"dif"`, spatial
##' movement components are compared on the prediction grid; objects without
##' the component are left out, and seasonal panels follow the first object
##' that has it. For `quantity = "par"`,
##' fitted parameter estimates are shown, with confidence intervals for fitted
##' `admove` objects where available.
##'
##' Simulated objects of class `admove_sim` can be included in the comparison,
##' allowing direct visual comparison between simulated and fitted quantities.
##'
##' @export
plot_compare_one <- function(fit, ...,
                             quantity = c("pref","taxis","transport",
                                          "advection","pref_dif","dif",
                                          "par"),
                             plot_land = FALSE,
                             auto_layout = TRUE,
                             asp = 2,
                             col = .est_line_cols(10),
                             lty = 1:10,
                             cor_tax = NULL,
                             cor_dif = NULL,
                             cor_transport = NULL,
                             cor_adv = NULL,
                             plot.legend = 1,
                             panel_lab = NULL,
                             select = NULL,
                             bg = NULL) {

  ## all objects named: none matches `fit`, they all arrive in `...`.
  ## Otherwise `fit` is the first unnamed object, which is put back at the
  ## position it was typed at.
  if(missing(fit)){
    fitlist <- list(...)
  }else{
    if (inherits(fit, c("admove", "admove_sim"))) {
      fit_l <- list(fit)
    } else if (inherits(fit, "list")) {
      fit_l <- fit
    } else stop("Please provide fitted admove objects either individually or as list.")
    pos <- .fit_arg_position(sys.call(),
                             setdiff(names(formals(sys.function())),
                                     c("fit", "...")))
    fitlist <- append(list(...), fit_l, after = pos - 1L)
  }

  sim_ind <- lapply(fitlist, function(x) inherits(x, "admove_sim"))

  quantity <- match.arg(quantity)
  n <- length(fitlist)

  ## Preference functions: one panel per field, matched across the objects by
  ## field name (their roles can differ); an object without that field in the
  ## role draws nothing there. 'select' indexes the role of the first object.
  pref_panels <- function(type) {
    role <- if (type == "taxis") "tax" else "dif"
    nms_of <- lapply(fitlist, .role_field_names, role = role)
    fields <- if (!is.null(select)) nms_of[[1L]][select] else unique(unlist(nms_of))
    lim <- unlist(lapply(seq_len(n), function(i) {
      s <- match(fields, nms_of[[i]])
      s <- s[!is.na(s)]
      if (length(s) > 0L) {
        plot_pref_func(fitlist[[i]], type = type, select = s,
                       return_limits = TRUE)$ylim
      }
    }))
    ylims <- range(lim, na.rm = TRUE)
    for (k in seq_along(fields)) {
      first <- TRUE
      for (i in seq_len(n)) {
        j <- match(fields[k], nms_of[[i]])
        if (is.na(j)) next
        args <- list(fitlist[[i]], type = type, select = j,
                     cols = if (n == 1L) col[k] else col[i],
                     auto_layout = FALSE, bg = bg)
        if (first) {
          args <- c(args, list(main = "", panel_lab = panel_lab[k],
                               ylim = ylims))
          first <- FALSE
        } else {
          args <- c(args, list(add = TRUE, lty = lty[i]))
        }
        do.call(plot_pref_func, args)
      }
    }
  }

  if (quantity == "pref") pref_panels("taxis")

  ## diffusion as a function of the field(s) (the diffusion spline)
  if (quantity == "pref_dif") pref_panels("diffusion")

  if (quantity %in% c("taxis", "transport", "advection")) {
    ## only the objects that have the component(s); one panel per season of the
    ## first of them, all objects overlaid at the same times before advancing
    ## to the next panel (as plot_pref_func(), so no par(mfg = ) back-navigation)
    comps <- .quantity_components(quantity)
    keep <- which(vapply(fitlist, function(x)
      inherits(x, c("admove", "admove_sim")) && any(.advection_has(x)[comps]),
      logical(1L)))
    if (length(keep) == 0L) return(invisible(NULL))
    fit1 <- fitlist[[keep[1L]]]
    sea <- .advection_seasons(fit1, comps)
    cor_q <- switch(quantity, taxis = cor_tax, transport = cor_transport,
                    advection = cor_adv)
    ## one arrow scale for all objects and panels, so that their lengths
    ## compare (plot_advection() would scale each call to its own maximum)
    if (is.null(cor_q)) {
      max_speed <- max(vapply(keep, function(i) {
        x <- fitlist[[i]]
        if (sea$n > 1L) .advection_max_speed(x, comps, sea$t)
        else .advection_max_speed(x, comps, x$dat$pred$time, average = TRUE)
      }, numeric(1L)), na.rm = TRUE)
      cor_q <- if (is.finite(max_speed) && max_speed > 0) {
        fit1$dat$grid$cellsize[1] / max_speed
      } else 1
    }

    for (s in seq_len(sea$n)) {
      lab_s <- if (!is.null(panel_lab) && s <= length(panel_lab)) panel_lab[s] else NULL
      plot_advection(fit1, components = comps, col = col[keep[1L]],
                     main = "",
                     cor = cor_q,
                     select_sea = if (sea$n > 1L) s,
                     auto_layout = FALSE,
                     plot_land = plot_land,
                     bg = bg)
      if (!is.null(lab_s)) add_lab(lab_s)
      for (i in keep[-1L]) {
        plot_advection(fitlist[[i]], components = comps, add = TRUE,
                       col = col[i],
                       cor = cor_q,
                       ## the times of the first object's panel, also when this
                       ## object has other seasons
                       times = if (sea$n > 1L) sea$t[s] else fitlist[[i]]$dat$pred$time,
                       auto_layout = FALSE,
                       plot_land = plot_land,
                       bg = bg)
      }
    }
  }

  if(quantity == "dif"){

    plot_diffusion(fitlist[[1]],
                   col = col[1], lty = lty[1],
                   cor = cor_dif,
                   main = "",
                   auto_layout = FALSE,
                   plot_land = plot_land,
                   bg = bg)
    if (n > 1) {
      for (i in 2:n) {
        plot_diffusion(fitlist[[i]], add = TRUE,
                       col = col[i], lty = lty[i],
                       cor = cor_dif,
                       auto_layout = FALSE,
                       plot_land = plot_land,
                       bg = bg)
      }
    }
    if (!is.null(panel_lab)) add_lab(panel_lab)
  }

  if(quantity == "par"){

    idx <- which(sapply(fitlist, function(x) inherits(x, "admove")))
    if(length(idx) > 0){
      pars <- unique(unlist(lapply(fitlist[idx], .get_par_names)))
    }


    tmp <- lapply(fitlist, function(x) {
      if (inherits(x, "admove_sim")) {
        nam <- names(x$par_true)
        map <- names(x$map)[match(nam,names(x$map))]
        map <- map[!is.na(map)]
        notMapped <- unlist(lapply(x$map[map], function(x) !is.na(x) & !duplicated(x)))
        ## mapped <- unlist(x$map[map])
        ## mapped <- is.na(mapped)
        pars <- unlist(x$par_true)
        pars <- pars[names(pars) %in% names(notMapped)[notMapped]]
        ## ind <- unlist(sapply(c("beta","logSdO"),
        ##                      function(x) grep(x, names(pars))))
        ## if (length(ind) > 0) {
        ##   pars[ind] <- exp(pars[ind])
        ## }
        lo <- pars
        hi <- pars
      } else if(inherits(x, "admove")) {
        nam <- unique(names(x$opt$par))
        map <- names(x$map)[match(nam,names(x$map))]
        map <- map[!is.na(map)]
        notMapped <- unlist(lapply(x$map[map], function(x) !is.na(x) & !duplicated(x)))
        if (is.null(x$pl)) {
          pars <- unlist(x$opt$par)
        } else {
          pars <- unlist(x$pl[nam])
        }
        pars <- pars[names(pars) %in% names(notMapped)[notMapped]]
        sds <- unlist(x$plsd[nam])
        sds <- sds[names(sds) %in% names(notMapped)[notMapped]]
        lo <- pars - 1.96 * sds
        hi <- pars + 1.96 * sds
        ## ind <- unlist(sapply(c("beta","logSdO"),
        ##                      function(x) grep(x, names(pars))))
        ## if(length(ind) > 0){
        ##   lo[ind] <- exp(pars[ind] - 1.96 * sds[ind])
        ##   hi[ind] <- exp(pars[ind] + 1.96 * sds[ind])
        ##   pars[ind] <- exp(pars[ind])
        ## }
      }
      return(c(pars,lo,hi))
    })

    r <- range(unlist(tmp), na.rm = TRUE)
    pad <- 0.1 * diff(r)
    ylim <- c(r[1] - pad, r[2] + pad)
    xlim <- c(1, max(unique(unlist(lapply(tmp, function(x)
      length(unique(names(x)))))))) + 0.5 * c(-1,1)

    i = 1
    if (inherits(fitlist[[i]], "admove_sim")){

      nam <- names(fitlist[[i]]$par_true)

      map <- names(fitlist[[i]]$map)[match(nam,names(fitlist[[i]]$map))]
      map <- map[!is.na(map)]
      notMapped <- unlist(lapply(fitlist[[i]]$map[map], function(x) !is.na(x) & !duplicated(x)))
      ## mapped <- unlist(fitlist[[i]]$map[map])
      ## mapped <- is.na(mapped)

      pars <- unlist(fitlist[[i]]$par_true[nam])
      pars <- pars[names(pars) %in% names(notMapped)[notMapped]]


        ## ind <- unlist(sapply(c("beta","logSdO"),
        ##                      function(x) grep(x, names(pars))))
        ## if (length(ind) > 0) {
        ##   pars[ind] <- exp(pars[ind])
        ## }

      ## ind <- which(names(pars) %in% c("beta","logSdO"))
      ## if(length(ind) > 0){
      ##   pars[ind] <- exp(pars[ind])
      ## }

    }else if(inherits(fitlist[[i]], "admove")){

      nam <- unique(names(fitlist[[i]]$opt$par))

      map <- names(fitlist[[i]]$map)[match(nam,names(fitlist[[i]]$map))]
      map <- map[!is.na(map)]
      ## mapped <- unlist(fitlist[[i]]$map[map])
      ## mapped <- is.na(mapped)
      notMapped <- unlist(lapply(fitlist[[i]]$map[map], function(x) !is.na(x) & !duplicated(x)))

      if(is.null(fitlist[[i]]$pl)){
        pars <- unlist(fitlist[[i]]$opt$par)
      }else{
        pars <- unlist(fitlist[[i]]$pl[nam])
      }

      pars <- pars[names(pars) %in% names(notMapped)[notMapped]]
      sds <- unlist(fitlist[[i]]$plsd[nam])
      sds <- sds[names(sds) %in% names(notMapped)[notMapped]]
      lo <- pars - 1.96 * sds
      hi <- pars + 1.96 * sds
      ##   ind <- unlist(sapply(c("beta","logSdO"),
      ##                        function(x) grep(x, names(pars))))
      ## if(length(ind) > 0){
      ##   lo[ind] <- exp(pars[ind] - 1.96 * sds[ind])
      ##   hi[ind] <- exp(pars[ind] + 1.96 * sds[ind])
      ##   pars[ind] <- exp(pars[ind])
      ## }

    }

    ## labs keeps the element names of unlist(pl) as keys, used further below to
    ## match the parameters of the remaining objects
    labs <- names(pars)
    names(labs) <- names(notMapped)[notMapped]

    ## axis labels are the row names used by summary(), so that both refer to
    ## coupled parameters in the same way (e.g. "gamma3,6" for x/y transport)
    axis_labs <- .par_display_labels(fitlist[[i]], labs)

    if(!is.null(bg)){
      graphics::par(bg = bg)
    }
    plot(seq(pars), pars,
         ty = "n",
         xlim = xlim,
         xaxt = "n",
         ylim = ylim,
         xlab = "Parameter",
         ylab = "Value")
    ## if(!is.null(bg)){
    ##     usr <- par("usr")
    ##     rect(usr[1], usr[3], usr[2], usr[4], col = bg, border = NA)
    ## }
    ## gap.axis = 0: R otherwise drops labels that come close (e.g. the last
    ## one, "logSdO1,2", next to "gamma1,2")
    axis(1, at = seq(pars), labels = axis_labs, gap.axis = 0, cex.axis = 0.85)

    addi <- seq(-0.1, 0.1, length.out = n)

    if(inherits(fitlist[[i]], "admove") && length(lo) > 0){
      arrows(seq(pars) + addi[i], lo,
             seq(pars) + addi[i], hi,
             length = 0.1,
             angle = 90,
             code = 3,
             col = col[i])
    }
    points(seq(pars) + addi[i], pars, col = col[i])

    if(n > 1){
      for(i in 2:n){
        if(inherits(fitlist[[i]], "admove_sim")){
          pars <- unlist(fitlist[[i]]$par_true)
        ## ind <- unlist(sapply(c("beta","logSdO"),
        ##                      function(x) grep(x, names(pars))))

        ##   if(length(ind) > 0){
        ##     pars[ind] <- exp(pars[ind])
        ##   }
          pars <- pars[match(names(labs), names(pars))]
        }else if(inherits(fitlist[[i]], "admove")){

          nam <- unique(names(fitlist[[i]]$opt$par))

          ## by name, at the positions of the first object: dropping only
          ## the fixed elements kept the second element of coupled ones
          ## (gamma x/y), which shifted every later parameter by one
          pars <- unlist(fitlist[[i]]$pl[nam])
          sds <- unlist(fitlist[[i]]$plsd[nam])
          pars <- pars[match(names(labs), names(pars))]
          sds <- sds[match(names(labs), names(sds))]
          lo <- pars - 1.96 * sds
          hi <- pars + 1.96 * sds
        ## ind <- unlist(sapply(c("beta","logSdO"),
        ##                      function(x) grep(x, names(pars))))

        ##   if(length(ind) > 0){
        ##     lo[ind] <- exp(pars[ind] - 1.96 * sds[ind])
        ##     hi[ind] <- exp(pars[ind] + 1.96 * sds[ind])
        ##     pars[ind] <- exp(pars[ind])
        ##   }
          arrows(seq(pars) + addi[i], lo,
                 seq(pars) + addi[i], hi,
                 length = 0.1,
                 angle = 90,
                 code = 3,
                 col = col[i])
        }
        points(seq(pars) + addi[i], pars, col = col[i])
      }
    }
    box(lwd = 1.5)
    if (!is.null(panel_lab)) add_lab(panel_lab)
  }
}


## Position of the argument matched to `fit` among the objects of a
## plot_compare() call (arguments other than the formals in `other`): the one
## named `fit`, or else the first unnamed one. 1 when the call cannot tell,
## e.g. when it forwards `...` from another function.
.fit_arg_position <- function(call, other) {
  args <- as.list(call)[-1L]
  if (length(args) == 0L) return(1L)
  if (any(vapply(args, identical, logical(1), as.name("...")))) return(1L)
  nm <- names(args)
  if (is.null(nm)) nm <- rep("", length(args))
  nm <- nm[!nm %in% other]
  pos <- which(nm == "fit")
  if (length(pos) == 0L) pos <- which(nm == "")
  if (length(pos) == 0L) 1L else pos[1L]
}


##' Compare fitted and simulated admove objects
##'
##' @description
##' Create comparison plots for one or more fitted or simulated `admove`
##' objects. Depending on `quantity`, the function can compare habitat
##' preference, taxis, diffusion, or parameter estimates across objects.
##' Multiple requested quantities are arranged automatically in a multi-panel
##' layout.
##'
##' @param fit Either a single object of class `admove` or `admove_sim`, or a
##'   list of such objects. If a named list is supplied, names are used in the
##'   legend.
##' @param ... Additional `admove` or `admove_sim` objects to compare.
##' @param quantity Character vector specifying which quantities to compare.
##'   Implemented options are:
##'   \describe{
##'     \item{`"pref"`}{Habitat preference.}
##'     \item{`"taxis"`}{Taxis.}
##'     \item{`"transport"`}{Transport by the flow fields plus the constant
##'       drift.}
##'     \item{`"advection"`}{Advection: taxis, transport and constant drift
##'       added up (not drawn by default; see [plot_advection()]).}
##'     \item{`"dif"`}{Diffusion.}
##'     \item{`"par"`}{Parameter estimates.}
##'   }
##'   Multiple quantities can be selected. Quantities that none of the objects
##'   has are left out.
##' @param plot_land Logical; if `TRUE`, land masses are added to spatial plots
##'   using [plot_land()]. Default is `FALSE`.
##' @param auto_layout Logical; if `TRUE`, the plot layout and graphical
##'   parameters are set automatically. Default is `TRUE`.
##' @param col Colours used for the different objects being compared. Defaults to
##'   `admove:::.est_line_cols(10)`, starting with black.
##' @param cor_dif Optional scaling factor for diffusion symbols. If `NULL`,
##'   the default internal scaling is used.
##' @param cor_tax,cor_transport,cor_adv Optional scaling factors for the
##'   taxis, transport and advection arrows. If `NULL`, the longest arrow over
##'   all objects and panels is scaled to one grid cell width, so that arrow
##'   lengths compare.
##' @param asp Positive numeric value giving the target aspect ratio
##'   (columns / rows) for the plot arrangement. Default is `2`.
##' @param plot.legend Logical or integer controlling legend placement. If set
##'   to `1` (default), a shared legend is drawn in a separate layout panel. If
##'   set to `2`, the legend is added within the final plot panel.
##' @param bg Optional background colour for the plotting device. If `NULL`
##'   (default), the current background setting is used.
##'
##' @details
##' If `auto_layout = TRUE`, the function arranges the requested comparison plots
##' automatically. For spatial quantities, land can optionally be added via
##' [plot_land()]. Simulated objects of class `admove_sim` can be compared
##' directly with fitted objects of class `admove`.
##'
##' When `plot.legend = 1`, a shared legend is drawn below the plots. Objects
##' passed with a name (e.g. `plot_compare(KF = fit1, CTMC = fit2)`) are
##' labelled by it; unnamed fitted objects are labelled `"Fit 1"`, `"Fit 2"`,
##' ... in order, and unnamed simulated objects `"Sim"`. The objects are
##' plotted in the order they are given, also when only some are named.
##'
##' @return
##' Invisibly returns `NULL`. Called for its side effect of producing plots.
##'
##' @export
plot_compare <- function(fit, ...,
                         quantity = c("pref","taxis","transport",
                                      "dif","par"),
                         plot_land = FALSE,
                         auto_layout = TRUE,
                         col = .est_line_cols(10),
                         cor_dif = NULL,
                         cor_tax = NULL,
                         cor_transport = NULL,
                         cor_adv = NULL,
                         asp = 2,
                         plot.legend = 1,
                         bg = NULL) {

  ## all objects named: none matches `fit`, they all arrive in `...`.
  ## Otherwise `fit` is the first unnamed object, which is put back at the
  ## position it was typed at.
  if(missing(fit)){
    fitlist <- list(...)
  }else{
    if (inherits(fit, c("admove", "admove_sim"))) {
      fit_l <- list(fit)
    } else if (inherits(fit, "list")) {
      fit_l <- fit
    } else stop("Please provide fitted admove objects either individually or as list.")
    pos <- .fit_arg_position(sys.call(),
                             setdiff(names(formals(sys.function())),
                                     c("fit", "...")))
    fitlist <- append(list(...), fit_l, after = pos - 1L)
  }

  sim_ind <- lapply(fitlist, function(x) inherits(x, "admove_sim"))

  quantity <- match.arg(quantity, c("pref", "taxis", "transport", "advection",
                                    "dif", "par"), several.ok = TRUE)

  ## drop the spatial components no object has (an empty or misleading panel
  ## otherwise), and "pref" without taxis fields (conf$taxis empty)
  objs <- Filter(function(x) inherits(x, c("admove", "admove_sim")), fitlist)
  has_q <- function(comps) any(vapply(objs, function(x)
    any(.advection_has(x)[comps]), logical(1L)))
  for (q in intersect(quantity, c("taxis", "transport", "advection"))) {
    if (!has_q(.quantity_components(q))) quantity <- quantity[quantity != q]
  }
  if ("pref" %in% quantity && !has_q("taxis")) quantity <- quantity[quantity != "pref"]

  if (length(quantity) == 0L)
    stop("Nothing to plot: the requested quantities are not available ",
         "(no object has taxis fields, flow fields or a constant drift).")

  nq <- length(quantity)

  if(!is.null(bg)){
    graphics::par(bg = bg)
  }

  ## one 'pref' panel per taxis field of any object (matched by name); the
  ## spatial components get one panel per season of the first object that has
  ## them (as plot_compare_one() draws them)
  n_pref <- length(unique(unlist(lapply(objs, .role_field_names, role = "tax"))))
  n_sea <- function(q) {
    comps <- .quantity_components(q)
    ref <- Filter(function(x) any(.advection_has(x)[comps]), objs)
    if (length(ref) == 0L) 0L else .advection_seasons(ref[[1L]], comps)$n
  }
  panels_per_q <- vapply(quantity, function(q) {
    if (q == "pref") n_pref
    else if (q %in% c("taxis", "transport", "advection")) as.integer(n_sea(q))
    else 1L
  }, integer(1L))
  total_panels <- sum(panels_per_q)

  if(auto_layout){
    opar <- par(no.readonly = TRUE)
    on.exit(suppressWarnings(graphics::par(opar)))
    mfrow <- n2mfrow(total_panels, asp = asp)
    par(mar = c(4.5,4,1,1)+0.1, oma = c(1,1,1,1))
    if(as.integer(plot.legend) == 1){
      cells <- rep(0L, prod(mfrow))
      cells[seq_len(total_panels)] <- seq_len(total_panels)
      layout(rbind(matrix(cells,
                          nrow = mfrow[1],
                          ncol = mfrow[2],
                          byrow = TRUE),
                   rep(total_panels + 1L, mfrow[2])),
             heights = c(rep(1, mfrow[1]), 0.15))
    }else{
      layout(matrix(seq_len(total_panels),
                    nrow = mfrow[1],
                    ncol = mfrow[2],
                    byrow = TRUE))
    }
  }

  panel_start <- cumsum(c(0L, panels_per_q[-nq]))
  all_labs <- if (nq > 1L) LETTERS[seq_len(total_panels)] else NULL
  for(i in 1:nq){
    q_labs <- if (!is.null(all_labs)) all_labs[panel_start[i] + seq_len(panels_per_q[i])] else NULL
    plot_compare_one(fitlist,
                     quantity = quantity[i],
                     col = col,
                     plot.legend = as.integer(plot.legend) == 2 && i == nq,
                     plot_land = plot_land,
                     auto_layout = FALSE,
                     panel_lab = q_labs,
                     cor_dif = cor_dif,
                     cor_tax = cor_tax,
                     cor_transport = cor_transport,
                     cor_adv = cor_adv,
                     bg = bg)
  }

  if(as.integer(plot.legend) == 1){
    ## objects without a name get a default label; given names are kept
    nms <- names(fitlist)
    if (is.null(nms)) nms <- rep("", length(fitlist))
    default <- ifelse(unlist(sim_ind), "Sim",
                      paste0("Fit ", cumsum(!unlist(sim_ind))))
    leg.text <- ifelse(is.na(nms) | nms == "", default, nms)

    par(mar = c(1,5,0,0))
    plot.new()
    legend("center", legend = leg.text,
           lwd = 2,
           horiz = TRUE,
           bty = "s",
           box.lwd = 1.5,
           col = col[1:length(fitlist)],
           bg = "white")
  }
}




## CTMC probability maps of tag predictions, for plot_tag_pred(): one panel per
## shown observation (at most n_time_steps, evenly spread over the tag), with
## a single tag spread over a grid of panels and several tags one row each.
## `info` is attr(tag_predictions(), "ctmc"). The release panel shows the track
## only: the location is known there.
.plot_tag_pred_maps <- function(x, info, ids, n_time_steps, plot_land,
                                land_col, land_border, col, min_prob, legend,
                                xlab, ylab, asp) {

  if (is.null(col)) col <- .est_col()
  if (!is.numeric(min_prob) || length(min_prob) != 1L || !(min_prob > 0) ||
        min_prob >= 1)
    stop("'min_prob' must be a single number in (0, 1).", call. = FALSE)

  ids <- ids[ids %in% names(info$dist)]
  if (length(ids) == 0L) {
    stop("No predicted distributions for the requested tag(s).", call. = FALSE)
  }
  dl <- info$dist[ids]
  grid <- info$grid

  n_row <- length(ids)
  ## columns are capped at the most observations any shown tag has, so
  ## n_time_steps is an upper bound rather than a fixed width
  max_nobs <- max(vapply(dl, function(d) nrow(d$tag), integer(1)))
  n_col <- min(as.integer(n_time_steps), max_nobs)
  panel_obs <- function(d) {
    nobs <- nrow(d$tag)
    if (n_col >= nobs) seq_len(nobs) else round(seq(1L, nobs, length.out = n_col))
  }

  ## one log10 colour scale for every panel shown: a distribution spreads out
  ## over time, so its later panels would wash out on a linear scale
  pmax_shown <- max(vapply(dl, function(d) {
    j <- setdiff(panel_obs(d), 1L)
    if (length(j) == 0L) 0 else max(d$prob[, j])
  }, numeric(1)))
  zlim <- if (pmax_shown > min_prob) log10(c(min_prob, pmax_shown)) else NULL
  use_legend <- legend && !is.null(zlim)

  on_grid <- function(p) {
    ct <- grid$celltable
    ok <- !is.na(ct)
    ct[ok] <- p[ct[ok]]
    ct
  }
  xrange <- grid$xrange + c(-0.05, 0.05) * diff(grid$xrange)
  yrange <- grid$yrange + c(-0.05, 0.05) * diff(grid$yrange)
  sr <- if (plot_land) sref(x$dat)
  tr <- tref(x)

  draw_panel <- function(d, shown, j, lab) {
    tag <- d$tag
    plot(NA, NA, xlim = xrange, ylim = yrange, asp = 1,
         xaxt = "n", yaxt = "n", xlab = "", ylab = "")
    .prob_image(info$xg, info$yg, if (j > 1L) on_grid(d$prob[, j]),
                zlim, col, sr, land_col, land_border)
    points(tag$x[shown], tag$y[shown], type = "b",
           col = adjustcolor("grey20", 0.3))

    ## an ambiguous observation: every candidate position is a possible
    ## recovery, drawn sized by probability, so the panel does not imply the
    ## tag was recovered at the candidate that happens to be in this row
    ev <- .tag_events(tag)
    sib <- which(ev == ev[j])
    if (length(sib) > 1L) {
      pr <- .na_zero(tag[["prob"]][sib])
      if (max(pr) <= 0) pr <- rep(1, length(sib))
      pr <- pr / max(pr)
      points(tag$x[sib], tag$y[sib], col = adjustcolor("black", 0.5),
             pch = 1, cex = 0.6 + 1.0 * pr)
    }
    points(tag$x[j], tag$y[j], col = "black", pch = 16, cex = 1.2)
    title(main = lab, line = 0.3, font.main = 1, cex.main = 0.9)
    box(lwd = 1.5)
  }

  mfrow <- if (n_row == 1L) n2mfrow(n_col, asp = asp) else c(n_row, n_col)
  one <- n_row == 1L
  par(mfrow = mfrow, mar = c(0.2, 0.2, 1.4, 0.2),
      oma = c(3.5, 4, if (one) 2 else 0.5, if (use_legend) 5 else 1),
      mgp = c(2, 0.5, 0), tcl = -0.3)

  nc <- mfrow[2L]
  n_grid <- prod(mfrow)
  p <- 0L
  for (r in seq_len(n_row)) {
    d <- dl[[r]]
    shown <- panel_obs(d)
    lab_t <- .time_labels(d$tag$t, tr)
    lab_t[1L] <- paste(lab_t[1L], "(release)")
    for (q in seq_len(n_col)) {
      p <- p + 1L
      if (q > length(shown)) {
        plot.new()
        next
      }
      j <- shown[q]
      draw_panel(d, shown, j, paste0(if (!one) paste0(ids[r], ": "), lab_t[j]))
      col_p <- ((p - 1L) %% nc) + 1L
      if (p + nc > n_grid) axis(1)
      if (col_p == 1L) axis(2)
    }
  }
  for (q in seq_len(n_grid - p)) plot.new()

  mtext(xlab, 1, 2, outer = TRUE)
  mtext(ylab, 2, 2.5, outer = TRUE)
  if (one) mtext(paste("Tag", ids[1L]), 3, 0.5, outer = TRUE, font = 2)
  if (use_legend) .log_color_bar(col, zlim, "probability")

  invisible(NULL)
}


##' Add a label to a plot
##'
##' @param lab label to be added
##'
##' @export
add_lab <- function(lab){
  legend("topleft", legend = lab,
         bg = "white", x.intersp = -0.4,
         cex = 1.8, text.font = 2)
}


## Cell probabilities (or expected counts) on a log10 colour scale, into an
## open panel: land filled underneath, the image, the coastline on top. Opaque
## land over the image would hide the probability of cells that straddle the
## coast. Values below zlim[1] (log10) are left blank. `z` is a matrix on the
## grid (NULL draws land only); `sref` NULL draws no land.
.prob_image <- function(xg, yg, z, zlim, col, sref = NULL,
                        land_col = grey(0.85), land_border = grey(0.3)) {

  lg <- if (!is.null(sref)) .land_under(sref, land_col)

  if (!is.null(z) && !is.null(zlim)) {
    lz <- log10(z)
    lz[!is.finite(lz) | lz < zlim[1]] <- NA
    image(xg, yg, pmin(lz, zlim[2]), zlim = zlim, col = col, add = TRUE)
  }

  .land_coast(lg, land_border)

  invisible(NULL)
}


## Ticks at whole powers of ten for a log10 colour bar, labelled with the
## values; one call for the shared bar of several panels.
.log_color_bar <- function(col, zlim, lab) {
  at <- ceiling(zlim[1]):floor(zlim[2])
  if (length(at) < 2L) at <- NULL
  .color_bar_outer(col, zlim, lab = lab, at = at,
                   fmt = function(a) formatC(10^a, format = "g"))
}


## TRUE when a spatial field takes the same value everywhere. Such a field
## carries no spatial information, so the raster background would be a single
## flat colour that is easily misread as "no signal" rather than "constant".
.is_constant_field <- function(z) {
  z <- z[is.finite(z)]
  if (length(z) < 2L) return(TRUE)
  r <- range(z)
  diff(r) <= 1e-8 * max(1, abs(r[1L]))
}


## Colour range of a field (all panels, or one panel with scale = "panel"):
## NULL when it has no finite values or no spread, so no image or bar is drawn.
.field_zlim <- function(z) {
  r <- suppressWarnings(range(z, na.rm = TRUE, finite = TRUE))
  if (!all(is.finite(r)) || diff(r) == 0) NULL else r
}


## Palette for the estimated (or simulated true) movement components:
## advection and its components, diffusion and preference surfaces, and
## capture rates. Deliberately
## distinct from the input data palettes (viridis in plot_cov(), YlOrRd in
## plot_flow(), reversed magma in plot_effort()), so estimates are not
## mistaken for data. Only the lighter half of the reversed
## ramp: beyond it Mako turns slate-purple and black arrows and circles drawn on
## top disappear. Opaque (no alpha), so the colour bar matches the image exactly.
.est_col <- function(n = 100) {
  grDevices::colorRampPalette(hcl.colors(100, "Mako", rev = TRUE)[1:50])(n)
}


## Palette for effort fields (input data): reversed magma, so low effort is pale
## and fishing hot spots dark, distinct from covariates (viridis). Stops copied
## from viridisLite::magma(11) (hcl.colors() has no magma); the two darkest are
## dropped so land borders and points drawn on hot spots stay visible, and the
## palest so low-effort cells stay distinct from a white background.
.effort_col <- function(n = 100) {
  grDevices::colorRampPalette(c("#FECE91", "#FE9F6D", "#F76F5C",
                                "#DE4968", "#B63679", "#8C2981", "#641A80",
                                "#3B0F70"))(n)
}


## Line and arrow colours for estimates drawn on (or next to) .est_col()
## surfaces: black for a single fit, then colours that stay visible on the light
## teal. darkorange is left out, it marks the true values of a simulation.
.est_line_cols <- function(n = 1) {
  rep_len(c("black", "firebrick3", "goldenrod3", "mediumorchid3", "grey50"), n)
}


## Units of a rate for the colour bar: speed (space/time) or, with `sq = TRUE`,
## diffusivity (space^2/time). NULL if the units are unknown.
.rate_units <- function(x, sq = FALSE) {
  us <- .pred_units(x, "space")
  ut <- .pred_units(x, "time")
  if (length(us) != 1L || length(ut) != 1L || is.na(us) || is.na(ut) ||
        !nzchar(us) || !nzchar(ut)) return(NULL)
  paste0(us, if (sq) "\u00b2", "/", ut)
}


## Right margin for a single panel with a colour bar: at least 4.5 lines.
.mar_legend <- function() {
  mar <- par("mar")
  mar[4L] <- max(mar[4L], 4.5)
  par(mar = mar)
}


## Note in the corner of a spatial panel stating the constant value of a field
## that has no spatial variation, so a uniform panel is not mistaken for a
## missing or failed one.
.add_const_note <- function(value, what, digits = 3, inside = FALSE) {
  txt <- if (isTRUE(all.equal(unname(value), 0)))
    paste0(what, " = 0 everywhere")
  else
    paste0(what, " = ", signif(value, digits), " (constant)")
  ## just above the panel box, so the note never sits on top of the field; in
  ## a panel of a shared layout the title takes that line, so inside the box
  if (inside) {
    mtext(txt, side = 3, line = -1, adj = 0.97, cex = 0.7, font = 3)
  } else {
    mtext(txt, side = 3, line = 0.1, adj = 1, cex = 0.7, font = 3)
  }
}





##' Plot habitat preference functions
##'
##' @description
##' Plot estimated or simulated habitat preference functions against covariate
##' values for taxis or diffusion. The function can display one or several
##' covariate-specific preference functions, optionally with confidence bands for
##' fitted `admove` objects.
##'
##' @param x An object of class `admove` or `admove_sim`.
##' @param type Character string specifying which preference function to plot:
##'   `"taxis"` (default) or `"diffusion"`.
##' @param select Optional index vector specifying which covariates to plot. If
##'   `NULL`, all available covariates for the selected `type` are shown.
##' @param main Optional main title. Can be a single character string or a
##'   character vector with one title per panel. If `NULL`, covariate names are
##'   used where available.
##' @param cols Colours used for the plotted preference functions (lines, with
##'   the confidence band in the same colour, transparent). Default: `"black"`.
##' @param lwd Line width. Default is `1`.
##' @param ci Confidence level for pointwise confidence intervals. Default is
##'   `0.95`.
##' @param auto_layout Logical; if `TRUE`, the plotting layout is set
##'   automatically. Default is `TRUE`.
##' @param add Logical; if `TRUE`, the preference function is added to an
##'   existing plot. If `FALSE` (default), a new plot is created.
##' @param xlab Label for the x-axis. If `NULL` (default), the covariate name
##'   from `dat$cov` is used for each panel; falls back to `"Covariate"` when no
##'   name is available.
##' @param ylab Label for the y-axis. Default is `"Preference"`.
##' @param bg Optional background colour for the plotting device. If `NULL`
##'   (default), the current background setting is used.
##' @param ylim Optional y-axis limits.
##' @param xlim Optional x-axis limits.
##' @param return_limits Logical; if `TRUE`, no plot is produced and a list with
##'   `xlim` and `ylim` is returned instead. Default is `FALSE`.
##' @param data.range Logical; if `TRUE`, x-axis limits are based on the range of
##'   the observed covariate data rather than the prediction grid. Default is
##'   `FALSE`.
##' @param asp Positive numeric value giving the target aspect ratio
##'   (columns / rows) for multi-panel plot arrangements. Default is `2`.
##' @param leg_ncol Number of columns in the legend when seasonal curves are
##'   shown. Default is `1`.
##' @param panel_lab Optional character string added as a panel label in the
##'   top-left corner of the plot. Default is `NULL`.
##' @param ... Additional arguments passed to [base::plot()] when a new plot is
##'   created.
##'
##' @details
##' For fitted objects of class `admove`, the function plots estimated
##' preference functions based on predicted values stored in the fitted object.
##' If standard deviations are available, pointwise confidence bands are drawn.
##'
##' For simulated objects of class `admove_sim`, the function reconstructs the
##' corresponding preference function directly from the simulated spline knots
##' and coefficients.
##'
##' If multiple seasonal curves are available for a covariate, they are shown as
##' separate line types, and a legend is added.
##'
##' For `type = "taxis"` the curve is the habitat preference function \eqn{h}
##' *without* the taxis scaling parameter `kappa`: taxis itself is
##' \eqn{\kappa \nabla h}, and only the product `kappa * alpha` is identifiable
##' (see [default_par()]). The y-axis is therefore in units of "preference per
##' unit kappa", and its height depends on the value `kappa` was fixed at. Two
##' fits of the same model with different `par$logKappa` produce curves of
##' identical shape but different scale; multiply by `exp(fit$pl$logKappa)`
##' before comparing them, or use [plot_taxis()], which already includes
##' `kappa`. The current value is shown by `summary()` as `kappa (fixed scale)`.
##'
##' @return
##' Invisibly returns `NULL` when plotting. If `return_limits = TRUE`, returns a
##' list with components `xlim` and `ylim`.
##'
##' @export
plot_pref_func <- function(x,
                           type = "taxis",
                           select = NULL,
                           main = NULL,
                           cols = "black",
                           lwd = 1,
                           ci = 0.95,
                           auto_layout = TRUE,
                           add = FALSE,
                           panel_lab = NULL,
                           xlab = NULL,
                           ylab = "Preference",
                           bg = NULL,
                           ylim = NULL,
                           xlim = NULL,
                           return_limits = FALSE,
                           data.range = FALSE,
                           asp = 2,
                           leg_ncol = 1,
                           ...) {

  main0 <- main
  ylim0 <- ylim

  if (inherits(x, "admove") || inherits(x, "admove_sim")) {
    if(auto_layout && !return_limits){
      opar <- par(no.readonly = TRUE)
      on.exit(suppressWarnings(graphics::par(opar)))
      par(mfrow = c(1,1))
    }
  }

  if (inherits(x, "admove")) {

    sdr <- x$sdr

    ## the columns of alpha / beta and of the reported preference functions are
    ## the fields of the role, in the order of conf$taxis / conf$diffusion
    roles <- .roles(x$dat, x$conf)
    kn <- .role_knots(x$dat, roles)

    if (type == "taxis") {

      if (is.null(x$par$alpha))
        stop("The model has no taxis (conf$taxis is empty).", call. = FALSE)

      if (is.null(select)) {
        select <- 1:dim(x$par$alpha)[2]
      }

      ind <- if (!is.null(sdr)) which(names(sdr$value) == "pref_taxis_pred") else
        which(names(x$rep) == "pref_taxis_pred")
      par_est <- .fitted_par(x)$alpha[,select,, drop = FALSE]
      knots <- kn$tax[,select]
      ridx <- roles$tax

    } else if(type == "diffusion") {

      if (roles$dif_const)
        stop("The diffusion is constant (conf$diffusion is empty): there is ",
             "no preference function to plot.", call. = FALSE)
      if(is.null(select)){
        select <- 1:ncol(x$par$beta)
      }

      ind <- if (!is.null(sdr)) which(names(sdr$value) == "pref_dif_pred") else
        which(names(x$rep) == "pref_dif_pred")
      par_est <- .fitted_par(x)$beta[,select,, drop = FALSE]
      knots <- kn$dif[,select]
      ridx <- roles$dif

    } else stop("only taxis and diffusion implemented yet.")

    cov_pred <- as.matrix(x$dat$pred$cov)[, ridx, drop = FALSE]

    if (!is.null(sdr)) {
      pref <- sdr$value[ind]
      prefsd <- sdr$sd[ind]
      if (all(is.na(prefsd) | is.nan(prefsd)))
        warning("Standard deviations are not available (NA/NaN); confidence intervals will not be shown.")
      preflow <- pref - qnorm(ci + (1 - ci)/2) * prefsd
      prefup <- pref + qnorm(ci + (1 - ci)/2) * prefsd
    } else {
      fit_rep <- if (!is.null(x$rep)) x$rep else x$obj$report()
      if (type == "taxis") {
        pref <- fit_rep[["pref_taxis_pred"]]
      } else {
        pref <- fit_rep[["pref_dif_pred"]]
      }
      prefsd <- preflow <- prefup <- rep(NA, length(pref))
    }

    pref <- array(pref, dim = c(nrow(cov_pred), ncol(cov_pred), dim(par_est)[3]))
    preflow <- array(preflow, dim = c(nrow(cov_pred), ncol(cov_pred), dim(par_est)[3]))
    prefup <- array(prefup, dim = c(nrow(cov_pred), ncol(cov_pred), dim(par_est)[3]))

    ## restrict the covariate dimension to the requested covariates (par_est and
    ## knots were already subset above), so the per-panel loop indexes 1:length(select)
    ## consistently across all arrays regardless of which covariates are selected
    pref <- pref[, select, , drop = FALSE]
    preflow <- preflow[, select, , drop = FALSE]
    prefup <- prefup[, select, , drop = FALSE]
    cov_pred <- cov_pred[, select, drop = FALSE]

    if(is.null(xlim)) xlim <- apply(cov_pred, 2, range)

    if(data.range){
      xlim <- sapply(unclass(x$dat$cov)[ridx[select]], range, na.rm = TRUE)
    }

    if(is.null(ylim)) ylim <- apply(rbind(apply(pref, 2, range),
                                          apply(preflow, 2, range),
                                          apply(prefup, 2, range)),2,range,
                                    na.rm = TRUE)
    alpha <- 0.15
    if(is.null(cols)) cols <- "black"
    cols <- rep_len(cols, length(select))

    if(return_limits) return(list(xlim = xlim, ylim = ylim))

    if(auto_layout && !return_limits){
      par(mfrow = n2mfrow(length(select), asp))
    }

    if (!inherits(ylim, "matrix")) {
      ylim <- matrix(rep(as.numeric(ylim), length(select)), nrow = 2L)
    }


    cov_nms <- names(x$dat$cov)[ridx]

    for(i in 1:length(select)){

      if (is.null(main0)) {
        main <- ""
      } else if(length(main0) > 1) {
        main <- main0[i]
      }

      xlab_i <- if (is.null(xlab)) {
        nm <- cov_nms[select[i]]
        if (!is.null(nm) && nzchar(nm)) nm else "Covariate"
      } else xlab

      if (!add) {

        if (!is.null(bg)) {
          graphics::par(bg = bg)
        }
        plot(NA, ty = 'n',
             xlim = xlim[,i],
             ylim = ylim[,i],
             xlab = xlab_i,
             ylab = ylab,
             main = main,
             ...)
        if (!is.null(panel_lab) && length(panel_lab) >= i) add_lab(panel_lab[i])
      }

      if (!is.null(sdr)) {
        for (j in 1:dim(par_est)[3]) {
          if (dim(par_est)[3] == 1) {
            polygon(c(cov_pred[,i], rev(cov_pred[,i])),
                    c(preflow[,i,1], rev(prefup[,i,1])),
                    border = NA,
                    col = rgb(t(col2rgb(cols[i]))/255, alpha=alpha))
          } else {
            polygon(c(cov_pred[,i], rev(cov_pred[,i])),
                    c(preflow[,i,j], rev(prefup[,i,j])),
                    border = NA,
                    col = rgb(t(col2rgb(cols[i]))/255, alpha=alpha))
          }

        }
        ## rug(x$dat$cov$cov_obs[,inp$cov$var[i]])
      }

      for (j in 1:dim(par_est)[3]) {
        if (length(select) > 1) {
          knoti <- knots[,i]
          esti <- par_est[,i,j]
        } else {
          knoti <- knots
          esti <- par_est[,,j]
        }
        points(knoti, esti,
               pch = 15 + j, cex = 1.2) ##, col = cols[i])
      }
      for (j in 1:dim(par_est)[3]) {
        lines(cov_pred[,i], pref[,i,j], col = cols[i], lwd = lwd,
              lty = j)
      }

      sb <- x$conf$season_basis
      if (dim(par_est)[3] > 1 && !is.null(sb) && sb != "block") {
        ## smooth basis: each curve is the coefficient set of one season,
        ## centred at the season mid (see plot_pref_season() for the surface)
        nse <- dim(par_est)[3]
        leg_text <- paste0("centre ", .fmt_num((seq_len(nse) - 0.5) *
                                                 x$dat$period / nse))
      } else if (dim(par_est)[3] > 1) {
        tmpi <- c(x$dat$time_spline[[i]], x$dat$period)
        leg_text <- sapply(1:dim(par_est)[3],
                           function(x) paste0("[",tmpi[x],",",
                                              ifelse(x < dim(par_est)[3],
                                                     tmpi[x+1]-1, tmpi[x+1]),"]"))
      }
      if (dim(par_est)[3] > 1) {
        legend("topright", legend = leg_text,
               col = cols[i],
               lty = 1:dim(par_est)[3],
               lwd = lwd,
               bg = "white",
               ncol = leg_ncol)

      }

      if(!add) box(lwd = 1.5)

    }

  } else if(inherits(x, "admove_sim")) {

    grid <- x$grid
    cov <- x$cov
    par <- x$par_true
    dat <- x$dat

    if(is.null(par)) stop("No parameters provided! Use par = list() to specify parameters for taxis.")

    par <- default_sim_par(par)
    conf <- x$conf

    ## the columns of alpha / beta are the fields of the role
    roles <- .roles(dat, conf)
    kn <- .role_knots(dat, roles)
    if (type == "taxis") {
      ## on the roles, not on par: default_sim_par(par) above refills alpha
      if (length(roles$tax) == 0L)
        stop("The model has no taxis (conf$taxis is empty).", call. = FALSE)
      par_sim <- par$alpha
      knots <- kn$tax
      ridx <- roles$tax
    } else if (type == "diffusion") {
      if (roles$dif_const)
        stop("The diffusion is constant (conf$diffusion is empty): there is ",
             "no preference function to plot.", call. = FALSE)
      par_sim <- par$beta
      knots <- kn$dif
      ridx <- roles$dif
    } else stop("only taxis and diffusion implemented yet.")
    cov_pred <- as.matrix(dat$pred$cov)[, ridx, drop = FALSE]

    ## one panel per covariate and one line per season, as for fitted objects
    if (is.null(select)) select <- 1:dim(par_sim)[2]
    nsea <- dim(par_sim)[3]

    pref <- array(NA_real_, dim = c(nrow(cov_pred), length(select), nsea))
    for (i in seq_along(select)) {
      for (j in 1:nsea) {
        pref_fun <- .poly_fun(as.numeric(knots[,select[i]]),
                              as.numeric(par_sim[,select[i],j]),
                              method = conf$smooth_method)
        if (!is.null(pref_fun)) pref[,i,j] <- pref_fun(cov_pred[,select[i]])
      }
    }

    cov_pred <- cov_pred[, select, drop = FALSE]

    if (is.null(xlim)) xlim <- apply(cov_pred, 2, range)
    if (!inherits(xlim, "matrix")) {
      xlim <- matrix(rep(as.numeric(xlim), length(select)), nrow = 2L)
    }

    if (is.null(ylim)) {
      ylim <- sapply(seq_along(select), function(i) {
        rng <- suppressWarnings(range(c(pref[,i,], par_sim[,select[i],]),
                                      na.rm = TRUE))
        if (!all(is.finite(rng))) rng <- c(-1, 1)
        rng
      })
    }
    if (!inherits(ylim, "matrix")) {
      ylim <- matrix(rep(as.numeric(ylim), length(select)), nrow = 2L)
    }

    if(return_limits) return(list(xlim = xlim, ylim = ylim))

    if(auto_layout && !return_limits){
      par(mfrow = n2mfrow(length(select), asp))
    }

    if(is.null(cols)) cols <- "black"
    cols <- rep_len(cols, length(select))

    cov_nms <- names(dat$cov)[ridx]

    for (i in seq_along(select)) {

      if (is.null(main0)) {
        main <- ""
      } else if(length(main0) > 1) {
        main <- main0[i]
      }

      xlab_i <- if (is.null(xlab)) {
        nm <- cov_nms[select[i]]
        if (!is.null(nm) && nzchar(nm)) nm else "Covariate"
      } else xlab

      if (!add) {
        if(!is.null(bg)){
          graphics::par(bg = bg)
        }
        plot(NA, ty = 'n',
             xlim = xlim[,i],
             ylim = ylim[,i],
             xlab = xlab_i,
             ylab = ylab,
             main = main,
             ...)
        if (!is.null(panel_lab) && length(panel_lab) >= i) add_lab(panel_lab[i])
      }

      for (j in 1:nsea) {
        lines(cov_pred[,i], pref[,i,j],
              col = cols[i],
              lwd = lwd,
              lty = j)
        points(knots[,select[i]], par_sim[,select[i],j],
               pch = 15 + j, cex = 1.5)
      }

      if(!add) box(lwd = 1.5)

    }

  } else message("This function is only implemented for objects of class 'admove' or 'admove_sim'. Did you provide the correct object? Consider running 'sim_admove()' or 'admove()'.")
}



##' Plot spatial habitat preference surfaces
##'
##' @description
##' Plot habitat preference in space for taxis or diffusion as a raster-like
##' surface over the model grid. Preference surfaces can be shown separately for
##' selected covariates and seasons, or combined across covariates and/or
##' seasons.
##'
##' @param x An object of class `admove` or `admove_sim`.
##' @param type Character string specifying which preference surface to plot:
##'   `"taxis"` (default) or `"diffusion"`.
##' @param select_cov Optional index vector specifying which fields of the role
##'   to plot (columns of `alpha` or `beta`, in the order of `conf$taxis` or
##'   `conf$diffusion`). If `NULL`, all fields of the role are used.
##' @param select.y Optional time slice to use from the covariate field. If
##'   `NULL`, the first available layer is used.
##' @param select.sea Optional index vector specifying which seasonal components
##'   to plot. If `NULL`, all available seasons are used.
##' @param combine_cov Logical; if `TRUE`, preference surfaces are summed across
##'   selected covariates before plotting. Default is `FALSE`.
##' @param combine.sea Logical; if `TRUE`, preference surfaces are summed across
##'   selected seasonal components before plotting. Default is `FALSE`.
##' @param main Optional main title for the plot panels.
##' @param col Colour palette for the preference surface. Default: `NULL`, the
##'   light teal palette for estimated quantities shared with [plot_taxis()],
##'   [plot_advection()] and [plot_diffusion()].
##' @param legend Logical; if `TRUE`, a colour bar is drawn (see `scale`).
##'   Default: `NULL`, which means `TRUE` when `auto_layout = TRUE` and
##'   `add = FALSE`.
##' @param scale Colour scale of a figure with several panels: `"shared"`
##'   (default), one range for all panels and a single colour bar to the right
##'   of the figure; `"panel"`, each panel coloured over its own range with its
##'   own colour bar, e.g. when one covariate or season is much weaker than the
##'   others and would look flat on the shared scale.
##' @param ci Currently not used (the surfaces are drawn without confidence
##'   intervals). Default is `0.95`.
##' @param plot_land Logical; if `TRUE`, land masses are added to the plot.
##'   Default is `FALSE`.
##' @param auto_layout Logical; if `TRUE`, the plotting layout is set
##'   automatically. Default is `TRUE`.
##' @param add Logical; if `TRUE`, the preference surface is added to an
##'   existing plot. If `FALSE` (default), a new plot is created.
##' @param xlab Label for the x-axis. If `NULL` (default), `"x"` with the
##'   spatial units in brackets, e.g. `"x [km]"` (`"lon [°]"` for degrees).
##' @param ylab Label for the y-axis. If `NULL` (default), `"y"` with the
##'   spatial units in brackets, e.g. `"y [km]"` (`"lat [°]"` for degrees).
##' @param bg Optional background colour for the plotting device. If `NULL`
##'   (default), the current background setting is used.
##' @param asp Positive numeric value giving the target aspect ratio
##'   (columns / rows) for multi-panel plot arrangements. Default is `2`.
##' @param ... Additional arguments passed to [base::plot()] when a new plot is
##'   created.
##'
##' @details
##' For fitted objects of class `admove`, the function evaluates the estimated
##' preference functions on the spatial covariate fields and displays the
##' resulting preference surface for each selected covariate and season.
##'
##' Preference surfaces can be plotted separately or combined across covariates
##' (`combine_cov = TRUE`) and/or seasons (`combine.sea = TRUE`).
##'
##' For simulated objects of class `admove_sim`, the preference surface is
##' evaluated with the true parameters (`x$par_true`) in the same way.
##'
##' `combine_cov = TRUE` requires all selected covariates on the same raster.
##'
##' @return
##' Invisibly returns `NULL`. Called for its side effect of producing plots.
##'
##' @export
plot_pref_grid <- function(x,
                           type = "taxis",
                           select_cov = NULL,
                           select.y = NULL,
                           select.sea = NULL,
                           combine_cov = FALSE,
                           combine.sea = FALSE,
                           main = NULL,
                           col = NULL,
                           legend = NULL,
                           scale = c("shared", "panel"),
                           ci = 0.95,
                           plot_land = FALSE,
                           auto_layout = TRUE,
                           add = FALSE,
                           xlab = NULL,
                           ylab = NULL,
                           bg = NULL,
                           asp = 2,
                           ...) {

  if (!inherits(x, c("admove", "admove_sim"))) {
    stop("Don't know how to plot preference surfaces for this object. Only ",
         "implemented for objects of class `admove` or `admove_sim`.",
         call. = FALSE)
  }

  map_labs <- .map_labs(x)
  if (is.null(xlab)) xlab <- map_labs[1]
  if (is.null(ylab)) ylab <- map_labs[2]

  if (is.null(col)) col <- .est_col()
  if (is.null(legend)) legend <- isTRUE(auto_layout) && !add
  scale <- match.arg(scale)

  ## estimated coefficients for a fit, true ones for a simulation
  pars <- if (inherits(x, "admove")) .fitted_par(x) else x$par_true
  if (is.null(pars)) stop("'x' has no parameters to plot.", call. = FALSE)
  smooth_method <- x$conf$smooth_method

  ## the columns of alpha / beta are the fields of the role
  roles <- .roles(x$dat, x$conf)
  kn <- .role_knots(x$dat, roles)
  if (type == "taxis") {
    if (is.null(pars$alpha))
      stop("The model has no taxis (conf$taxis is empty).", call. = FALSE)
    coef <- pars$alpha
    knots <- kn$tax
    ridx <- roles$tax
  } else if (type == "diffusion") {
    if (roles$dif_const)
      stop("The diffusion is constant (conf$diffusion is empty): there is ",
           "no preference function to plot.", call. = FALSE)
    coef <- pars$beta
    knots <- kn$dif
    ridx <- roles$dif
  } else stop("only taxis and diffusion implemented yet.")
  knots <- as.matrix(knots)

  if (is.null(select_cov)) select_cov <- seq_len(dim(coef)[2])
  if (is.null(select.sea)) select.sea <- seq_len(dim(coef)[3])

  nsea <- length(select.sea)
  ncov <- length(select_cov)
  if((nsea == 1 || combine.sea) && (ncov == 1 || combine_cov)) {
    mfrow <- c(1,1)
  } else if(nsea == 1 || combine.sea) {
    mfrow <- n2mfrow(ncov, asp)
  } else if(ncov == 1 || combine_cov) {
    mfrow <- n2mfrow(nsea, asp)
  } else {
    mfrow <- c(nsea, ncov)
  }
  ## one colour bar for all panels, in the right outer margin
  bar_outer <- auto_layout && !add && legend && scale == "shared" &&
    prod(mfrow) > 1
  if(auto_layout){
    opar <- par(no.readonly = TRUE)
    on.exit(suppressWarnings(graphics::par(opar)))
    par(mfrow = mfrow,
        mar = c(4.5, 4, 1, if (legend && !bar_outer) 4.4 else 1) + 0.1,
        oma = c(1, 1, 1, if (bar_outer) 5 else 1))
  }

  cov_all <- .make_cov_list(x$dat$cov)
  grid <- x$dat$grid

  ## preference of each selected covariate and season on the covariate's own
  ## raster, NA outside the model grid
  cov_xy <- vector("list", ncov)
  mat_list <- vector("list", nsea)
  for(j in 1:nsea){
    mat_list[[j]] <- vector("list", ncov)
    for(i in 1:ncov){
      k <- select_cov[i]
      covk <- cov_all[[ridx[k]]]

      years <- as.numeric(dimnames(covk)[[3]])
      indi <- if (!is.null(select.y)) {
        which.min(abs(years - as.numeric(select.y)))
      } else 1L

      xcov <- as.numeric(dimnames(covk)[[1]])
      ycov <- as.numeric(dimnames(covk)[[2]])
      cov_xy[[i]] <- list(x = xcov, y = ycov)
      xycov <- expand.grid(xcov, ycov)
      indix <- as.integer(cut(xycov[,1], grid$xgr, include.lowest = TRUE))
      indiy <- as.integer(cut(xycov[,2], grid$ygr, include.lowest = TRUE))

      covi <- unclass(covk)[, , indi]
      covi[is.na(grid$celltable[cbind(indix, indiy)])] <- NA

      pref_fun <- .poly_fun(as.numeric(knots[, k]),
                            as.numeric(coef[, k, select.sea[j]]),
                            method = smooth_method)

      mat <- matrix(NA_real_, length(xcov), length(ycov))
      ok <- is.finite(covi)
      mat[ok] <- pref_fun(as.numeric(covi[ok]))
      mat_list[[j]][[i]] <- mat
    }
  }

  if (combine.sea) {
    mat_list <- list(lapply(seq_len(ncov), function(i)
      Reduce("+", lapply(mat_list, "[[", i))))
    nsea <- 1
  }

  if (combine_cov) {
    ## summing needs one raster: all covariates on the same coordinates
    same <- all(vapply(cov_xy, function(c) identical(c, cov_xy[[1]]), logical(1)))
    if (!same) {
      stop("'combine_cov = TRUE' needs covariates on the same raster.",
           call. = FALSE)
    }
    mat_list <- lapply(mat_list, function(m) list(Reduce("+", m)))
    cov_xy <- cov_xy[1]
    ncov <- 1
  }

  ## one colour scale for all panels (scale = "shared"); a constant surface
  ## (e.g. a single-knot diffusion) is stated rather than drawn as a flat raster
  vals <- unlist(mat_list)
  pref_const <- .is_constant_field(vals)
  zlim <- if (pref_const) NULL else range(vals, na.rm = TRUE, finite = TRUE)
  if (is.null(zlim) && legend && auto_layout) {
    par(mar = replace(par("mar"), 4, 1.1), oma = c(1, 1, 1, 1))
  }

  ## plot
  for(j in 1:nsea){
    for(i in 1:ncov){

      if(!add){
        if(!is.null(bg)){
          graphics::par(bg = bg)
        }
        plot(NA,
             xlim = grid$xrange,
             ylim = grid$yrange,
             xlab = xlab,
             ylab = ylab,
             main = main,
             ...)
      }

      lg <- if (plot_land && !add) .land_under(sref(x$dat))
      m <- mat_list[[j]][[i]]
      zlim_i <- if (scale == "panel" && !is.null(zlim) &&
                      !.is_constant_field(m)) {
        range(m, na.rm = TRUE, finite = TRUE)
      } else if (scale == "panel") NULL else zlim
      if (!is.null(zlim_i)) {
        image(cov_xy[[i]]$x, cov_xy[[i]]$y, m,
              col = col, zlim = zlim_i, add = TRUE)
        if (legend && !add && !bar_outer) .color_bar(col, zlim_i)
      } else if (!add && any(is.finite(m))) {
        .add_const_note(m[is.finite(m)][1L], "preference")
      }

      if (plot_land) {
        ## added to a plot whose values are drawn: coastline only
        .land_coast(if (add) .land_pieces(sref(x$dat)) else lg)
      }

      parts <- character(0)
      if (ncov > 1) {
        cov_nm <- names(cov_all)[ridx[select_cov[i]]]
        if (!is.null(cov_nm) && nzchar(cov_nm)) parts <- c(parts, cov_nm)
      }
      if (nsea > 1) parts <- c(parts, paste0("season ", select.sea[j]))
      leg_lab <- paste(parts, collapse = ", ")
      if (nzchar(leg_lab))
        legend("topleft", legend = leg_lab, pch = NA, bg = "white", x.intersp = 0.1)

      if(!add) box(lwd = 1.5)
    }
  }

  if (bar_outer && !is.null(zlim)) .color_bar_outer(col, zlim)

  invisible(NULL)
}


##' Plot the seasonal preference as a surface over covariate and time of year
##'
##' @description
##' Shows how the habitat preference function of each covariate changes over
##' the seasonal cycle: a 2D surface with the time of year on the x axis, the
##' covariate value on the y axis and the preference (or its slope) as colour.
##' With `conf$season_basis = "block"` the surface changes in steps at the
##' season starts; with `"linear"` or `"cubic"` it varies smoothly (a tensor
##' product of the covariate spline and a cyclic time spline, see
##' [default_conf()]).
##'
##' @param x A fitted model (`admove`) or a simulation (`admove_sim`, true
##'   parameters).
##' @param type `"taxis"` (default) or `"diffusion"`. For a constant diffusion
##'   (`conf$diffusion` empty) the diffusion is drawn as a curve over the year.
##' @param select Index of the covariates of the role to plot (default: all).
##' @param what `"pref"` (default): the preference h (anchored at the first
##'   knot, without kappa, as in [plot_pref_func()]). `"slope"`: kappa times
##'   the derivative of h with respect to the covariate, i.e. the taxis drift per
##'   unit covariate gradient; it includes kappa and is the identifiable part.
##'   For `type = "diffusion"`, `"pref"` gives D = exp(h).
##' @param n_t,n_z Number of grid points over the cycle and over the covariate.
##' @param zlim Covariate range of the surface; default: the range of the
##'   covariate at the tag observations (beyond it the surface is
##'   extrapolated), or of the field when there are no tags.
##' @param vlim Colour range of the values. Default: the 1% to 99% range of the
##'   surface at the tag observations (so that extrapolated extremes do not
##'   wash out the rest), or the whole surface without tags; values outside are
##'   drawn in the end colours. For `what = "slope"` it is made symmetric
##'   around zero.
##' @param show_data Logical; if `TRUE` (default), the covariate values at the
##'   tag observations are drawn against their time of year, so that parts of the
##'   surface without data can be seen.
##' @param col Colour palette; default as [plot_pref_grid()] for the
##'   preference and a diverging palette, centred at zero, for the slope.
##' @param contour Logical; add contour lines (default `TRUE`).
##' @param auto_layout Logical; set the panel layout (default `TRUE`).
##' @param main Optional panel titles (one per covariate).
##' @param ... Further arguments passed to [graphics::image()].
##'
##' @return Invisibly, a list with one element per plotted covariate holding
##'   `t` (time within the cycle), `z` (covariate values) and the matrix `value`
##'   (`length(t)` x `length(z)`).
##'
##' @seealso [plot_pref_func()] for the curves of the individual seasons and
##'   [plot_pref_grid()] for maps.
##'
##' @export
plot_pref_season <- function(x,
                             type = c("taxis", "diffusion"),
                             select = NULL,
                             what = c("pref", "slope"),
                             n_t = 200,
                             n_z = 100,
                             zlim = NULL,
                             vlim = NULL,
                             show_data = TRUE,
                             col = NULL,
                             contour = TRUE,
                             auto_layout = TRUE,
                             main = NULL,
                             ...) {

  if (!inherits(x, c("admove", "admove_sim"))) {
    stop("'x' must be a fitted model (admove) or a simulation (admove_sim).",
         call. = FALSE)
  }
  type <- match.arg(type)
  what <- match.arg(what)
  if (is.null(col)) {
    col <- if (what == "slope") grDevices::hcl.colors(100, "Blue-Red 3") else
      .est_col()
  }

  surf <- .pref_season_surface(x, type, select, what, n_t, n_z, zlim)
  ax <- .season_time_axis(x, surf$period)

  if (isTRUE(surf$const)) {
    ## constant diffusion: one curve over the cycle
    plot(surf$t, surf$value, type = "l", lwd = 2, xaxt = "n",
         xlab = ax$lab, ylab = "Diffusion",
         main = if (is.null(main)) "" else main[1])
    axis(1, at = ax$at, labels = ax$labels)
    return(invisible(surf))
  }

  np <- length(surf$panels)
  if (auto_layout) {
    opar <- par(no.readonly = TRUE)
    on.exit(suppressWarnings(graphics::par(opar)))
    par(mfrow = n2mfrow(np, 2), mar = c(4.5, 4.5, 2, 5) + 0.1)
  }

  zr <- if (!is.null(vlim)) vlim else {
    at_data <- unlist(lapply(surf$panels, function(pk) {
      if (length(pk$data_t) == 0L) return(NULL)
      it <- findInterval(pk$data_t, surf$t, all.inside = TRUE)
      iz <- findInterval(pk$data_z, pk$z, all.inside = TRUE)
      pk$value[cbind(it, iz)]
    }))
    if (length(at_data) > 10L) {
      stats::quantile(at_data, c(0.01, 0.99), na.rm = TRUE, names = FALSE)
    } else {
      range(unlist(lapply(surf$panels, `[[`, "value")), na.rm = TRUE,
            finite = TRUE)
    }
  }
  if (what == "slope") zr <- c(-1, 1) * max(abs(zr))
  if (diff(zr) == 0) zr <- zr + c(-1, 1) * max(1e-8, abs(zr[1]) * 1e-3)
  vlab <- switch(paste(type, what),
                 "taxis pref" = "Preference",
                 "taxis slope" = "kappa dh/dz",
                 "diffusion pref" = "Diffusion",
                 "diffusion slope" = "dh/dz")

  for (k in seq_len(np)) {
    pk <- surf$panels[[k]]
    image(surf$t, pk$z, pmin(pmax(pk$value, zr[1]), zr[2]), col = col,
          zlim = zr, xaxt = "n",
          xlab = ax$lab, ylab = pk$name,
          main = if (is.null(main)) "" else main[min(k, length(main))], ...)
    axis(1, at = ax$at, labels = ax$labels)
    if (contour && diff(range(pk$value, finite = TRUE)) > 0) {
      graphics::contour(surf$t, pk$z, pk$value, add = TRUE, drawlabels = TRUE,
                        col = grey(0.25), labcex = 0.6)
    }
    if (show_data && length(pk$data_t) > 0L) {
      points(pk$data_t, pk$data_z, pch = ".", col = grey(0, 0.4))
    }
    box(lwd = 1.5)
    .color_bar(col, zr, lab = vlab)
  }

  invisible(surf)
}


## Surface of the seasonal preference for plot_pref_season(): one panel per
## selected covariate, value[t, z] = sum_m C_m(t) s_m(z) with the fit's season
## basis (.season_weights(), the same weights as the likelihood).
.pref_season_surface <- function(x, type, select, what, n_t, n_z,
                                 zlim = NULL) {

  pars <- if (inherits(x, "admove")) .fitted_par(x) else x$par_true
  if (is.null(pars)) stop("'x' has no parameters to plot.", call. = FALSE)
  rs <- .resolve_seasons(x$dat, x$conf)
  dat <- rs$dat
  conf <- rs$conf
  per <- .get_period(dat)
  basis <- if (is.null(conf$season_basis)) "block" else conf$season_basis
  roles <- .roles(dat, conf)
  kn <- .role_knots(dat, roles)
  kappa <- if (!is.null(pars$logKappa)) exp(as.numeric(pars$logKappa)[1]) else 1

  if (is.null(per)) {
    per <- 1
    tt <- 0.5
  } else {
    tt <- seq(0, per, length.out = n_t)
  }

  if (type == "diffusion" && roles$dif_const) {
    beta <- pars$beta
    nsea <- dim(beta)[3]
    ss <- length(roles$dif_sea) > 0L && isTRUE(conf$seasonal_spline[roles$dif_sea])
    b <- if (nsea > 1L && ss) basis else "block"
    W <- .season_weight_matrix(tt, per, nsea, b)
    return(list(t = tt, value = exp(as.numeric(W %*% beta[1, 1, ])),
                period = per, const = TRUE))
  }

  if (type == "taxis") {
    if (is.null(pars$alpha) || length(roles$tax) == 0L)
      stop("The model has no taxis (conf$taxis is empty).", call. = FALSE)
    coef <- pars$alpha
    knots <- as.matrix(kn$tax)
    ridx <- roles$tax
  } else {
    coef <- pars$beta
    knots <- as.matrix(kn$dif)
    ridx <- roles$dif
  }
  if (is.null(select)) select <- seq_len(dim(coef)[2])

  cov_tags <- tryCatch(.cov_at_tags(dat, per), error = function(e) NULL)
  smooth_method <- conf$smooth_method

  panels <- lapply(select, function(k) {
    i <- ridx[k]
    nsea <- length(dat$time_spline[[i]])
    nsea <- max(1L, min(nsea, dim(coef)[3]))
    seasonal <- isTRUE(conf$seasonal_spline[i]) && nsea > 1L
    b <- if (seasonal) basis else "block"
    dz <- if (!is.null(cov_tags)) cov_tags[[i]] else numeric(0)
    ok <- is.finite(dz)
    ## default: the covariate range seen by the tags (the surface is
    ## extrapolated beyond it), else the range of the field
    zr <- if (!is.null(zlim)) zlim else if (sum(ok) > 1L) {
      range(dz[ok])
    } else {
      range(unclass(dat$cov[[i]]), na.rm = TRUE, finite = TRUE)
    }
    z <- seq(zr[1], zr[2], length.out = n_z)
    deriv <- what == "slope"
    P <- sapply(seq_len(nsea), function(m) {
      f <- .poly_fun(as.numeric(knots[, k]), as.numeric(coef[, k, m]),
                     deriv = deriv, method = smooth_method)
      as.numeric(f(z))
    })
    P <- matrix(P, nrow = n_z)
    W <- if (seasonal) .season_weight_matrix(tt, per, nsea, b) else
      matrix(1, length(tt), 1L)
    value <- W %*% t(P)                    ## length(tt) x n_z
    if (type == "taxis" && deriv) value <- kappa * value
    if (type == "diffusion" && !deriv) value <- exp(value)

    nm <- names(dat$cov)[i]
    if (is.null(nm) || is.na(nm) || !nzchar(nm)) nm <- paste0("cov", i)
    list(name = nm, z = z, value = value,
         data_t = if (any(ok)) dat$tags$t[ok] %% per else numeric(0),
         data_z = dz[ok])
  })

  list(t = tt, panels = panels, period = per, basis = basis, const = FALSE)
}


## x axis of plot_pref_season(): month labels when the time reference converts
## to dates, else the time within the cycle.
.season_time_axis <- function(x, per) {
  tr <- tryCatch(tref(x), error = function(e) NULL)
  tt <- seq(0, per, length.out = 1000)
  d <- tryCatch(time_2_date(tt, tref = tr), error = function(e) NULL)
  if (!is.null(d) && all(!is.na(d))) {
    mon <- format(d, "%m")
    st <- c(1L, which(mon[-1] != mon[-length(mon)]) + 1L)
    lab <- month.abb[as.integer(mon[st])]
    return(list(at = tt[st], labels = lab, lab = "Time of year"))
  }
  at <- pretty(c(0, per))
  list(at = at, labels = at, lab = "Time within cycle")
}


##' Plot predicted against observed tag positions
##'
##' @description
##' Compares the positions the model predicts with the observed ones, from the
##' table returned by [tag_predictions()].
##'
##' With a single tag the plot has three panels: a map with the observed and the
##' predicted track and prediction ellipses, and the x and y coordinate against
##' time with the prediction interval. With several tags it is a single map with,
##' per tag, a line from the starting position to the observed position and one
##' to the predicted position, which is the natural view for mark-recapture tags.
##'
##' With the CTMC engine the prediction is a probability for every grid cell,
##' drawn as maps (`dist = TRUE`, the default for a single tag): one panel per
##' observation, at most `n_time_steps` evenly spread over the track, the
##' probability on a log10 colour scale shared by all panels, the observation
##' marked. A single tag is spread over a grid of panels, several tags get one
##' row each. `dist = FALSE` draws the maps above from the mean and spread of
##' the distributions instead.
##'
##' Every prediction belongs to one observation, at the same time: the predicted
##' track therefore ends at the time of the last observation. A few pairs along
##' the track are marked, dated and joined by a line, and their times are marked
##' in the coordinate panels too, so that points can be matched between panels.
##' Only the release (conditioned on, not predicted) and observations excluded
##' from the fit have no prediction.
##'
##' @param x A fitted object of class `admove`, as returned by [admove()].
##' @param i Tag indices or tag ids to show. `NULL` (default) uses every tag in
##'   `pred`, or all archival tags when `type = "forecast"` and `pred` is not
##'   supplied.
##' @param type Prediction to show, passed to [tag_predictions()]: `"forecast"`
##'   (from release, the default for a single tag) or `"osa"` (one step ahead,
##'   the default for several tags).
##' @param pred Optional table from [tag_predictions()], to avoid recomputing
##'   it. Must contain the requested tags.
##' @param level Confidence level of the prediction ellipses and intervals.
##'   Default `0.95`.
##' @param n_ellipse Maximum number of prediction ellipses drawn along a single
##'   tag's track. The observations they belong to are marked and dated. Default
##'   `6`.
##' @param link How to join an observation to its own prediction: `TRUE`
##'   (default) joins the dated pairs, `"all"` joins every observation to its
##'   prediction (a dense fan for a long track), `FALSE` draws no lines.
##' @param plot_land Logical; if `TRUE` (default), land masses are added.
##' @param plot_grid Logical; if `TRUE` (default), the model grid is outlined.
##' @param col_obs,col_pred Colours of the observed and predicted positions.
##' @param dist CTMC fits only: `TRUE` draws the probability maps, `FALSE` the
##'   map from the predicted means. Default: `NULL`, maps for a single tag.
##' @param n_time_steps CTMC maps: maximum number of observations shown per
##'   tag. Default `6`.
##' @param col CTMC maps: colour palette. Default: `NULL`, the light teal
##'   palette for estimated quantities shared with [plot_taxis()] and the other
##'   plots of estimates.
##' @param min_prob CTMC maps: smallest cell probability drawn; smaller ones are
##'   left blank. Default `1e-4`.
##' @param legend CTMC maps: if `TRUE` (default), one colour bar for all panels.
##' @param land_col,land_border CTMC maps: fill of the land (drawn underneath
##'   the probabilities) and its coastline (drawn on top).
##' @param asp CTMC maps: target aspect ratio passed to [grDevices::n2mfrow()]
##'   for the panels of a single tag. Default `1`.
##' @param xlab,ylab Axis labels of the map panel. Default to the spatial units.
##' @param ... Additional arguments passed to [base::plot()] for the map panel.
##'
##' @return
##' Invisibly returns the prediction table that was plotted.
##'
##' @seealso [tag_predictions()], [plot_tag_resid()], [plot_release_pred()]
##'
##' @export
plot_tag_pred <- function(x,
                          i = NULL,
                          type = NULL,
                          pred = NULL,
                          level = 0.95,
                          n_ellipse = 6L,
                          link = TRUE,
                          plot_land = TRUE,
                          plot_grid = TRUE,
                          col_obs = "grey20",
                          col_pred = "#0081A9",
                          dist = NULL,
                          n_time_steps = 6L,
                          col = NULL,
                          min_prob = 1e-4,
                          legend = TRUE,
                          land_col = grey(0.85),
                          land_border = grey(0.3),
                          asp = 1,
                          xlab = NULL,
                          ylab = NULL,
                          ...) {

  .check_class(x, "admove")

  ids <- .resolve_tag_ids(i, names(.split_tags(x$dat$tags)))

  if (is.null(type)) type <- if (length(ids) == 1L) "forecast" else "osa"
  type <- match.arg(type, c("osa", "forecast"))

  is_ctmc <- identical(.get_engine_integer(.get_engine_name(x$conf$engine)), 2L)
  if (is.null(dist)) dist <- length(ids) == 1L
  maps <- is_ctmc && isTRUE(dist)

  ## the maps need the distributions, which subsetting a table drops
  if (is.null(pred) || (maps && is.null(attr(pred, "ctmc")))) {
    pred <- tag_predictions(x, type = type, i = ids, verbose = FALSE)
  } else {
    available <- unique(pred$id)
    ctmc <- attr(pred, "ctmc")
    pred <- pred[pred$id %in% ids, , drop = FALSE]
    attr(pred, "ctmc") <- ctmc
    if (nrow(pred) == 0L) {
      stop("None of the requested tag(s) are in 'pred'. Available: ",
           .format_ids(available), ".", call. = FALSE)
    }
  }

  if (nrow(pred) == 0L) {
    stop("No predicted positions for the requested tag(s).", call. = FALSE)
  }

  ids <- intersect(ids, unique(pred$id))

  if (is.null(xlab)) xlab <- .axis_lab("x", .pred_units(x, "space"))
  if (is.null(ylab)) ylab <- .axis_lab("y", .pred_units(x, "space"))

  opar <- par(no.readonly = TRUE)
  on.exit(suppressWarnings(graphics::par(opar)))

  if (maps) {
    .plot_tag_pred_maps(x, attr(pred, "ctmc"), ids, n_time_steps, plot_land,
                        land_col, land_border, col, min_prob, legend,
                        xlab, ylab, asp)
  } else if (length(ids) == 1L) {
    .plot_tag_pred_single(x, pred, level, n_ellipse, link, plot_land, plot_grid,
                          col_obs, col_pred, xlab, ylab, ...)
  } else {
    .plot_tag_pred_many(x, pred, level, plot_land, plot_grid,
                        col_obs, col_pred, xlab, ylab, ...)
  }

  invisible(pred)
}


##' Plot prediction residuals of tag positions
##'
##' @description
##' Residual diagnostics for the predicted tag positions of
##' [tag_predictions()], with the standardised residuals in x (left column) and
##' y (right column):
##' \enumerate{
##'   \item against the time of the observation, titled with the p-value of a
##'     t-test for a mean of zero (bias);
##'   \item against the prediction horizon (time since release, or since the
##'     previous observation one step ahead): residuals that spread out with
##'     the horizon mean the errors grow faster than the model expects;
##'   \item on a map at the positions chosen by `map_at`, symbol size
##'     proportional to the absolute residual and colour by its sign (blue
##'     positive, red negative), symbol by tag type: clusters of one sign point
##'     to spatial misfit;
##'   \item a normal QQ plot, titled with the p-value of a Shapiro-Wilk test.
##' }
##' P-values are green when at least 0.05 and red otherwise. Tag types are
##' told apart by symbol (open circle data-storage, triangle mark-resight,
##' square mark-recapture).
##'
##' @param x A fitted object of class `admove`, as returned by [admove()].
##' @param pred Optional table from [tag_predictions()]. If `NULL` (default), it
##'   is computed with `type`.
##' @param type Prediction to use, passed to [tag_predictions()]. Default
##'   `"osa"`.
##' @param tag_type Optional tag types to keep, e.g. `"c"` for mark-recapture
##'   tags. `NULL` (default) keeps all.
##' @param map_at Positions at which the residuals are mapped: `"pred"`
##'   (default) the predicted mean, `"from"` the position the prediction
##'   starts from (the previous observation for `"osa"`, the release for
##'   `"forecast"`), or `"obs"` the observed position. See Details.
##' @param plot_land Logical; if `TRUE`, land is added to the map. Default
##'   `FALSE`.
##' @param col Colour of the points in the scatter and QQ panels. Default
##'   `"grey20"`. The map colours the residuals by sign instead.
##' @param ... Additional arguments passed to [base::plot()].
##'
##' @details
##' Under the model the residuals are independent standard normal, so the
##' points should scatter evenly around zero with no trend, the map should
##' show no clusters of one sign, and the QQ plot should follow the line. The
##' tests treat the residuals as independent, which tags released together do
##' not quite satisfy (they share a trajectory), so the p-values are
##' optimistic. The Shapiro-Wilk test takes at most 5000 values; above that it
##' is applied to a random subsample of 5000.
##'
##' Do not judge spatial misfit from a map at the observed positions
##' (`map_at = "obs"`): the residual is the observed minus the predicted
##' position, so it grows with the observed position even for a correct model
##' (positive in x where animals were observed far east, negative far west).
##' Mapped at the predicted or the starting position, the residuals of a
##' correct model show no spatial pattern.
##'
##' For the CTMC engine the residuals of observations without observation error
##' are randomised (see [tag_predictions()] and its `seed`).
##'
##' @return
##' Invisibly returns the prediction table that was plotted.
##'
##' @seealso [tag_predictions()], [plot_tag_pred()], [summarise_tag_pred()]
##'
##' @export
plot_tag_resid <- function(x,
                           pred = NULL,
                           type = c("osa", "forecast"),
                           tag_type = NULL,
                           map_at = c("pred", "from", "obs"),
                           plot_land = FALSE,
                           col = "grey20",
                           ...) {

  type <- match.arg(type)
  map_at <- match.arg(map_at)

  if (is.null(pred)) {
    .check_class(x, "admove")
    pred <- tag_predictions(x, type = type, verbose = FALSE)
  }

  if (!is.null(tag_type)) {
    tag_type <- c("d", "s", "c", "a")[vapply(tag_type, .get_tag_type, integer(1))]
    pred <- pred[pred$tag_type %in% tag_type, , drop = FALSE]
  }

  ok <- is.finite(pred$z_x) & is.finite(pred$z_y)
  if (any(!ok)) {
    message(sum(!ok), " observation(s) without a finite residual are not shown.")
    pred <- pred[ok, , drop = FALSE]
  }
  if (nrow(pred) == 0L) {
    stop("No predicted positions left to plot.", call. = FALSE)
  }

  ## the map positions: never the observed ones by default, as the residual
  ## grows with the observed position even for a correct model
  map_cols <- switch(map_at, pred = c("pred_x", "pred_y"),
                     from = c("x_from", "y_from"), obs = c("x", "y"))
  if (!all(map_cols %in% names(pred))) {
    stop("'pred' has no columns ", paste(map_cols, collapse = ", "),
         " for map_at = \"", map_at, "\".", call. = FALSE)
  }
  map_x <- pred[[map_cols[1]]]
  map_y <- pred[[map_cols[2]]]
  map_title <- switch(map_at, pred = "at predicted position",
                      from = if (identical(pred$type[1], "forecast"))
                        "at release" else
                        "at previous observation",
                      obs = "at observed position")

  ## tag types by symbol, in one colour: colour is reserved for the sign of
  ## the residuals on the map and for the p-values
  types <- intersect(c("d", "s", "c", "a"), unique(pred$tag_type))
  pch_type <- c(d = 1, s = 2, c = 0, a = 5)
  pt_col <- adjustcolor(col[1L], 0.7)
  pt_pch <- pch_type[pred$tag_type]

  t_obs <- if (!all(is.na(pred$date))) pred$date else pred$t
  lab_time <- if (!all(is.na(pred$date))) "time of observation" else
    .axis_lab("time of observation", .pred_units(x, "time"))
  lab_hor <- .axis_lab("prediction horizon", .pred_units(x, "time"))
  map_labs <- if (inherits(x, "admove")) .map_labs(x) else c("x", "y")

  p_title <- function(lab, p) {
    title(main = paste0(lab, ": ", if (is.na(p)) "n < 3" else format.pval(p, 3)),
          col.main = if (!is.na(p) && p < 0.05) .admove_cols(type = "sig") else
            .admove_cols(type = "notsig"),
          font.main = 2, cex.main = 1)
  }

  opar <- par(no.readonly = TRUE)
  on.exit(suppressWarnings(graphics::par(opar)))
  par(mfrow = c(4, 2), mar = c(4, 4, 2.5, 1), mgp = c(2.2, 0.6, 0),
      oma = c(0, 0, if (length(types) > 1L) 1.5 else 0, 0))

  zs <- list(x = pred$z_x, y = pred$z_y)

  ## 1: against time, with a test for bias
  for (ax in c("x", "y")) {
    z <- zs[[ax]]
    plot(t_obs, z, xlab = lab_time, ylab = paste(ax, "residual"),
         pch = pt_pch, cex = 1, col = pt_col, ...)
    abline(h = 0, lty = 2)
    p <- if (length(z) >= 3L) stats::t.test(z)$p.value else NA
    p_title("Bias p-value", p)
    box(lwd = 1.5)
  }

  ## 2: against the prediction horizon
  for (ax in c("x", "y")) {
    plot(pred$horizon, zs[[ax]], xlab = lab_hor, ylab = paste(ax, "residual"),
         pch = pt_pch, cex = 1, col = pt_col, ...)
    abline(h = 0, lty = 2)
    box(lwd = 1.5)
  }

  ## 3: map, size by |z| and colour by sign
  for (ax in c("x", "y")) {
    z <- zs[[ax]]
    plot(map_x, map_y, type = "n", asp = 1,
         xlab = map_labs[1], ylab = map_labs[2], ...)
    if (plot_land && inherits(x, "admove")) plot_land(sref = sref(x$dat))
    points(map_x, map_y, pch = pt_pch, cex = 0.4 + 0.9 * abs(z), lwd = 1.2,
           col = ifelse(z >= 0, .admove_cols(type = "pos", alpha = 0.7),
                        .admove_cols(type = "neg", alpha = 0.7)))
    title(main = paste(ax, "residual", map_title), font.main = 1, cex.main = 1)
    box(lwd = 1.5)
  }

  ## 4: normal QQ plot, with a test for normality
  for (ax in c("x", "y")) {
    z <- zs[[ax]]
    qq <- stats::qqnorm(z, plot.it = FALSE)
    plot(qq$x, qq$y, xlab = "theoretical quantiles", ylab = "sample quantiles",
         pch = pt_pch, cex = 1, col = pt_col, ...)
    abline(0, 1)
    zt <- if (length(z) > 5000L) .with_seed(1, sample(z, 5000L)) else z
    p <- if (length(zt) >= 3L) stats::shapiro.test(zt)$p.value else NA
    p_title(if (length(z) > 5000L) "Shapiro p-value (5000 sampled)" else
      "Shapiro p-value", p)
    box(lwd = 1.5)
  }

  if (length(types) > 1L) {
    par(fig = c(0, 1, 0, 1), oma = c(0, 0, 0, 0), mar = c(0, 0, 0, 0),
        new = TRUE)
    plot.new()
    legend("top", legend = .tag_type_label(types), col = col[1L],
           pch = pch_type[types], horiz = TRUE, bty = "n", cex = 0.9)
  }

  invisible(pred)
}



## Internal functions ---------------------------------------------------------------

## Axis label with units in brackets when they are known.
.axis_lab <- function(lab, units) {
  if (is.null(units) || length(units) != 1L || is.na(units)) return(lab)
  paste0(lab, " [", units, "]")
}


## Default map axis labels, c(xlab, ylab), with the spatial units of x (a fit,
## simulation, data, grid, covariate or tag object): "x [km]", or "lon [°]" for
## degrees. Plain "x"/"y" when the units cannot be read.
.map_labs <- function(x) {
  obj <- if (inherits(x, c("admove", "admove_sim"))) x$dat else x
  u <- tryCatch(units_space(obj), error = function(e) NULL)
  ## a plain list of covariates carries the units on its elements
  if (is.null(u) && is.list(obj) && length(obj)) {
    u <- tryCatch(units_space(obj[[1]]), error = function(e) NULL)
  }
  if (identical(u, "degree")) return(c("lon [\u00b0]", "lat [\u00b0]"))
  c(.axis_lab("x", u), .axis_lab("y", u))
}


## Spatial or temporal units of a fit, NULL when they cannot be read (e.g. when
## only a prediction table was supplied).
.pred_units <- function(x, what = c("space", "time")) {
  what <- match.arg(what)
  if (is.null(x) || is.null(x$dat)) return(NULL)
  f <- if (identical(what, "space")) units_space else units_time
  tryCatch(f(x$dat), error = function(e) NULL)
}


## Points of an axis-aligned confidence ellipse (x and y are independent in the
## KF prediction, so the ellipse has no rotation).
.pred_ellipse <- function(mx, my, sx, sy, level = 0.95, n = 80L) {
  r <- sqrt(qchisq(level, df = 2))
  th <- seq(0, 2 * pi, length.out = n)
  list(x = mx + r * sx * cos(th), y = my + r * sy * sin(th))
}


## Map plus coordinate-versus-time panels for a single tag.
.plot_tag_pred_single <- function(x, pred, level, n_ellipse, link, plot_land,
                                  plot_grid, col_obs, col_pred, xlab, ylab,
                                  ...) {

  tag <- .split_tags(x$dat$tags)[[pred$id[1]]]
  t_obs <- as.numeric(tag$t)
  d_obs <- .pred_dates(t_obs, tref(x$dat))
  d_pred <- .pred_dates(pred$t, tref(x$dat))

  ## release position, which is conditioned on and hence not in 'pred'
  x_rel <- pred$x_from[1]
  y_rel <- pred$y_from[1]

  ell <- .ellipse_index(nrow(pred), n_ellipse)
  ells <- lapply(ell, function(k) {
    .pred_ellipse(pred$pred_x[k], pred$pred_y[k],
                  pred$sd_x[k], pred$sd_y[k], level)
  })

  xr <- range(c(tag$x, pred$pred_x, unlist(lapply(ells, `[[`, "x"))),
              na.rm = TRUE)
  yr <- range(c(tag$y, pred$pred_y, unlist(lapply(ells, `[[`, "y"))),
              na.rm = TRUE)

  layout(matrix(c(1, 1, 2, 3), 2, 2), widths = c(1.4, 1))
  par(mar = c(4, 4, 2, 1))

  ## map
  plot(NA, NA, xlim = xr, ylim = yr, asp = 1, xlab = xlab, ylab = ylab,
       main = paste0("Tag ", pred$id[1], " (", pred$tag_type[1], ", ",
                     pred$type[1], ")"), ...)
  if (plot_grid && !is.null(x$dat$grid)) {
    graphics::rect(x$dat$grid$xrange[1], x$dat$grid$yrange[1],
                   x$dat$grid$xrange[2], x$dat$grid$yrange[2],
                   border = grey(0.8))
  }
  if (plot_land) plot_land(sref = sref(x$dat), verbose = FALSE)

  ## outlines rather than stacked fills, which would pile up into a dark blob;
  ## the last one is filled so the final uncertainty stands out
  for (k in seq_along(ells)) {
    e <- ells[[k]]
    polygon(e$x, e$y,
            border = adjustcolor(col_pred, 0.55), lty = 3,
            col = if (k == length(ells)) adjustcolor(col_pred, 0.1) else NA)
  }
  ## which observation each prediction belongs to
  if (identical(link, "all")) {
    segments(pred$x, pred$y, pred$pred_x, pred$pred_y,
             col = adjustcolor(grey(0.4), 0.2))
  }
  if (!isFALSE(link)) {
    segments(pred$x[ell], pred$y[ell], pred$pred_x[ell], pred$pred_y[ell],
             col = adjustcolor(grey(0.3), 0.6))
  }

  lines(tag$x, tag$y, col = adjustcolor(col_obs, 0.6))
  points(tag$x, tag$y, pch = 16, cex = 0.6, col = adjustcolor(col_obs, 0.8))
  lines(c(x_rel, pred$pred_x), c(y_rel, pred$pred_y),
        col = col_pred, lwd = 1.5)

  ## the dated pairs: observation open, prediction filled
  points(pred$x[ell], pred$y[ell], pch = 1, cex = 1.1, col = col_obs, lwd = 1.5)
  points(pred$pred_x[ell], pred$pred_y[ell], pch = 16, cex = 0.9,
         col = col_pred)
  text(pred$x[ell], pred$y[ell], labels = .pred_short_date(d_pred[ell]),
       pos = 4, offset = 0.4, cex = 0.7, col = grey(0.25), xpd = NA)

  points(x_rel, y_rel, pch = 17, cex = 1.2, col = "black")
  points(tag$x[nrow(tag)], tag$y[nrow(tag)], pch = 15, cex = 1.1,
         col = col_obs)
  legend("topleft",
         legend = c("release", "observed", "predicted", "same time",
                    paste0(100 * level, "% ellipse")),
         pch = c(17, 16, 16, NA, 15), lwd = c(NA, 1, 1.5, 1, NA),
         col = c("black", col_obs, col_pred, grey(0.3),
                 adjustcolor(col_pred, 0.3)),
         bty = "n", cex = 0.8)
  box(lwd = 1.5)

  ## coordinate against time
  zq <- qnorm(1 - (1 - level) / 2)
  for (coord in c("x", "y")) {
    mu <- pred[[paste0("pred_", coord)]]
    sd <- pred[[paste0("sd_", coord)]]
    ylim <- range(c(tag[[coord]], mu - zq * sd, mu + zq * sd), na.rm = TRUE)

    plot(d_obs, tag[[coord]], type = "n", ylim = ylim,
         xlab = if (identical(coord, "y")) .pred_time_lab(d_obs, x) else "",
         ylab = .axis_lab(coord, .pred_units(x, "space")))
    polygon(c(d_pred, rev(d_pred)), c(mu - zq * sd, rev(mu + zq * sd)),
            border = NA, col = adjustcolor(col_pred, 0.15))
    abline(v = d_pred[ell], lty = 3, col = grey(0.6))
    lines(d_pred, mu, col = col_pred, lwd = 1.5)
    points(d_obs, tag[[coord]], pch = 16, cex = 0.6,
           col = adjustcolor(col_obs, 0.8))
    box(lwd = 1.5)
  }
}


## One map with observed and predicted positions of several tags.
.plot_tag_pred_many <- function(x, pred, level, plot_land, plot_grid,
                                col_obs, col_pred, xlab, ylab, ...) {

  xr <- range(c(pred$x, pred$pred_x, pred$x_from), na.rm = TRUE)
  yr <- range(c(pred$y, pred$pred_y, pred$y_from), na.rm = TRUE)

  par(mar = c(4, 4, 2, 1))
  plot(NA, NA, xlim = xr, ylim = yr, asp = 1, xlab = xlab, ylab = ylab,
       main = paste0(length(unique(pred$id)), " tags (", pred$type[1], ")"),
       ...)
  if (plot_grid && !is.null(x$dat$grid)) {
    graphics::rect(x$dat$grid$xrange[1], x$dat$grid$yrange[1],
                   x$dat$grid$xrange[2], x$dat$grid$yrange[2],
                   border = grey(0.8))
  }
  if (plot_land) plot_land(sref = sref(x$dat), verbose = FALSE)

  segments(pred$x_from, pred$y_from, pred$x, pred$y,
           col = adjustcolor(col_obs, 0.5))
  segments(pred$x_from, pred$y_from, pred$pred_x, pred$pred_y,
           col = adjustcolor(col_pred, 0.5))
  points(pred$x_from, pred$y_from, pch = 17, cex = 0.5, col = "black")
  points(pred$x, pred$y, pch = 16, cex = 0.6,
         col = adjustcolor(col_obs, 0.8))
  points(pred$pred_x, pred$pred_y, pch = 16, cex = 0.6,
         col = adjustcolor(col_pred, 0.8))
  legend("topleft", legend = c("start", "observed", "predicted"),
         pch = c(17, 16, 16), col = c("black", col_obs, col_pred),
         bty = "n", cex = 0.8)
  box(lwd = 1.5)
}


## Label of a time axis: "date" when the values are dates, the time units
## otherwise.
.pred_time_lab <- function(d, x) {
  if (inherits(d, "POSIXt") || inherits(d, "Date")) return("date")
  .axis_lab("time", .pred_units(x, "time"))
}


## Dates for a time axis, falling back to the model times when there is no
## usable time reference.
.pred_dates <- function(t, tr) {
  d <- tryCatch(time_2_date(as.numeric(t), tref = tr), error = function(e) NULL)
  if (is.null(d) || all(is.na(d))) as.numeric(t) else d
}


## Short label for a dated point on the map.
.pred_short_date <- function(d) {
  if (inherits(d, "POSIXt") || inherits(d, "Date")) return(format(d, "%Y-%m"))
  format(signif(as.numeric(d), 4))
}


## Indices of the observations that get a prediction ellipse.
.ellipse_index <- function(n, n_ellipse) {
  n_ellipse <- max(1L, as.integer(n_ellipse))
  if (n <= n_ellipse) return(seq_len(n))
  unique(round(seq(1, n, length.out = n_ellipse)))
}
