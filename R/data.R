
## Main functions ---------------------------------------------------------------------

##' Set up input data for an admove model
##'
##' @description
##' Combine the main input components for an `admove` analysis into a single
##' object of class `admove_data`. The function checks and harmonises spatial and
##' temporal references, prepares covariates and tags, defines spline knots,
##' and constructs default prediction grids and time points used during fitting
##' and plotting.
##'
##' @param grid Optional grid object, typically of class `admove_grid`, as
##'   returned by [create_grid()]. A grid is required for some model engines and
##'   for spatial prediction and plotting.
##' @param fields Optional named list of the environmental fields the model
##'   can use: covariates (scalar fields) such as temperature, prepared with
##'   [prep_cov()], and flow fields (vector fields) such as ocean currents,
##'   prepared with [prep_flow()]. An `admove_cov_list` with several covariates
##'   is taken apart into its
##'   members, and a single field may be given on its own. The names identify
##'   the fields in the configuration, which assigns them their roles (see
##'   [default_conf()]): by default every covariate enters taxis and diffusion,
##'   and every flow field the transport. Unnamed fields are called
##'   `field1`, `field2`, ... by their position. Fields with physical units
##'   (see [prep_flow()]) are converted into model units along the grid axes
##'   once the spatial and temporal references are harmonised.
##' @param seasonal_fields Logical: whether a field repeats every seasonal
##'   period, as a climatology does (e.g. twelve monthly layers of long-term
##'   means with `period = 12`). One value for all fields, one per field in the
##'   order of `fields`, or a named vector for some of them (the others are
##'   `FALSE`). Tag and model times are then wrapped into the cycle
##'   (`t %% period`) before a slice of the field is chosen, both here
##'   (default knots, removal of tag positions on missing values) and in the
##'   likelihood. Requires a seasonal period in the time reference (see
##'   [create_tref()]). Default `FALSE`: times beyond the last slice use the
##'   last slice.
##' @param tags Optional tag data, typically as returned by one or more of
##'   [prep_ctags()], [prep_dtags()], or [prep_stags()]. Several tag objects can
##'   be supplied combined with `c(dtags, ctags)` or as a list,
##'   `list(dtags, ctags)`; both are merged with [combine_tags()].
##' @param effort Experimental (requires `options(admove.experimental =
##'   TRUE)`); leave at `NULL`.
##' @param trange Optional numeric vector of length two giving the model time
##'   range. If `NULL`, the time range is inferred from available tags and
##'   fields.
##' @param knots_tax Optional matrix of spline knots for the taxis preference
##'   functions, with knots in rows and one column per covariate, in the
##'   order of `fields` (with a single covariate, a plain vector is
##'   accepted). Knots are kept for every covariate, whatever its role, so
##'   that the roles can be changed in the configuration without rebuilding the
##'   data. If `NULL`, `n_knots_tax` knots are placed at quantiles of the field
##'   (see `knots_from`).
##' @param knots_dif Optional matrix of spline knots for the diffusion
##'   preference functions, laid out like `knots_tax`. If `NULL`, `n_knots_dif`
##'   knots are placed at quantiles of the field (see `knots_from`).
##' @param n_knots_tax Number of default knots per covariate for the taxis
##'   preference functions. Default is `3`. Ignored if `knots_tax` is supplied.
##' @param n_knots_dif Number of default knots per covariate for the diffusion
##'   preference functions. Default is `1`, i.e. constant diffusion. Ignored if
##'   `knots_dif` is supplied.
##' @param knots_from Where the default knots are taken from: `"tags"`
##'   (default) uses the field values at the tag observations, `"fields"` the
##'   whole field. Without tags, the field is used either way. Ignored
##'   for a knot matrix that is supplied.
##' @param fill_na Number of rings of missing covariate cells to fill next to
##'   non-missing cells with [fill_cov()] before the grid and the tags are
##'   checked against the covariates. `1` fills the cells touching data, e.g.
##'   the coastline; `Inf` fills every reachable cell. `"grid"` fills as many
##'   rings as it takes to keep every grid cell, i.e. until the covariates can
##'   be interpolated at all grid cell centres (one ring without a grid). This
##'   matters when grid cells are larger than covariate cells: the centre of a
##'   coastal grid cell can then lie several covariate cells inland. Default
##'   `0`: no filling.
##' @param sref Optional spatial reference to use as the target spatial
##'   reference for all inputs. If supplied, it should be coercible to an
##'   `admove_sref` object.
##' @param tref Optional time reference to use as the target time reference for
##'   all inputs. If supplied, it should be coercible to an `admove_tref`
##'   object.
##' @param transform_sref Logical; if `TRUE`, spatial components are
##'   transformed or rescaled to a common spatial reference where possible. If
##'   `FALSE` (default), all spatial references must already match.
##' @param shift_tref Logical; if `TRUE`, temporal components are shifted or
##'   harmonised to a common time reference where possible. If `FALSE`
##'   (default), all time references must already match.
##' @param verbose Logical; if `TRUE`, informative messages are printed during
##'   processing. Default is `TRUE`.
##'
##' @details
##' The function first determines a common spatial reference (`sref`) and time
##' reference (`tref`) either from the user-supplied targets or from the input
##' objects. If `transform_sref = FALSE` or `shift_tref = FALSE`, all inputs
##' must already be compatible. Otherwise, inputs are harmonised to the chosen
##' target references.
##'
##' If `trange` is not supplied, it is inferred from the union of tag and
##' covariate time ranges. If no valid time range can be determined, a default
##' range of `c(0, 1)` is used.
##'
##' If spline knots are not supplied, default knots are placed at quantiles of
##' the covariate values the tags experienced (`knots_from = "tags"`): each
##' covariate is interpolated at the tag observations as in the likelihood, and
##' each tag counts equally, however many observations it has, so a few
##' archival tags do not set the knots for all tags. Knots from the whole field
##' (`knots_from = "fields"`, or when there are no tags) often lie in parts of the
##' covariate range no tag visits, where the preference function is not
##' informed by the data. Use [cov_at_tags()] to inspect the values.
##'
##' The number of knots is `n_knots_tax` per covariate for taxis (default
##' three: the 5%, 50% and 95% quantiles) and `n_knots_dif` for diffusion
##' (default one: the median, i.e. constant diffusion). Two knots
##' are placed at the 25% and 75% quantiles, four at the 5%, 30%, 70% and 95%
##' quantiles, and five or more evenly between the 5% and 95% quantiles. One
##' knot gives a constant function and two knots a linear one (a natural cubic
##' spline through two points is a straight line). All covariates share the
##' same number of knots. The spline coefficients created by [default_par()]
##' are sized from these knots, so set the number of knots here rather than
##' editing `dat$knots_tax` or `dat$knots_dif` afterwards.
##'
##' The returned object also contains default prediction components in
##' `dat$pred`, including:
##' \describe{
##'   \item{`pred$time`}{A sequence of 10 prediction time points over `trange`.}
##'   \item{`pred$cov`}{Prediction ranges for each covariate.}
##'   \item{`pred$grid`}{The prediction grid, if a grid was supplied.}
##' }
##'
##' Additional defaults used later during fitting are also stored in the output,
##' including `eps`, `var_init_kf`, `log2steps`, and `p_init`. The time
##' step is set by `conf$min_dt` (see [default_conf()]); a number assigned to
##' `dat$min_dt` is still used when `conf$min_dt` is `"auto"`.
##'
##' @return
##' An object of class `admove_data`, containing the processed grid, fields,
##' tags, spline knots, prediction settings, and associated spatial and temporal
##' reference information. The covariates are stored in `dat$cov` and the flow
##' fields in `dat$flow`, each as a named list.
##'
##' @examples
##' ctags <- prep_tags(
##'   skjepo$ctags,
##'   tag_type = "c",
##'   names = c(
##'     t0 = "date_time", t1 = "date_caught",
##'     x0 = "rel_lon",   x1 = "recap_lon",
##'     y0 = "rel_lat",   y1 = "recap_lat"
##'   ),
##'   date_origin = "1899-12-30")
##'
##' ## prepare data-storage tags
##' dtags <- prep_tags(
##'   skjepo$dtags,
##'   tag_type = "d",
##'   names = c(t = "time", x = "mptlon", y = "mptlat"),
##'   date_origin = "1899-12-30")
##'
##' grid <- create_grid(x = skjepo$grid, cellsize = c(10, 10))
##'
##' sst <- prep_cov(skjepo$cov)
##'
##' dat <- setup_data(
##'   grid = grid,
##'   fields = list(sst = sst),
##'   tags = c(dtags, ctags),
##'   transform_sref = TRUE,
##'   shift_tref = TRUE
##' )
##'
##' ## five taxis knots and a linear diffusion function
##' dat5 <- setup_data(
##'   grid = grid,
##'   fields = list(sst = sst),
##'   tags = c(dtags, ctags),
##'   n_knots_tax = 5,
##'   n_knots_dif = 2,
##'   transform_sref = TRUE,
##'   shift_tref = TRUE
##' )
##'
##' @export
setup_data <- function(grid = NULL,
                       fields = NULL,
                       tags = NULL,
                       seasonal_fields = FALSE,
                       effort = NULL,
                       trange = NULL,
                       knots_tax = NULL,
                       knots_dif = NULL,
                       n_knots_tax = 3,
                       n_knots_dif = 1,
                       knots_from = c("tags", "fields"),
                       fill_na = 0,
                       sref = NULL,
                       tref = NULL,
                       transform_sref = FALSE,
                       shift_tref = FALSE,
                       verbose = TRUE) {

  n_knots_tax <- .check_n_knots(n_knots_tax, "n_knots_tax")
  n_knots_dif <- .check_n_knots(n_knots_dif, "n_knots_dif")
  knots_from <- match.arg(knots_from)
  if (!is.null(effort)) .check_experimental()
  if (!identical(fill_na, "grid")) fill_na <- .check_n_rings(fill_na, "fill_na")

  res <- list()

  ## scalar fields (admove_cov) are stored in 'cov', vector fields (admove_flow)
  ## in 'adv'; conf assigns them their roles by name
  fl <- .split_fields(fields)
  cov <- fl$cov
  adv <- fl$flow
  sea <- .check_seasonal_fields(seasonal_fields, fl$names)
  seasonal_cov <- unname(sea[names(cov)])
  seasonal_flow <- sea[names(adv)]

  ## Vector fields go through the same harmonisation as the scalar fields (sref
  ## and tref, NA filling, grid pruning, tag and time checks) as extra entries of
  ## 'cov', found again by their keys, and are split off before the splines.
  adv_keys <- NULL
  if (!is.null(adv)) {
    adv_flat <- .flow_flatten(adv)
    adv_keys <- paste0(".flow:", names(adv_flat))
    names(adv_flat) <- adv_keys
    tmpl <- if (!is.null(cov)) cov else adv_flat
    cov <- .cov_list_keep(c(unclass(cov), unclass(adv_flat)), tmpl)
  }

  ## accept a list of tag objects as well as c(dtags, ctags)
  if (!is.null(tags) && !inherits(tags, "admove_tags")) {
    if (is.list(tags) && !is.data.frame(tags)) {
      tags <- combine_tags(tags)
    } else {
      stop("'tags' must be an 'admove_tags' object (see prep_tags()), ",
           "or several combined with c() or list().")
    }
  }
  if (!is.null(effort)) effort <- prep_effort(effort, verbose = verbose)

  ## choose master sref
  if (!is.null(sref)) {
    sref_target <- create_sref(sref$crs, sref$units, sref$crs_scale)
  } else sref_target <- NULL
  if (!is.null(sref_target)) {
    if (!inherits(sref_target, "admove_sref")) {
      stop("'sref_target' must be an admove_sref.")
    }
    master_sref <- sref_target
  } else if (!is.null(grid)) {
    master_sref <- sref(grid)
  } else if (!is.null(cov)) {
    master_sref <- sref(cov[[1]])
  } else if (!is.null(tags)) {
    master_sref <- sref(tags)
  } else master_sref <- NULL

  if (transform_sref) {

    ## harmonise everything to master (units only; CRS must match)
    if (!is.null(grid)) grid <- add_sref(grid,  master_sref, verbose, transform_sref)
    if (!is.null(tags)) tags <- add_sref(tags, master_sref, verbose, transform_sref)
    if (!is.null(cov)){
      cov <- lapply(cov, add_sref, sref = master_sref, verbose = verbose,
                    transform_crs = transform_sref)
      cov <- .add_class(cov, "admove_cov_list")
    }
    if (!is.null(effort)) {
      effort <- .relist_effort(lapply(effort, add_sref, sref = master_sref,
                                      verbose = verbose,
                                      transform_crs = transform_sref), effort)
    }

  } else {

    ## strict check
    bad <- character(0)

    if (!is.null(grid) &&
          !sref_equal(sref(grid), master_sref))  bad <- c(bad, "grid")
    if (!is.null(tags) &&
          !sref_equal(sref(tags), master_sref)) bad <- c(bad, "tags")

    cov_bad <- NULL
    if (!is.null(cov)) cov_bad <- which(vapply(cov,
                                                   function(z)
                                                     !sref_equal(sref(z),
                                                                  master_sref), logical(1)))
    if (length(cov_bad)) bad <- c(bad, .field_label(names(cov)[cov_bad]))

    eff_bad <- NULL
    if (!is.null(effort)) eff_bad <- which(vapply(effort,
                                                  function(z)
                                                    !sref_equal(sref(z),
                                                                master_sref), logical(1)))
    if (length(eff_bad)) bad <- c(bad, paste0("effort[[", eff_bad, "]]"))

    if (length(bad)) {
      if (is.null(sref_target)) {
        stop("Spatial reference mismatch for: ", paste(bad, collapse = ", "),
             ". Provide 'sref' AND set transform_sref=TRUE, or fix inputs.")
      } else {
        stop("Spatial reference mismatch for: ", paste(bad, collapse = ", "),
             ". Set transform_sref=TRUE, or fix inputs.")
      }
    }
  }

  ## choose master tref
  if (!is.null(tref)) {
    tref_target <- create_tref(tref$origin, tref$units, tref$period)
  } else tref_target <- NULL
  if (!is.null(tref_target)) {
    if (!inherits(tref_target, "admove_tref")) {
      stop("'tref_target' must be an admove_tref.")
    }
    master_tref <- tref_target
  } else if (!is.null(cov)) {
    master_tref <- tref(cov[[1]])
  } else if (!is.null(tags)) {
    master_tref <- tref(tags)
  } else master_tref <- NULL

  period_cov <- if (!is.null(master_tref)) master_tref$period
  if ((any(seasonal_cov) || any(seasonal_flow)) &&
        is.null(.get_period(list(period = period_cov)))) {
    stop("seasonal_fields = TRUE needs a seasonal period in the time reference, ",
         "e.g. create_tref(..., period = 12) for monthly time units with an ",
         "annual cycle.", call. = FALSE)
  }

  if (shift_tref) {

    if (!is.null(tags)) tags <- add_tref(tags, master_tref, verbose, shift_tref)
    if (!is.null(cov)){
      ## Warn when a covariate has no tref origin: add_tref will label it with
      ## the new origin but cannot shift the stored time values, so the time
      ## axis will remain in whatever system the raw array was in (e.g. absolute
      ## decimal years). Use date_decimal = TRUE / date_format in prep_cov() to
      ## give the covariate a proper origin before calling setup_data().
      no_origin <- vapply(cov, function(z) {
        tr <- try(tref(z), silent = TRUE)
        if (inherits(tr, "try-error") || is.null(tr)) return(TRUE)
        .is_na_scalar(tr$origin)
      }, logical(1))
      if (any(no_origin)) {
        warning(
          "shift_tref = TRUE but the following field(s) have no tref ",
          "origin (tref$origin is NA): ",
          paste(unique(.field_label(names(cov)[no_origin])), collapse = ", "),
          ". The time values in these fields cannot be shifted and will ",
          "remain in their original time system. This will likely cause a ",
          "time-axis mismatch with the tags, making the field(s) ",
          "inaccessible during fitting (silent zero-gradient). Fix: call ",
          "prep_cov(..., date_decimal = TRUE) or supply date_format / ",
          "date_origin so the field gets a proper tref before setup_data().",
          call. = FALSE
        )
      }
      cov <- lapply(cov, add_tref, tref = master_tref, verbose = verbose,
                    shift_origin = shift_tref)
      cov <- .add_class(cov, "admove_cov_list")
    }
    if (!is.null(effort)) {
      effort <- .relist_effort(lapply(effort, add_tref, tref = master_tref,
                                      verbose = verbose,
                                      shift_origin = shift_tref), effort)
    }


  } else {

    ## strict check
    bad <- character(0)

    if (!is.null(tags) &&
          !tref_equal(tref(tags), master_tref)) bad <- c(bad, "tags")

    cov_bad <- NULL
    if (!is.null(cov)) cov_bad <- which(vapply(cov,
                                               function(z)
                                                 !tref_equal(tref(z),
                                                              master_tref), logical(1)))
    if (length(cov_bad)) bad <- c(bad, .field_label(names(cov)[cov_bad]))

    eff_bad <- NULL
    if (!is.null(effort)) eff_bad <- which(vapply(effort,
                                                  function(z)
                                                    !tref_equal(tref(z),
                                                                master_tref), logical(1)))
    if (length(eff_bad)) bad <- c(bad, paste0("effort[[", eff_bad, "]]"))

    if (length(bad)) {
      if (is.null(tref_target)) {
        stop("Time reference mismatch for: ", paste(bad, collapse = ", "),
             ". Provide 'tref' AND set shift_tref=TRUE, or fix inputs.")
      } else {
        stop("Time reference mismatch for: ", paste(bad, collapse = ", "),
             ". Set shift_tref=TRUE, or fix inputs.")
      }
    }
  }


  ## Flow fields in physical units -> model units along the grid axes;
  ## needs the final sref and tref, hence after the harmonisation above
  if (!is.null(adv)) {
    idx <- match(adv_keys, names(cov))
    conv <- .flow_to_model_units(.flow_unflatten(unclass(cov)[idx], adv), verbose)
    flat <- .flow_flatten(conv)
    for (k in seq_along(idx)) cov[[idx[k]]] <- flat[[k]]
    adv <- conv
  }

  ## Time range -----------------------------------------
  if (!is.null(tags)) {
    dim_tags <- get_dim_tags(tags)
    trange <- c(trange, range(dim_tags$trange))
  }
  if (!is.null(cov)) {
    trange <- c(trange, range(.get_cov_trange(cov)))
  }
  trange <- range(trange)

  if (is.null(trange) || any(is.infinite(trange))) {
    trange <- c(0,1)
  } else if (trange[2] == trange[1]) {
    trange[2] <- trange[1] + 1
  }

  res$trange <- trange

  ## Space -------------------------------------------
  res$grid <- check_grid(grid)


  ## Covariates --------------------------------------
  res$cov <- check_cov(cov, verbose)
  cells_cov_na <- NULL
  if (!is.null(res$cov) && identical(fill_na, "grid")) {
    res$cov <- .fill_cov_for_grid(res$cov, res$grid, verbose)
  } else if (!is.null(res$cov) && fill_na > 0) {
    res$cov <- fill_cov(res$cov, n_rings = fill_na, verbose = verbose)
  }

  if (!is.null(res$cov)) {

    ## space
    xyranges_cov <- .get_cov_xyrange(res$cov)
    res$xrange_cov <- xyranges_cov$xr
    res$yrange_cov <- xyranges_cov$yr

    ## Check if any cov NA where needed for interpol given provided grid
    if (!is.null(grid)) {
      res$grid <- .snap_grid_to_cov(res$grid, res$cov, xyranges_cov$xr,
                                    xyranges_cov$yr)
      err <- .cov_na_cells(res$cov, res$grid, xyranges_cov$xr,
                           xyranges_cov$yr)

      if (length(err) > 0) {
        ## kept to explain the tags that check_tags() drops from these cells
        grid_before_cov <- res$grid
        cells_cov_na <- err

        if (verbose) {
          message(length(err), " grid cell(s) removed because the covariate(s) can not be calculated there (lead to NA): ", .format_ids(err), ". Removing them in order to avoid problems during fitting later. \n")
        }

        ind <- match(err, res$grid$celltable)
        res$grid$celltable[ind] <- NA
        res$grid$celltable[!is.na(res$grid$celltable)] <-
          1:sum(!is.na(res$grid$celltable))
        res$grid$xygrid <- res$grid$xygrid[-err,]
        res$grid$igrid <- res$grid$igrid[-err,]

      }
    }

    ## times
    res$time_cov <- lapply(res$cov, function(x) as.numeric(dimnames(x)[[3]]))
    ## the flow field entries (u and v of each field) carry seasonal_flow until
    ## they are split off below
    res$seasonal_cov <- c(seasonal_cov, rep(unname(seasonal_flow), each = 2L))

  } else {
    res$xrange_cov <- NULL
    res$yrange_cov <- NULL
    res$time_cov <- NULL
    res$seasonal_cov <- logical(0)
  }

  ## Effort ------------------------------------------
  if (!is.null(effort)) {

    effort <- .pad_effort(effort, res$grid, verbose)
    res$effort <- effort
    res$effort_types <- base::names(effort)
    xyranges_eff <- .get_cov_xyrange(effort)
    res$xrange_eff <- xyranges_eff$xr
    res$yrange_eff <- xyranges_eff$yr
    res$time_eff <- lapply(effort, function(x) as.numeric(dimnames(x)[[3]]))
    res$tlim_eff <- .effort_time_limits(effort)
    res$effort_scale <- .effort_scale(effort)
    ## capture or detection effort (see prep_effort()); detectors of
    ## prep_detectors(), NULL for gridded effort
    res$effort_kind <- unname(.get_effort_kind(effort))
    dets <- attr(effort, "detectors")
    res$effort_det <- if (is.null(dets)) vector("list", length(effort)) else unname(dets)
    ## ping rate of detector types (prep_detectors(ping_rate = )), NA otherwise
    res$effort_ping <- unname(.effort_ping_rates(res$effort_det))

    if (!is.null(res$grid) && verbose) {
      fine <- vapply(effort, function(f) {
        xc <- as.numeric(dimnames(f)[[1]])
        yc <- as.numeric(dimnames(f)[[2]])
        dx <- if (length(xc) > 1) stats::median(diff(xc)) else Inf
        dy <- if (length(yc) > 1) stats::median(diff(yc)) else Inf
        dx < 0.99 * res$grid$cellsize[1] || dy < 0.99 * res$grid$cellsize[2]
      }, logical(1))
      if (any(fine)) {
        message("Effort field(s) ", paste(res$effort_types[fine], collapse = ", "),
                " are finer than the model grid. The effort is evaluated at the ",
                "grid cell centres, not averaged over the cells, so patchy effort ",
                "can be missed or exaggerated. Consider aggregating the effort to ",
                "the model grid.")
      }
    }
  }

  ## Tags --------------------------------------------
  if (!is.null(tags)) {
    if (verbose && length(cells_cov_na) > 0) {
      .message_tags_in_cells(tags, grid_before_cov, cells_cov_na, fill_na)
    }
    res$tags <- check_tags(tags, res$grid,
                           remove_non_recovered_tags = is.null(effort),
                           verbose = verbose)
  }

  ## Remove tag positions on NA covariate cells -------
  ## check_tags() only guards against NA *grid* cells. A tag can still sit on
  ## (or next to) a covariate cell that is NA, where the bilinear interpolation
  ## used in the likelihood returns NaN and causes NaN objective/gradient
  ## evaluations during minimisation. Evaluate each covariate at the tag
  ## positions, matching how the likelihood accesses them (only time slices with
  ## t2index() > 0 are used), and drop the offending entries.
  if (!is.null(res$cov) && !is.null(res$tags) && nrow(res$tags) > 0) {
    bad <- rep(FALSE, nrow(res$tags))
    for (v in .cov_at_tags(res, period_cov)) {
      bad <- bad | (is.na(v) & attr(v, "slice") > 0)
    }
    if (any(bad)) {
      bad_ids <- unique(res$tags$id[bad])
      if (verbose) {
        message(sum(bad), " entr", if (sum(bad) == 1) "y" else "ies",
                " removed because the tag position falls where a covariate is NA",
                " (tag id", if (length(bad_ids) == 1) "" else "s", ": ",
                .format_ids(bad_ids), ").")
      }
      res$tags <- res$tags[!bad, , drop = FALSE]
      ## Drop tags left with a single observation (need release + recovery),
      ## matching the recovered-tags filter in check_tags(). With effort,
      ## single-observation tags are the non-recovered ones and are kept.
      if (is.null(effort)) {
        keep_id <- names(which(table(res$tags$id) > 1))
        res$tags <- res$tags[res$tags$id %in% keep_id, , drop = FALSE]
      }
      ## dropping rows here can also remove candidate positions of an ambiguous
      ## recapture, so restore the probability normalisation (see check_tags())
      res$tags <- .renormalise_events(res$tags, verbose)
      if (nrow(res$tags) == 0) {
        stop("No tags remain after removing positions on NA covariate cells.")
      }
    }
  }

  ## Check covariate–tag time overlap -----------------
  ## t2index() returns 0 only when t < min(time_cov) and otherwise clamps: a tag
  ## above the covariate range silently gets the LAST slice. Both directions are
  ## therefore checked. Above the range some overshoot is normal -- slices are
  ## labelled by their start, so a tag in the last month sits up to one slice
  ## spacing beyond the last label -- so only a substantial overshoot is
  ## flagged, and a single-slice covariate (a climatology) is skipped since it
  ## is legitimately used for every time. Seasonal covariates are checked on the
  ## wrapped times, as t2index() reads them.
  if (!is.null(res$time_cov) && !is.null(res$tags) && nrow(res$tags) > 0) {
    for (i in seq_along(res$time_cov)) {
      tt <- res$tags$t
      if (isTRUE(res$seasonal_cov[i])) tt <- tt %% period_cov
      tag_min <- min(tt, na.rm = TRUE)
      tag_max <- max(tt, na.rm = TRUE)
      tc <- res$time_cov[[i]]
      is_adv <- isTRUE(names(res$cov)[i] %in% adv_keys)
      ## u and v of a field share their times: check the field once
      if (is_adv && grepl("_v$", names(res$cov)[i])) next
      lab <- .field_label(names(res$cov)[i])
      cov_min <- min(tc, na.rm = TRUE)
      cov_max <- max(tc, na.rm = TRUE)

      if (tag_max < cov_min) {
        warning(
          "All tag times are below the minimum time of ", lab,
          ": tags span [", signif(tag_min, 5), ", ", signif(tag_max, 5),
          "], the field spans [", signif(cov_min, 5), ", ",
          signif(cov_max, 5), "]. ",
          "The field will be inaccessible during fitting (t2index returns ",
          "0 for all observations), resulting in a zero gradient and no ",
          "parameter movement. Fix: ensure both use the same time system, ",
          "e.g. call prep_cov(..., date_decimal = TRUE) and ",
          "setup_data(..., shift_tref = TRUE).",
          call. = FALSE
        )
        next
      }

      if (length(tc) < 2) next

      tol <- stats::median(diff(sort(tc)), na.rm = TRUE)
      if (!is.finite(tol) || tol <= 0) tol <- 0

      above <- which(tt > cov_max + tol)
      if (length(above) > 0) {
        warning(
          length(above), " of ", nrow(res$tags), " tag observation",
          if (length(above) == 1) "" else "s",
          " lie beyond the last time slice of ", lab,
          ": those tag times span [", signif(min(tt[above]), 8),
          ", ", signif(max(tt[above]), 8), "], the field spans [",
          signif(cov_min, 5), ", ", signif(cov_max, 5), "]. ",
          "t2index() clamps them, so they are all evaluated against the LAST ",
          "slice of the field regardless of their date, silently and without ",
          "error. Fix: ensure the tags and the field use the same time ",
          "system, e.g. give the tags a real time reference in prep_tags() ",
          "via 'date_origin' / 'date_format' / 'date_decimal', or extend the ",
          "field in time. If the field is a climatology that repeats ",
          "every period, use setup_data(..., seasonal_fields = TRUE).",
          call. = FALSE
        )
      }
    }
  }


  ## Split the flow fields off again ------------
  if (!is.null(adv)) {
    idx <- match(adv_keys, names(res$cov))
    if (anyNA(idx)) {
      stop("A flow field was dropped while checking the covariates ",
           "(e.g. because all its values are NA).", call. = FALSE)
    }
    flat <- unclass(res$cov)[idx]
    names(flat) <- sub("^\\.flow:", "", adv_keys)
    res$flow <- .flow_unflatten(flat, adv)
    res$xrange_flow <- res$xrange_cov[idx, , drop = FALSE]
    res$yrange_flow <- res$yrange_cov[idx, , drop = FALSE]
    res$time_flow <- res$time_cov[idx]
    names(res$time_flow) <- names(flat)
    res$seasonal_flow <- seasonal_flow

    keep <- setdiff(seq_along(res$cov), idx)
    if (length(keep) > 0L) {
      res$cov <- .cov_list_keep(unclass(res$cov)[keep], res$cov)
      res$xrange_cov <- res$xrange_cov[keep, , drop = FALSE]
      res$yrange_cov <- res$yrange_cov[keep, , drop = FALSE]
      res$time_cov <- res$time_cov[keep]
      res$seasonal_cov <- res$seasonal_cov[keep]
    } else {
      res$cov <- NULL
      res$xrange_cov <- res$yrange_cov <- res$time_cov <- NULL
      res$seasonal_cov <- logical(0)
    }
    ## the knot defaults below read the covariates from 'cov'
    keep_local <- setdiff(seq_along(cov), match(adv_keys, names(cov)))
    cov <- if (length(keep_local) > 0L) {
      .cov_list_keep(unclass(cov)[keep_local], cov)
    } else NULL
  }

  ## Check effort-tag time overlap --------------------
  if (!is.null(res$effort) && !is.null(res$tags) && nrow(res$tags) > 0 && verbose) {
    tlim <- range(unlist(res$tlim_eff))
    out <- res$tags$t < tlim[1] | res$tags$t >= tlim[2]
    if (any(out)) {
      message(sum(out), " tag observation(s) lie outside the time range of the ",
              "effort fields [", signif(tlim[1], 6), ", ", signif(tlim[2], 6),
              "). The capture rate is zero there.")
    }
  }


  ## Splines ------------------------------------------
  if (!is.null(res$cov)) {
    res$time_spline <- lapply(seq_along(res$cov), function(x) 0)
  } else {
    res$time_spline <- list()
  }


  ## a plain vector of knots with one covariate is that covariate's column,
  ## not one knot for each of several covariates
  n_cov_local <- length(cov)
  as_knot_mat <- function(k) {
    if (is.null(k) || !is.null(dim(k)) || n_cov_local != 1L) return(k)
    matrix(k, ncol = 1L, dimnames = list(NULL, names(cov)))
  }
  knots_tax <- as_knot_mat(knots_tax)
  knots_dif <- as_knot_mat(knots_dif)
  res$knots_tax <- knots_tax
  res$knots_dif <- knots_dif
  res$knots_from <- c(tax = "user", dif = "user")

  ## Default knots from the covariate values at the tag observations, one
  ## weight per tag; see dev/code_notes.org, "Default knot placement".
  ## Computed after the pruning above, so dropped positions do not count.
  if ((is.null(knots_tax) || is.null(knots_dif)) && !is.null(cov)) {
    knot_vals <- lapply(cov, function(x) as.numeric(unclass(x)))
    knot_w <- NULL
    from <- "fields"
    if (knots_from == "tags" && !is.null(res$tags) && nrow(res$tags) > 0) {
      at_tags <- .cov_at_tags(res, period_cov)
      ok <- vapply(at_tags, function(v) any(is.finite(v)), logical(1))
      if (verbose && any(!ok)) {
        message("No tag observation lies within ",
                .knot_cov_labels(cov, which(!ok)),
                ", so its default knots are taken from the whole field.")
      }
      if (any(ok)) {
        w <- .tag_weights(res$tags)
        knot_w <- rep(list(NULL), length(cov))
        knot_vals[ok] <- lapply(at_tags[ok], as.numeric)
        knot_w[ok] <- list(w)
        from <- "tags"
      }
    }
    names(knot_vals) <- names(cov)
    if (is.null(knots_tax)) {
      res$knots_tax <- .default_knots(knot_vals, n_knots_tax, "n_knots_tax",
                                      knot_w)
      res$knots_from[["tax"]] <- from
    }
    if (is.null(knots_dif)) {
      res$knots_dif <- .default_knots(knot_vals, n_knots_dif, "n_knots_dif",
                                      knot_w)
      res$knots_from[["dif"]] <- from
    }
  }
  if (!is.null(knots_tax)) .warn_duplicated_knots(res$knots_tax, "knots_tax")
  if (!is.null(knots_dif)) .warn_duplicated_knots(res$knots_dif, "knots_dif")


  ## Prediction ---------------------------------------
  pred <- list()
  pred$time <- seq(trange[1], trange[2], length.out = 10)
  if (!is.null(res$cov)) pred$cov <- sapply(res$cov,
                                        function(x) seq(min(x, na.rm = TRUE),
                                          max(x, na.rm = TRUE),
                                          length.out = 100))
  if (!is.null(res$grid)) pred$grid <- res$grid
  res$pred <- pred

  ## Other variables -----------------------------------
  res$eps <- 0.000001
  res$var_init_kf <- 1e-6
  res$log2steps <- 0
  res$p_init <- c(0,0)

  ## Return
  res <- .add_class(res, "admove_data")
  res <- add_sref(res, master_sref)
  res <- add_tref(res, master_tref, verbose = verbose)

  return(res)
}



##' Summarise admove data
##'
##' @description Summarise data of any `admove` object
##'
##' @param object an object of class `admove_data` (created by `setup_data`) or an
##'   object containing such an object (`admove_data`, `admove_sim`, or
##'   `admove`).
##' @param conf Optional configuration (see [default_conf()]) whose field roles
##'   are listed. If `NULL`, those of `object$conf` (simulations and fits) or
##'   else of [default_conf()].
##' @param ... Additional arguments
##'
##' @details The overview of the fields lists each field with its kind (scalar
##'   or vector), number of time slices, whether it repeats every period
##'   (`seasonal_fields` in [setup_data()]) and the model components it is used
##'   in (`conf$taxis`, `conf$diffusion`, `conf$transport`).
##'
##' @return The data object, invisibly.
##'
##' @examples
##'
##' summarise_data(skjepo$sim$dat)
##'
##' @name summarise_data
##' @export
summarise_data <- function(object, conf = NULL, ...) {
  x <- object

  if(inherits(x, "admove_sim")) {
    dat <- x$dat
  } else if(inherits(x, "admove")) {
    dat <- x$dat
  } else if(inherits(x, "admove_data")) {
    dat <- x
  } else stop("Please provide an object of class 'admove_data' or an object containing an such an object (e.g. admove_sim, admove).")
  conf_src <- if (!is.null(conf)) "conf" else if (!is.null(x$conf)) "the model's conf"
  if (is.null(conf) && !inherits(x, "admove_data")) conf <- x$conf

  summarise_grid(dat$grid)
  cat("\n")
  .summarise_fields(dat, conf, conf_src)
  summarise_cov(dat$cov)
  cat("\n")
  if (length(dat$flow) > 0L) {
    for (nm in names(dat$flow)) {
      cat("Flow field '", nm, "'",
          if (isTRUE(dat$seasonal_flow[nm])) " (repeats every period)",
          ":\n", sep = "")
      print(dat$flow[[nm]])
    }
    cat("\n")
  }
  summarise_tags(dat$tags)
  .summarise_knots(dat)

  invisible(dat)
}


## One line per field: name, kind, time slices, whether it repeats every
## period, and its roles (of 'conf', or else of default_conf()).
.summarise_fields <- function(dat, conf = NULL, conf_src = NULL) {

  cov_nms <- as.character(names(dat$cov))
  adv_nms <- as.character(names(dat$flow))
  if (length(cov_nms) + length(adv_nms) == 0L) return(invisible(NULL))

  if (is.null(conf)) {
    conf <- suppressWarnings(default_conf(dat, verbose = FALSE))
    conf_src <- "default_conf()"
  }
  roles <- tryCatch(.roles(dat, conf), error = function(e) NULL)
  role_of <- function(nm, kind) {
    if (is.null(roles)) return("?")
    i <- if (kind == "scalar") match(nm, cov_nms) else match(nm, adv_nms)
    r <- if (kind == "scalar") c(taxis = i %in% roles$tax,
                                 diffusion = i %in% roles$dif) else
      c(transport = i %in% roles$transport)
    if (any(r)) paste(names(r)[r], collapse = ", ") else "none"
  }

  sea_cov <- rep_len(as.logical(dat$seasonal_cov), length(cov_nms))
  sea_adv <- rep_len(as.logical(dat$seasonal_flow), length(adv_nms))
  tab <- data.frame(
    name = c(cov_nms, adv_nms),
    kind = rep(c("covariate", "flow field"), c(length(cov_nms), length(adv_nms))),
    slices = c(vapply(dat$cov, function(f) dim(f)[3], numeric(1)),
               vapply(dat$flow, function(f) dim(f$u)[3], numeric(1))),
    repeats = ifelse(c(sea_cov, sea_adv) %in% TRUE, "yes", "no"),
    roles = c(vapply(cov_nms, role_of, "", kind = "scalar"),
              vapply(adv_nms, role_of, "", kind = "vector")),
    stringsAsFactors = FALSE)

  cat("<fields>  (roles of ", if (is.null(conf_src)) "conf" else conf_src,
      ")\n", sep = "")
  out <- utils::capture.output(print(tab, row.names = FALSE, right = FALSE))
  cat(paste0("  ", sub("^ ", "", out)), sep = "\n")
  if (isTRUE(roles$dif_const)) cat("  diffusion: constant\n")
  cat("\n")

  invisible(tab)
}


## Number of knots and where the defaults came from (NULL when the data object
## does not record the source).
.summarise_knots <- function(dat) {

  if (length(dat$knots_tax) == 0 && length(dat$knots_dif) == 0) {
    return(invisible(NULL))
  }
  src <- c(tags = "field at tags", fields = "whole field",
           cov = "whole field", user = "supplied")
  line <- function(knots, from) {
    paste0(NROW(knots), " per covariate",
           if (!is.null(from)) paste0(", ", src[[from]]))
  }

  cat("<knots>\n")
  cat("  taxis:      ", line(dat$knots_tax, dat$knots_from[["tax"]]), "\n",
      sep = "")
  cat("  diffusion:  ", line(dat$knots_dif, dat$knots_from[["dif"]]), "\n",
      sep = "")

  invisible(NULL)
}



##' Covariate values at the tag observations
##'
##' @description
##' Interpolate each covariate at the positions and times of the tag
##' observations, in the same way as the likelihood does. Use it to see which
##' part of the covariate range the tags actually experienced, e.g. to choose
##' spline knots; by default, [setup_data()] places the knots at quantiles of
##' these values.
##'
##' @param object An object of class `admove_data` (created by [setup_data()])
##'   or an object containing one (`admove_sim` or `admove`).
##'
##' @return A named list with one numeric vector per covariate and one value per
##'   row of the tag data (`dat$tags`). Values are `NA` where the observation
##'   lies before the first time slice of the covariate (such observations are
##'   not evaluated in the likelihood).
##'
##' @examples
##' vals <- cov_at_tags(skjepo$sim)
##' lapply(vals, quantile, probs = c(0.05, 0.5, 0.95), na.rm = TRUE)
##'
##' @export
cov_at_tags <- function(object) {

  if (inherits(object, "admove_sim") || inherits(object, "admove")) {
    dat <- object$dat
  } else if (inherits(object, "admove_data")) {
    dat <- object
  } else {
    stop("Please provide an object of class 'admove_data' or an object ",
         "containing such an object (e.g. admove_sim, admove).", call. = FALSE)
  }
  if (length(dat$cov) == 0 || is.null(dat$tags) || nrow(dat$tags) == 0) {
    stop("The data contain no covariates or no tags.", call. = FALSE)
  }

  lapply(.cov_at_tags(dat), function(v) {
    attr(v, "slice") <- NULL
    v
  })
}




##' Plot components of an `admove_data` object
##'
##' @description
##' Create summary plots for the main components of an object of class
##' `admove_data`. Depending on which components are present, the function plots
##' the spatial grid, covariate fields, and tag data in a multi-panel layout.
##'
##' @param x An object of class `admove_data`, as returned by [setup_data()].
##' @param auto_layout Logical; if `TRUE`, the plotting layout and graphical
##'   parameters are set automatically. Default is `TRUE`.
##' @param ... Additional arguments passed to the underlying plotting functions,
##'   including [plot_grid()], [plot_cov()], and [plot_tags()].
##'
##' @details
##' The function inspects `x` and plots all available data components. If
##' present, the grid is plotted first, followed by each covariate field, and
##' then tag data split by tag type:
##' \describe{
##'   \item{`"d"`}{Archival tags.}
##'   \item{`"s"`}{Mark-resight tags.}
##'   \item{`"c"`}{Conventional tags.}
##' }
##'
##' If `auto_layout = TRUE`, panels are arranged automatically using
##' [n2mfrow()]. Panel labels are added with [add_lab()].
##'
##' @return
##' Invisibly returns `NULL`. Called for its side effect of producing plots.
##'
##' @name plot_data
##' @export
plot_data <- function(x,
                      auto_layout = TRUE,
                      ...) {

  .check_class(x, "admove_data")

  if(auto_layout){
    opar <- par(no.readonly = TRUE)
    on.exit(par(opar))
    ## one panel for the grid, one per covariate and flow field, and one
    ## per tag type
    n <- as.integer(!is.null(x$grid))
    if (!is.null(x$cov)) {
      n <- n + length(.make_cov_list(x$cov))
    }
    n <- n + length(x$flow)
    if (!is.null(x$tags)) {
      n <- n + sum(c("d", "s", "c") %in% x$tags$tag_type)
    }
    n <- max(n, 1L)
    par(mfrow = n2mfrow(n, asp = 2), mar = c(4,4,1,1), oma = c(1,1,1,1))
  }

  i = 1
  if(!is.null(x$grid)){
    plot_grid(x$grid, auto_layout = FALSE, main = "", ...)
    add_lab(LETTERS[i])
    i = i + 1
  }
  if(!is.null(x$cov)){
    for (j in 1:length(x$cov)) {
      plot_cov(x$cov, i = j, select = 1, auto_layout = FALSE,
               main = "", ...)
      add_lab(LETTERS[i])
      i = i + 1
    }
  }
  for (j in seq_along(x$flow)) {
    plot_flow(x, i = j, select = 1, auto_layout = FALSE, main = "", ...)
    add_lab(LETTERS[i])
    i = i + 1
  }
  if(!is.null(x$tags)){
    if (any(x$tags$tag_type == "d")) {
      dtags <- x$tags[x$tags$tag_type == "d",]
      plot_tags(dtags, auto_layout = FALSE, main = "", ...)
      add_lab(LETTERS[i])
      i = i + 1
    }
  }
  if(!is.null(x$tags)){
    if (any(x$tags$tag_type == "s")) {
      stags <- x$tags[x$tags$tag_type == "s",]
      plot_tags(stags, auto_layout = FALSE, main = "", ...)
      add_lab(LETTERS[i])
      i = i + 1
    }
  }
  if (!is.null(x$tags)) {
    if (any(x$tags$tag_type == "c")) {
      ctags <- x$tags[x$tags$tag_type == "c",]
      plot_tags(ctags, auto_layout = FALSE, main = "", ...)
      add_lab(LETTERS[i])
      i = i + 1
    }
  }

}






## s3 methods ------------------------------------------------------------------------

##' @rdname plot_data
##' @export
plot.admove_data <- function(x, ...) {
  plot_data(x, ...)
}


##' @method summary admove_data
##' @rdname summarise_data
##' @export
summary.admove_data <- function(object, ...) {
  summarise_data(object, ...)
}


##' @rdname print-admove
##' @method print admove_data
##' @export
print.admove_data <- function(x, ...) {
  tmp <- x
  attributes(tmp) <- NULL
  NextMethod("print", tmp, ...)
}


## Helpers ----------------------------------------------------------------------

## Validate a number of spline knots: a single whole number of at least one.
.check_n_knots <- function(n, name) {

  if (!is.numeric(n) || length(n) != 1L || !is.finite(n) || n < 1 ||
        n != round(n)) {
    stop("'", name, "' must be a single whole number of at least 1.",
         call. = FALSE)
  }

  as.integer(n)
}


## Default spline knots: `n` quantiles of each covariate, as a matrix with knots
## in rows and one column per covariate. `vals` is a list with one numeric
## vector per covariate (the field or the values at the tags) and `w` an
## optional list of matching weights (NULL entries: unweighted). A covariate
## with too few distinct values gives repeated knots, which the natural spline
## cannot pass through, so say which covariate it is instead of failing later
## inside the likelihood.
.default_knots <- function(vals, n, name, w = NULL) {

  knots <- vapply(seq_along(vals),
                  function(i) .wquantile(vals[[i]], w[[i]], get_pretty_probs(n)),
                  numeric(n))
  knots <- matrix(knots, nrow = n, ncol = length(vals))

  dup <- which(apply(knots, 2, function(k) any(duplicated(k))))
  if (length(dup) > 0) {
    warning("With ", name, " = ", n, ", some default knots coincide for ",
            .knot_cov_labels(vals, dup), " (too few distinct covariate values). ",
            "This will likely give an error! Use fewer knots or supply the ",
            "knot matrix directly.", call. = FALSE)
  }

  knots
}


## Indices (rows of grid$xygrid) of the grid cells at whose centre a covariate
## cannot be interpolated in some time slice. setup_data() and
## .prune_grid_to_cov() remove these cells. The likelihood evaluates the
## unrounded coordinates, so this must too: rounding here once kept cells 1e-13
## outside the covariate range, which are NaN in the fit (snap them with
## .snap_grid_to_cov() instead). See dev/code_notes.org, "Grid cells at the
## covariate edge".
.cov_na_cells <- function(cov, grid, xr, yr) {

  err <- NULL
  for (i in seq_along(cov)) {
    covi <- cov[[i]]
    for (j in seq_len(dim(covi)[3])) {
      liv <- RTMB::interpol2Dfun(covi[,,j],
                                 xlim = xr[i,],
                                 ylim = yr[i,],
                                 R = 1)
      tmp <- liv(grid$xygrid[,1], grid$xygrid[,2])
      err <- c(err, which(is.na(tmp)))
    }
  }

  sort(unique(err))
}


## Move grid cell centres that lie within a round-off tolerance outside a
## covariate's range onto its edge. The covariate coordinates are parsed back
## from the dimnames (15 significant digits), so a cell centre that coincides
## with the first or last covariate node can come out ~1e-13 outside, where
## interpol2Dfun() returns NaN. The tolerance (1e-6 of the node spacing) moves
## nothing that is really outside.
.snap_grid_to_cov <- function(grid, cov, xr, yr) {

  if (is.null(grid) || is.null(cov) || length(cov) == 0L) return(grid)

  snap <- function(v, lo, hi, n) {
    spacing <- (hi - lo) / pmax(n - 1, 1)
    spacing <- spacing[spacing > 0]
    if (length(spacing) == 0L) return(v)
    tol <- 1e-6 * min(spacing)
    ## ascending (descending) so that of two edges within tol the inner wins
    for (e in sort(lo)) v[v < e & v > e - tol] <- e
    for (e in sort(hi, decreasing = TRUE)) v[v > e & v < e + tol] <- e
    v
  }

  nx <- vapply(cov, function(x) dim(x)[1L], numeric(1L))
  ny <- vapply(cov, function(x) dim(x)[2L], numeric(1L))
  grid$xygrid[, 1L] <- snap(grid$xygrid[, 1L], xr[, 1L], xr[, 2L], nx)
  grid$xygrid[, 2L] <- snap(grid$xygrid[, 2L], yr[, 1L], yr[, 2L], ny)

  grid
}


## setup_data(fill_na = "grid"): fill one ring at a time until no grid cell is
## lost to a missing covariate, or nothing is left to fill.
.fill_cov_for_grid <- function(cov, grid, verbose) {

  n_na <- function(cov) sum(vapply(cov, function(x) sum(is.na(x)), numeric(1)))

  if (is.null(grid)) {
    if (verbose) message("fill_na = \"grid\" without a grid: filling one ring.")
    return(fill_cov(cov, n_rings = 1, verbose = verbose))
  }

  xy <- .get_cov_xyrange(cov)
  grid <- .snap_grid_to_cov(grid, cov, xy$xr, xy$yr)
  n0 <- n_na(cov)
  k <- 0
  repeat {
    err <- .cov_na_cells(cov, grid, xy$xr, xy$yr)
    if (length(err) == 0) break
    before <- n_na(cov)
    cov <- fill_cov(cov, n_rings = 1, verbose = FALSE)
    if (n_na(cov) == before) break
    k <- k + 1
  }

  if (verbose) {
    message("fill_na = \"grid\": filled ", k, " ring", if (k == 1) "" else "s",
            " (", n0 - n_na(cov), " of ", n0, " NA covariate cells)",
            if (length(err) == 0) " so that no grid cell is lost" else
              paste0("; ", length(err), " grid cell(s) have no covariate data ",
                     "within reach"), ".")
  }

  cov
}


## Explain tag entries that check_tags() is about to drop because their grid
## cell was just removed for a missing covariate (its message only says "NA
## grid cell", which reads as if the input grid were masked there).
.message_tags_in_cells <- function(tags, grid, cells, fill_na) {

  ic <- grid$celltable[cbind(as.integer(cut(tags$x, grid$xgr)),
                             as.integer(cut(tags$y, grid$ygr)))]
  hit <- which(ic %in% cells)
  if (length(hit) == 0) return(invisible(NULL))

  ids <- unique(tags$id[hit])
  hint <- if (identical(fill_na, "grid")) "" else
    paste0(" Use setup_data(fill_na = \"grid\") to fill the covariate",
           " until these cells are kept.")
  message(length(hit), " tag entr", if (length(hit) == 1) "y lies" else "ies lie",
          " in the grid cell(s) removed because a covariate is NA at the cell",
          " centre (tag id", if (length(ids) == 1) "" else "s", ": ",
          .format_ids(ids), "); they are dropped below.", hint)

  invisible(NULL)
}


## Weighted quantiles that equal stats::quantile(type = 7) for equal weights:
## the sorted values sit at cumulative-weight positions running from 0 (first)
## to 1 (last), and the quantiles are interpolated linearly between them.
.wquantile <- function(x, w, probs) {

  if (is.null(w)) w <- rep(1, length(x))
  keep <- is.finite(x) & is.finite(w) & w > 0
  x <- x[keep]
  w <- w[keep]
  if (length(x) == 0) return(rep(NA_real_, length(probs)))
  if (length(x) == 1) return(rep(x, length(probs)))

  o <- order(x)
  x <- x[o]
  w <- w[o]
  n <- length(x)
  pos <- cumsum(w) - w / 2 - w[1] / 2
  pos <- pos / (sum(w) - w[1] / 2 - w[n] / 2)

  stats::approx(pos, x, xout = probs, rule = 2, ties = "ordered")$y
}


## One weight per tag row so that every tag counts equally in the default
## knots, however many observations it has. The candidate positions of an
## ambiguous recapture (see check_tags()) share one observation's weight
## according to their probabilities.
.tag_weights <- function(tags) {

  id <- as.character(tags$id)
  if (all(c("event", "prob") %in% colnames(tags))) {
    ev <- paste(id, tags$event)
    n_obs <- tapply(ev, id, function(e) length(unique(e)))
    tags$prob / as.numeric(n_obs[id])
  } else {
    1 / as.numeric(table(id)[id])
  }
}


## Slice of covariate i that times t read, wrapped into the cycle for a
## seasonal covariate (dat$seasonal_cov) exactly as .make_habi() does. Any code
## outside the likelihood that picks a covariate slice must go through this, or
## it disagrees with the fit for climatologies.
.cov_slice <- function(t, dat, i, period = .get_period(dat)) {
  sea <- isTRUE(dat$seasonal_cov[i])
  as.integer(t2index(t, dat$time_cov[[i]], period = period, seasonal = sea))
}


## Covariate values at the tag observations, interpolated exactly as the
## likelihood does (RTMB::interpol2Dfun, R = 1, on the slice .cov_slice() picks).
## One vector per covariate, one value per row of `dat$tags`, with the slice
## index as attribute "slice": NA where the covariate is NA (the NA pruning in
## setup_data() relies on this) and where slice == 0 (tag time before the first
## slice, never evaluated in the likelihood). `period` is passed by
## setup_data(), whose result has no tref attached yet.
.cov_at_tags <- function(dat, period = .get_period(dat)) {

  tags <- dat$tags
  xr <- dat$xrange_cov
  yr <- dat$yrange_cov

  res <- lapply(seq_along(dat$cov), function(i) {
    covi <- dat$cov[[i]]
    it <- .cov_slice(tags$t, dat, i, period)
    v <- rep(NA_real_, nrow(tags))
    for (j in sort(unique(it[it > 0]))) {
      rows <- which(it == j)
      liv <- RTMB::interpol2Dfun(covi[,,j],
                                 xlim = round(xr[i,], 5),
                                 ylim = round(yr[i,], 5),
                                 R = 1)
      v[rows] <- liv(round(tags$x[rows], 5), round(tags$y[rows], 5))
    }
    attr(v, "slice") <- it
    v
  })
  names(res) <- names(dat$cov)

  res
}


## Split setup_data(fields = ) into the scalar fields (admove_cov; taxis and
## diffusion) and the flow fields (admove_flow; transport). An admove_cov_list
## is taken apart into its members. Names must be unique across both kinds:
## conf$taxis, conf$diffusion and conf$transport refer to the fields by name.
.split_fields <- function(fields) {

  out <- list(cov = NULL, flow = NULL, names = character(0))
  if (is.null(fields)) return(out)

  if (inherits(fields, "admove_cov") || inherits(fields, "admove_flow")) {
    fields <- list(fields)
  }
  if (!is.list(fields) || length(fields) == 0L) {
    stop("'fields' must be a named list of fields prepared with prep_cov() ",
         "(covariates, scalar fields such as temperature) or prep_flow() (flow ",
         "fields, vector fields such as currents).", call. = FALSE)
  }

  nms <- names(fields)
  if (is.null(nms)) nms <- rep("", length(fields))
  flat <- list()
  flat_nms <- character(0)
  for (k in seq_along(fields)) {
    f <- fields[[k]]
    if (inherits(f, "admove_cov_list") ||
          (is.list(f) && !inherits(f, "admove_flow") && length(f) > 0L &&
             all(vapply(f, inherits, logical(1), "admove_cov")))) {
      sub_nms <- names(f)
      if (is.null(sub_nms)) sub_nms <- rep("", length(f))
      if (nzchar(nms[k])) {
        sub_nms <- if (length(f) == 1L && !nzchar(sub_nms)) nms[k] else
          ifelse(nzchar(sub_nms), sub_nms, paste0(nms[k], seq_along(f)))
      }
      for (j in seq_along(f)) {
        flat[[length(flat) + 1L]] <- f[[j]]
        flat_nms <- c(flat_nms, sub_nms[j])
      }
    } else if (inherits(f, "admove_cov") || inherits(f, "admove_flow")) {
      flat[[length(flat) + 1L]] <- f
      flat_nms <- c(flat_nms, nms[k])
    } else {
      lab <- if (nzchar(nms[k])) paste0("'", nms[k], "'") else paste0("number ", k)
      stop("Field ", lab, " is of class ", paste(class(f), collapse = "/"),
           ". Prepare covariates (scalar fields) with prep_cov() and flow fields ",
           "(vector fields) with prep_flow().", call. = FALSE)
    }
  }

  unnamed <- !nzchar(flat_nms)
  flat_nms[unnamed] <- paste0("field", which(unnamed))
  if (anyDuplicated(flat_nms)) {
    stop("The fields must have unique names; duplicated: ",
         paste(unique(flat_nms[duplicated(flat_nms)]), collapse = ", "), ".",
         call. = FALSE)
  }
  if (any(grepl("^\\.flow:", flat_nms))) {
    stop("Field names must not start with '.flow:'.", call. = FALSE)
  }

  is_adv <- vapply(flat, inherits, logical(1), "admove_flow")
  names(flat) <- flat_nms
  if (any(!is_adv)) out$cov <- .make_cov_list(flat[!is_adv])
  if (any(is_adv)) out$flow <- flat[is_adv]
  out$names <- flat_nms
  out
}


## setup_data(seasonal_fields = ): one value, one per field in the order of
## 'fields', or a named vector for some fields (the others FALSE). Returns one
## named value per field.
.check_seasonal_fields <- function(x, field_names) {

  nf <- length(field_names)
  if (!is.logical(x) || anyNA(x) || length(x) == 0L) {
    stop("'seasonal_fields' must be TRUE or FALSE, one logical value per ",
         "field, or a named logical vector.", call. = FALSE)
  }
  if (nf == 0L) {
    if (any(x)) stop("seasonal_fields = TRUE but no fields are given.",
                     call. = FALSE)
    return(stats::setNames(logical(0), character(0)))
  }
  if (!is.null(names(x))) {
    bad <- setdiff(names(x), field_names)
    if (length(bad) > 0L) {
      stop("Unknown field(s) in 'seasonal_fields': ", paste(bad, collapse = ", "),
           ". Available: ", paste(field_names, collapse = ", "), ".",
           call. = FALSE)
    }
    out <- stats::setNames(rep(FALSE, nf), field_names)
    out[names(x)] <- x
    return(out)
  }
  if (length(x) == 1L) return(stats::setNames(rep(x, nf), field_names))
  if (length(x) != nf) {
    stop("'seasonal_fields' has length ", length(x), " but there ",
         if (nf == 1L) "is 1 field" else paste0("are ", nf, " fields"),
         ". Supply a single value, one value per field or a named vector.",
         call. = FALSE)
  }
  stats::setNames(x, field_names)
}


## Field names for messages: the u and v components of a vector field are kept
## among the scalar fields under ".flow:<name>_u" while setup_data() runs.
.field_label <- function(nm) {
  is_adv <- grepl("^\\.flow:", nm)
  nm[is_adv] <- sub("_[uv]$", "", sub("^\\.flow:", "", nm[is_adv]))
  ## the u and v components of a vector field are one field
  paste0("field '", unique(nm), "'")
}


## Warn about repeated knots in a user-supplied knot matrix.
.warn_duplicated_knots <- function(knots, name) {

  if (length(knots) == 0 || !is.matrix(knots)) return(invisible(NULL))

  dup <- which(apply(knots, 2, function(k) any(duplicated(k))))
  if (length(dup) > 0) {
    warning("Some knots in '", name, "' are the same (column(s) ",
            paste(dup, collapse = ", "), ")! This will likely give an error!",
            call. = FALSE)
  }

  invisible(NULL)
}


.knot_cov_labels <- function(cov, i) {
  nms <- names(cov)
  lab <- if (is.null(nms)) rep("", length(cov)) else nms
  lab <- ifelse(is.na(lab) | lab == "", paste0("covariate ", seq_along(cov)),
                paste0("covariate '", lab, "'"))
  paste(lab[i], collapse = ", ")
}


## Rebuild an admove_effort object after lapply() stripped its class
.relist_effort <- function(lst, template) {
  names(lst) <- names(template)
  lst <- .add_class(lst, "admove_cov_list")
  lst <- .add_class(lst, "admove_effort")
  attr(lst, "sref") <- try(sref(lst[[1]]), silent = TRUE)
  if (inherits(attr(lst, "sref"), "try-error")) attr(lst, "sref") <- NULL
  attr(lst, "tref") <- try(tref(lst[[1]]), silent = TRUE)
  if (inherits(attr(lst, "tref"), "try-error")) attr(lst, "tref") <- NULL
  ## lapply() also stripped the kind and the detectors of detection effort
  attr(lst, "kind") <- attr(template, "kind")
  attr(lst, "detectors") <- attr(template, "detectors")
  lst
}
