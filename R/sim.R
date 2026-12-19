
## Main functions ---------------------------------------------------------------------

##' Simulate a complete admove data set
##'
##' @description
##' Simulates a complete data set for \code{admove}, including a spatial grid,
##' optional covariate fields, simulated tags, and the corresponding
##' \code{admove_data} object required for model fitting.
##'
##' @param x Any admove object to simulate from. It is recognised by its class
##'   and used as the argument it describes: a fitted model (\code{admove}) or
##'   simulation (\code{admove_sim}) as \code{fit}, a data object
##'   (\code{admove_data}) as \code{dat}, fields (\code{admove_cov},
##'   \code{admove_cov_list}, \code{admove_flow}, or a list of them) as
##'   \code{fields}, and anything else as \code{grid}. Arguments given explicitly
##'   always take precedence, so single pieces of a fitted model can be
##'   replaced, for instance \code{sim_data(fit, grid = new_grid)}. May be
##'   \code{NULL}, in which case the individual arguments are used.
##' @param grid Optional spatial grid used for simulation. If not already an
##'   \code{admove_grid}, it is converted using [create_grid()]. If no grid is
##'   given, it is taken from \code{dat} or \code{fit}, or derived from the
##'   fields (covariates or flow fields).
##' @param fields Optional named list of fields as for [setup_data()]:
##'   covariates (scalar fields, [prep_cov()]) and flow fields (vector fields,
##'   [prep_flow()]). They replace all fields of \code{dat} or \code{fit}. If
##'   \code{NULL}, the fields of \code{dat} or \code{fit} are used. A
##'   covariate is simulated with [sim_cov()] when there are no fields at all,
##'   or with \code{simulate_cov = TRUE} (one per covariate, at least one).
##'   Flow fields alone simulate without a covariate: no taxis and a constant
##'   diffusion. The roles of the fields are those of \code{conf} (see
##'   [default_conf()]); the transport moves the tags for the fields in
##'   \code{conf$transport} with a non-zero \code{par$gamma} (by default 1:
##'   the tags drift with the field, see [default_sim_par()]), or with a
##'   non-zero \code{par$drift_const}.
##' @param par Optional named list of simulation parameters, overriding the
##'   estimates of \code{fit}. Missing parameters are filled using
##'   [default_sim_par()].
##' @param dat Optional \code{admove_data} object used as a template for the
##'   simulation, overriding the data of \code{fit}. If supplied, missing
##'   inputs such as grid, covariates, time range, and spline knots are
##'   extracted from it.
##' @param conf Optional configuration list for the movement model. It is used
##'   for the simulation and returned with the simulated data. If \code{NULL},
##'   the configuration of \code{fit} is used, or [default_conf()].
##' @param fit Optional fitted \code{admove} model, or an \code{admove_sim}
##'   object. If supplied, the simulation reuses the data object, the estimated
##'   parameters, and the configuration of the fitted model, unless \code{dat},
##'   \code{par}, or \code{conf} are given explicitly.
##' @param trange Numeric vector of length 2 giving the simulation time range.
##'   If \code{NULL}, a default range is used or extracted from \code{dat}.
##' @param dt Optional interval at which tag positions are recorded, passed to
##'   [sim_tags()] as \code{dt_tags} (movement is integrated on a finer grid,
##'   see there).
##' @param simulate_cov Logical; if \code{TRUE}, the covariates are
##'   simulated even when they are already available from \code{fields},
##'   \code{dat} or \code{fit}, and one is added to flow fields alone. A
##'   simulated covariate takes the time reference of the flow fields, if any.
##' @param simple Logical; if \code{TRUE}, simple deterministic covariate fields
##'   are simulated instead of random fields.
##' @param nt Number of covariate fields (time steps) to simulate.
##' @param rho_t Temporal autocorrelation coefficient for simulated covariate
##'   fields.
##' @param sd Standard deviation used in the simulation of covariate fields.
##' @param nu Smoothness parameter of the Matérn covariance structure.
##' @param rho_s Spatial range parameter of the Matérn covariance structure,
##'   in the units of the grid axes. If \code{NULL} (default), 8 times the mean
##'   cell size; see [sim_cov()].
##' @param delta Small positive value added for numerical stability in the
##'   precision matrix.
##' @param zrange Numeric vector of length 2 giving the target range of the
##'   simulated covariate values.
##' @param matern Logical; if \code{TRUE}, a Matérn-based covariance structure is
##'   used for covariate simulation.
##' @param sim_buffer Logical; if \code{TRUE}, the simulation grid is extended by
##'   a one-cell buffer before covariates are simulated.
##' @param knots_tax Optional knot locations for the taxis component.
##' @param knots_dif Optional knot locations for the diffusion component.
##' @param n_knots_tax,n_knots_dif Optional number of default knots per
##'   covariate for the taxis and diffusion components, placed at quantiles of
##'   the whole covariate field (the tags do not exist yet when the knots are
##'   set, so not at the tags as in [setup_data()]). Ignored if the corresponding
##'   knot matrix is supplied. If \code{NULL}, the knots of a supplied data
##'   object or model are kept, and otherwise the defaults of [setup_data()] (3
##'   and 1) are used.
##' @param seasonal_fields Optional logical: whether the fields repeat every
##'   seasonal period, as in [setup_data()] (one value, one per field, or a
##'   named vector). If \code{NULL}, the setting of a supplied data object or
##'   model is kept for the fields it has (by name; not for simulated scalar
##'   fields), and otherwise \code{FALSE}.
##' @param release_events Optional data frame or matrix of release events. If
##'   \code{NULL}, release events are simulated internally using
##'   [sim_release_events()].
##' @param n_release_events Number of release events to simulate if
##'   \code{release_events} is not supplied.
##' @param trange_rel Optional time range within which releases occur.
##' @param xrange_rel Optional x-range within which release locations are drawn.
##' @param yrange_rel Optional y-range within which release locations are drawn.
##' @param trange_rec Optional time range within which recapture or final
##'   observation times are drawn.
##' @param use_dtags Logical; if \code{TRUE}, data-storage tags are simulated.
##' @param use_ctags Logical; if \code{TRUE}, conventional mark-recapture tags
##'   are simulated.
##' @param use_stags Logical; if \code{TRUE}, mark-resight tags are simulated.
##' @param n_dtags Number of data-storage tags to simulate.
##' @param n_stags Number of mark-resight tags to simulate.
##' @param n_ctags Number of conventional mark-recapture tags to simulate.
##' @param n_candidates Integer; number of candidate positions to give the final
##'   recapture of each simulated mark-recapture tag (default `1`, an exactly
##'   known recapture). See [sim_tags()].
##' @param candidate_sd Numeric; spread of the simulated candidate positions
##'   around the true recapture. See [sim_tags()].
##' @param n_resightings Integer vector giving the minimum and maximum number of
##'   resightings for mark-resight tags.
##' @param effort Experimental (requires `options(admove.experimental = TRUE)`); leave at
##'   `NULL`.
##' @param release Where release events are placed: \code{"uniform"}
##'   (default). \code{"effort"} is experimental.
##' @param prop_remote,popup_duration Used with the experimental effort module
##'   only.
##' @param sim_engine Simulation engine: \code{"kf"} for continuous-space
##'   simulation and \code{"ctmc"} for CTMC-based grid simulation. The numbers
##'   \code{1} and \code{2} are accepted as aliases.
##' @param n_reject Maximum number of attempts to redraw a movement step that
##'   leaves the valid grid cells. \code{0} turns rejection off. A step that is
##'   still invalid after all attempts is not taken. See [sim_tags()].
##' @param target_dif_frac Target diffusion strength as a fraction of the
##'   characteristic spatial scale squared per unit time, used by
##'   [default_sim_par()].
##' @param target_tax_frac Target taxis strength as a fraction of the
##'   characteristic spatial scale per unit time, used by [default_sim_par()].
##' @param target_sdO_frac Target observation error as a fraction of the
##'   characteristic spatial scale, used by [default_sim_par()].
##' @param plot Logical; if \code{TRUE}, a summary plot of the simulated data is
##'   produced.
##' @param verbose Logical; if \code{TRUE}, informative messages are printed.
##'
##' @details
##' The function provides a convenient way to generate a complete simulation
##' setup for \code{admove}. Depending on the supplied inputs, it can reuse an
##' existing grid, covariates, or fitted model, or simulate these components
##' from scratch.
##'
##' Inputs are merged from the outside in: what is given explicitly is used
##' first, anything still missing is taken from \code{dat}, then from
##' \code{fit}, and whatever remains is simulated or defaulted. Replacing a
##' component of a fitted model therefore works as expected: the data object of
##' the model is rebuilt around the new grid, covariates, knots or time range,
##' and its estimated parameters and configuration are only carried over while
##' they still describe the covariate and seasonal structure of the simulated
##' data.
##'
##' Covariates are simulated with [sim_cov()] if needed. Tag release events are
##' either provided directly or generated with [sim_release_events()]. Tag data
##' for the requested tag types are then simulated using [sim_tags()]. Finally,
##' the simulated tags and covariates are combined into an \code{admove_data}
##' object suitable for model fitting.
##'
##' The returned object also includes default configuration, parameter, and map
##' objects for downstream fitting with [admove()].
##'
##' @return
##' An object of class \code{"admove_sim"} containing the simulated grid,
##' covariates, simulated tags, simulation parameters, \code{admove_data}
##' object, and default fitting components.
##'
##' @examples
##' sim <- sim_data()
##'
##' @export
sim_data <- function(x = NULL,
                     fields = NULL,
                     par = NULL,
                     dat = NULL,
                     conf = NULL,
                     fit = NULL,
                     grid = NULL,
                     ## time
                     trange = NULL,
                     dt = NULL,
                     ## cov
                     simulate_cov = FALSE,
                     simple = FALSE,
                     nt = NULL,
                     rho_t = 0.85, sd = 2, nu = 2,
                     rho_s = NULL, delta = 0.1,
                     zrange = c(20, 28),
                     matern = TRUE,
                     sim_buffer = TRUE,
                     knots_tax = NULL,
                     knots_dif = NULL,
                     n_knots_tax = NULL,
                     n_knots_dif = NULL,
                     seasonal_fields = NULL,
                     ## release events
                     release_events = NULL,
                     n_release_events = 10,
                     trange_rel = NULL,
                     xrange_rel = NULL,
                     yrange_rel = NULL,
                     ## tags
                     trange_rec = NULL,
                     use_dtags = TRUE,
                     use_ctags = TRUE,
                     use_stags = FALSE,
                     n_dtags = 10,
                     n_stags = 0,
                     n_ctags = 100,
                     n_resightings = c(1,5),
                     n_candidates = 1,
                     candidate_sd = NULL,
                     ## effort module
                     effort = NULL,
                     release = c("uniform", "effort"),
                     prop_remote = 0,
                     popup_duration = NULL,
                     ## other
                     sim_engine = "kf",
                     n_reject = 100,
                     target_dif_frac = 1/300,
                     target_tax_frac = 1/10,
                     target_sdO_frac = 1/30,
                     plot = FALSE,
                     verbose = TRUE) {

  sim_engine <- .get_engine_integer(.get_engine_name(sim_engine, "sim_engine"))

  release <- match.arg(release)
  if (!is.null(effort) || release == "effort") .check_experimental()

  ## effort fields of a supplied data object or model are reused
  if (is.null(effort)) {
    src <- if (!is.null(dat)) dat else if (!is.null(fit)) fit$dat else if (
      inherits(x, "admove_data")) x else if (
        inherits(x, "admove") || inherits(x, "admove_sim")) x$dat else NULL
    if (!is.null(src)) effort <- src$effort
  }

  ## 'fields' (or fields given as 'x') replace all fields of 'dat' / 'fit': the
  ## scalar fields go on as 'cov', the flow fields as 'flow'
  if (!is.null(x) && is.null(fields) && .is_fields(x)) {
    fields <- x
    x <- NULL
  }
  fields_given <- !is.null(fields)
  fl <- .split_fields(fields)
  ## climatology flags of the supplied model, inherited by field name
  src <- .sim_src_dat(x, dat, fit)
  sea_src <- .sim_sea_src(src)
  ## setup_data() below gets the fields reordered (scalar, then vector), so an
  ## unnamed seasonal_fields is named by the order the user gave them in
  seasonal_fields <- .sim_name_seasonal(seasonal_fields, fl, src, fields_given)

  ## 'x' takes any admove object and is routed to the argument it belongs to;
  ## an argument given explicitly always wins, so that single pieces of a
  ## fitted model can be replaced, e.g. sim_data(fit, grid = new_grid)
  inp <- .resolve_sim_inputs(x, grid, fl$cov, par, dat, conf, fit,
                             trange, knots_tax, knots_dif,
                             n_knots_tax, n_knots_dif)
  grid <- inp$grid
  cov <- inp$cov
  par <- inp$par
  dat <- inp$dat
  conf <- inp$conf
  fit <- inp$fit
  trange <- inp$trange
  knots_tax <- inp$knots_tax
  knots_dif <- inp$knots_dif
  par_in <- inp$par_in
  conf_in <- inp$conf_in
  knots_tax_in <- inp$knots_tax_in
  knots_dif_in <- inp$knots_dif_in

  ## Vector fields of a supplied model are kept unless 'fields' replaces them.
  ## Other fields invalidate the data object (rebuilt below from the effective
  ## pieces, with its knots when the scalar fields are kept).
  adv <- if (fields_given) fl$flow else if (!is.null(dat)) dat$flow
  if (fields_given && !is.null(dat)) {
    if (is.null(fl$cov)) {
      ## no scalar fields given: they are simulated below
      cov <- NULL
      dat <- NULL
    } else if (!isTRUE(all.equal(adv, dat$flow))) {
      knots_tax <- dat$knots_tax
      knots_dif <- dat$knots_dif
      dat <- NULL
    }
  }
  if (fields_given && is.null(fl$cov)) cov <- NULL

  ## time
  if (is.null(trange)) trange <- c(0,1)
  if (is.null(trange_rel)) {
    trange_rel <- trange[1] + c(0, ifelse(trange[2] > 0.1, 0.1, 0))
  }
  if (is.null(trange_rec)) {
    trange_rec <- trange[2] - c(ifelse(trange[1] < (trange[2] - 0.1), 0.1, 0), 0)
  }

  ## space: without a grid, it follows from the fields
  if (is.null(grid) && !is.null(cov)) grid <- .make_cov_list(cov)
  if (is.null(grid) && !is.null(adv)) grid <- adv[[1]]$u
  grid <- create_grid(grid)
  if (is.null(xrange_rel)) {
    xrange_rel <- grid$xrange + c(1,-1) * grid$cellsize[1]
  }

  if (is.null(yrange_rel)) {
    yrange_rel <- grid$yrange + c(1,-1) * grid$cellsize[2]
  }

  ## covariates
  cov <- .make_cov_list(cov)
  if (!is.null(cov) && is.null(nt)) nt <- dim(cov[[1]])[3]
  if (is.null(nt)) nt <- 1
  ncov_in <- length(cov)
  if ((is.null(cov) && is.null(adv)) || simulate_cov) {

    if (verbose && !is.null(dat) && is.null(par_in) && !is.null(par)) {
      message("Covariate fields are re-simulated, so the parameters of the supplied model do not apply and are replaced by default simulation parameters. Use 'par' to control them, or 'simulate_cov = FALSE' to keep the original fields.")
    }

    ## one field per covariate, so that re-simulating keeps the covariate
    ## structure of the data or model that was supplied. The time reference
    ## is that of the vector fields, or setup_data() finds them mismatched.
    tref_sim <- if (!is.null(adv)) tref(adv[[1]]$u) else
      list(origin = as.Date("2025-01-01"), units = "year")
    cov_names <- names(cov)
    cov <- lapply(seq_len(max(1L, ncov_in)), function(i) {
      sim_cov(grid, nt = nt,
              simple = simple,
              rho_t = rho_t, sd = sd, nu = nu,
              rho_s = rho_s, delta = delta,
              zrange = zrange,
              matern = matern,
              sim_buffer = sim_buffer,
              verbose = FALSE,
              tref = tref_sim)
    })
    if (length(cov_names) == length(cov)) names(cov) <- cov_names
    cov <- .make_cov_list(cov)
    ## simulated fields are no climatology, whatever the supplied model said
    if (!is.null(sea_src)) sea_src <- sea_src[!names(sea_src) %in% cov_names]

    ## the fields the tags are simulated from have changed, so a data object
    ## inherited from 'fit' or 'dat' no longer applies: rebuild it below and
    ## drop the knots, parameters and configuration that came with it, or the
    ## tags would be simulated from other fields than the ones returned
    dat <- NULL
    knots_tax <- knots_tax_in
    knots_dif <- knots_dif_in
    par <- par_in

  }

  if (is.null(dat) || (!is.null(effort) && is.null(dat$effort))) {

    dat <- setup_data(fields = .join_fields(cov, adv),
                      grid = grid,
                      seasonal_fields = .sim_seasonal(seasonal_fields, cov,
                                                      adv, sea_src),
                      effort = effort,
                      knots_tax = knots_tax,
                      knots_dif = knots_dif,
                      n_knots_tax = .n_knots_or_default(n_knots_tax, 3),
                      n_knots_dif = .n_knots_or_default(n_knots_dif, 1),
                      trange = trange,
                      verbose = FALSE)

  }
  ## setup_data() drops cells where a covariate is missing: the tags must be
  ## simulated on that grid, and passing the original one to sim_tags() would
  ## make it rebuild the data object
  grid <- dat$grid

  ## a configuration and a parameter list taken from a fitted model describe
  ## the covariate and seasonal structure they belong to, so they are dropped
  ## when the simulated data no longer has that structure
  if (!is.null(conf) && is.null(conf_in) && !.conf_fits_dat(conf, dat)) {
    if (verbose) {
      message("The configuration of the supplied model does not match the ",
              "fields of the simulated data (",
              paste(c(names(dat$cov), names(dat$flow)), collapse = ", "),
              ") and is replaced by default settings. Use 'conf' to control it.")
    }
    conf <- NULL
  }

  if (is.null(conf)) conf <- default_conf(dat, verbose = FALSE)

  if (!is.null(par) && is.null(par_in) && !.par_fits_dat(par, dat, conf)) {
    if (verbose) {
      message("The parameters of the supplied model do not match the covariate structure of the simulated data and are replaced by default simulation parameters. Use 'par' to control them.")
    }
    par <- NULL
  }

  ## par
  par <- default_sim_par(par, dat,
                         conf = conf,
                         target_dif_frac = target_dif_frac,
                         target_tax_frac =  target_tax_frac,
                         target_sdO_frac = target_sdO_frac)
  conf <- .sim_drift_conf(conf, par)


  ## release events
  if (is.null(release_events)) {

    release_events <- sim_release_events(grid = grid,
                                         trange_rel = trange_rel,
                                         xrange_rel = xrange_rel,
                                         yrange_rel = yrange_rel,
                                         n_release_events = n_release_events,
                                         release = release,
                                         effort = if (!is.null(dat$effort)) dat else NULL)

  }


  if(use_ctags && n_ctags > 0){

    ctags_list <- sim_tags("c",
                           grid = grid,
                           par = par,
                           dat = dat,
                           conf = conf,
                           n_tags = n_ctags,
                           n_candidates = n_candidates,
                           candidate_sd = candidate_sd,
                           popup_duration = popup_duration,
                           trange = trange,
                           trange_rel = trange_rel,
                           trange_rec = trange_rec,
                           xrange_rel = xrange_rel,
                           yrange_rel = yrange_rel,
                           release_events = release_events,
                           dt_tags = dt,
                           n_reject = n_reject,
                           sim_engine = sim_engine,
                           target_dif_frac = target_dif_frac,
                           target_tax_frac = target_tax_frac,
                           target_sdO_frac = target_sdO_frac,
                           sref = sref(grid),
                           tref = .sim_fields_tref(cov, adv),
                           verbose = verbose
                           )
    ctags <- ctags_list$tags

  } else {

    ctags <- NULL

  }


  if (use_dtags && n_dtags) {

    dtags_list <- sim_tags("d",
                           grid = grid,
                           par = par,
                           dat = dat,
                           conf = conf,
                           n_tags = n_dtags,
                           prop_remote = prop_remote,
                           popup_duration = popup_duration,
                           trange = trange,
                           trange_rel = trange_rel,
                           trange_rec = trange_rec,
                           xrange_rel = xrange_rel,
                           yrange_rel = yrange_rel,
                           release_events = release_events,
                           dt_tags = dt,
                           n_reject = n_reject,
                           sim_engine = sim_engine,
                           target_dif_frac = target_dif_frac,
                           target_tax_frac = target_tax_frac,
                           target_sdO_frac = target_sdO_frac,
                           sref = sref(grid),
                           tref = .sim_fields_tref(cov, adv),
                           verbose = verbose
                           )
    dtags <- dtags_list$tags

  } else {

    dtags <- NULL

  }

  if (use_stags && n_stags) {

    stags_list <- sim_tags("s",
                           grid = grid,
                           par = par,
                           dat = dat,
                           conf = conf,
                           n_tags = n_stags,
                           popup_duration = popup_duration,
                           trange = trange,
                           trange_rel = trange_rel,
                           trange_rec = trange_rec,
                           xrange_rel = xrange_rel,
                           yrange_rel = yrange_rel,
                           release_events = release_events,
                           n_resightings = n_resightings,
                           dt_tags = dt,
                           n_reject = n_reject,
                           sim_engine = sim_engine,
                           target_dif_frac = target_dif_frac,
                           target_tax_frac = target_tax_frac,
                           target_sdO_frac = target_sdO_frac,
                           sref = sref(grid),
                           tref = .sim_fields_tref(cov, adv),
                           verbose = verbose
                           )
    stags <- stags_list$tags

  } else {

    stags <- NULL

  }

  ## combine tags. combine_tags() keeps the admove_tags class, which
  ## as.data.frame() would strip
  tags <- combine_tags(dtags, stags, ctags)
  sref(tags) <- sref(grid)
  tref(tags) <- .sim_fields_tref(cov, dat$flow)

  ## the knots the tags were simulated with, which the parameters are sized for
  dat <- setup_data(fields = .join_fields(cov, dat$flow),
                    grid = grid,
                    tags = tags,
                    seasonal_fields = .sim_seasonal(NULL, cov, dat$flow,
                                                    .sim_sea_src(dat)),
                    effort = dat$effort,
                    knots_tax = dat$knots_tax,
                    knots_dif = dat$knots_dif,
                    trange = trange,
                    verbose = verbose)

  res <- list()
  res$grid <- grid
  res$cov <- cov
  res$par_true <- par
  res$tags <- tags
  res$dat <- dat
  if (!is.null(dat$effort)) {
    res$effort <- dat$effort
    res$fates <- rbind(if (!is.null(ctags)) ctags_list$fates,
                       if (!is.null(dtags)) dtags_list$fates,
                       if (!is.null(stags)) stags_list$fates)
  }

  ## keep the configuration that generated the data, but reconcile the tag
  ## type switches with what was actually simulated
  res$conf <- conf
  res$conf$use_ctags <- !is.null(ctags)
  res$conf$use_dtags <- !is.null(dtags)
  res$conf$use_stags <- !is.null(stags)
  ## the simulator adds observation error to archival tag positions; estimate
  ## it by default, otherwise the fit has to explain that noise as movement and
  ## overestimates diffusion
  res$conf <- .sim_obs_var_conf(res$conf, conf_in, if (!is.null(dtags)) "d")
  res$conf <- check_conf(res$conf, dat, verbose = FALSE)
  res$par <- default_par(dat, res$conf, verbose = FALSE)
  ## copy kappa as it is fixed
  res$par$logKappa <- res$par_true$logKappa
  ## the tag rates are assumed known when fitting
  if (!is.null(dat$effort)) res$par <- .copy_tag_rates(res$par, res$par_true)
  res$map <- default_map(dat, res$conf, res$par)

  res <- .add_class(res, "admove_sim")

  if (plot) plot(res)

  return(res)
}


##' Simulate release events
##'
##' @description
##' Simulates release locations and release times for tagging experiments on an
##' \code{admove_grid}.
##'
##' @param grid A grid object of class \code{"admove_grid"}, as returned by
##'   [create_grid()].
##' @param trange_rel Optional numeric vector of length 2 giving the time range
##'   within which release times are generated. If \code{NULL}, the default is
##'   \code{c(0, 1)}.
##' @param xrange_rel Optional numeric vector of length 2 giving the x-range
##'   within which release locations are generated. If \code{NULL}, the full
##'   x-range of \code{grid} is used.
##' @param yrange_rel Optional numeric vector of length 2 giving the y-range
##'   within which release locations are generated. If \code{NULL}, the full
##'   y-range of \code{grid} is used.
##' @param n_release_events Number of release events to simulate.
##' @param release Where releases are placed: `"uniform"` (default).
##'   `"effort"` is experimental.
##' @param effort Experimental (requires `options(admove.experimental = TRUE)`); leave at
##'   `NULL`.
##'
##' @details
##' Release positions are drawn uniformly from the parts of the valid (non-
##' \code{NA}) grid cells that lie within \code{xrange_rel} and
##' \code{yrange_rel}, and release times are drawn uniformly from
##' \code{trange_rel}.
##'
##' @return
##' A numeric matrix with columns \code{x0}, \code{y0}, and \code{t0}, giving
##' the simulated release positions and release times.
##'
##' @examples
##' rel_events <- sim_release_events(create_grid())
##'
##' @export
sim_release_events <- function(grid,
                               trange_rel = NULL,
                               xrange_rel = NULL,
                               yrange_rel = NULL,
                               n_release_events = 10,
                               release = c("uniform", "effort"),
                               effort = NULL) {

  release <- match.arg(release)
  if (release == "effort") .check_experimental()
  if (release == "effort" && (is.null(effort) || is.null(effort$effort))) {
    stop("release = \"effort\" needs a data object with effort fields ('effort').",
         call. = FALSE)
  }

  if (is.null(n_release_events) || is.na(n_release_events[1])) stop("Please provide a valid number of release events (n_release_events)!")
  n_release_events <- floor(n_release_events[1])

  .check_class(grid, "admove_grid")

  if (is.null(trange_rel)) {
    trange_rel <- c(0,1)
  }
  trange_rel <- sort(trange_rel)

  if (length(trange_rel) == 1) trange_rel <- rep(trange_rel, 2)

  if (is.null(xrange_rel)) {
    xrange_rel <- grid$xrange
  }
  xrange_rel <- sort(xrange_rel)

  if (length(xrange_rel) == 1) xrange_rel <- rep(xrange_rel, 2)

  if (is.null(yrange_rel)) {
    yrange_rel <- grid$yrange
  }
  yrange_rel <- sort(yrange_rel)

  if (length(yrange_rel) == 1) yrange_rel <- rep(yrange_rel, 2)

  release_events <- matrix(NA, n_release_events, 3)
  for (i in 1:n_release_events) {
    t0 <- runif(1, trange_rel[1], trange_rel[2])
    xy0 <- .sample_valid_location(grid, xrange_rel, yrange_rel)
    if (release == "effort") {
      ## cell in proportion to the total effort at the release time
      w <- rep(0, nrow(grid$xygrid))
      for (e in seq_along(effort$effort)) {
        w <- w + .effort_at_points(effort, grid$xygrid[, 1], grid$xygrid[, 2],
                                   rep(t0, nrow(grid$xygrid)), e, engine = 1)
      }
      inside <- grid$xygrid[, 1] >= xrange_rel[1] & grid$xygrid[, 1] <= xrange_rel[2] &
        grid$xygrid[, 2] >= yrange_rel[1] & grid$xygrid[, 2] <= yrange_rel[2]
      w[!inside | !is.finite(w)] <- 0
      if (sum(w) > 0) {
        ic <- sample.int(length(w), 1, prob = w)
        xy0[1] <- grid$xygrid[ic, 1] + stats::runif(1, -0.5, 0.5) * grid$cellsize[1]
        xy0[2] <- grid$xygrid[ic, 2] + stats::runif(1, -0.5, 0.5) * grid$cellsize[2]
      }
    }
    release_events[i,] <- c(xy0, t0)
  }
  colnames(release_events) <- c("x0","y0","t0")

  return(release_events)
}

## Draw a location uniformly from the parts of the valid grid cells that lie
## within xrange and yrange
.sample_valid_location <- function(grid, xrange, yrange) {
  ind <- which(!is.na(grid$celltable), arr.ind = TRUE)
  xlo <- pmax(grid$xgr[ind[,1]], xrange[1])
  xhi <- pmin(grid$xgr[ind[,1] + 1], xrange[2])
  ylo <- pmax(grid$ygr[ind[,2]], yrange[1])
  yhi <- pmin(grid$ygr[ind[,2] + 1], yrange[2])
  keep <- xhi >= xlo & yhi >= ylo
  if (!any(keep)) {
    stop("No valid grid cell within 'xrange_rel' and 'yrange_rel'!")
  }
  w <- ((xhi - xlo) * (yhi - ylo))[keep]
  ## degenerate ranges (a single x or y value) have zero area
  if (all(w == 0)) w[] <- 1
  k <- which(keep)[sample.int(length(w), 1, prob = w)]
  c(runif(1, xlo[k], xhi[k]), runif(1, ylo[k], yhi[k]))
}


##' Simulate covariate fields
##'
##' @description
##' Simulates one or more spatial covariate fields on an \code{admove_grid},
##' optionally with temporal autocorrelation.
##'
##' @param grid Optional spatial grid. If not already an \code{admove_grid},
##'   it is converted using [create_grid()].
##' @param nt Number of covariate fields (time steps) to simulate.
##' @param simple Logical; if \code{TRUE}, a simple deterministic spatial field
##'   is simulated instead of a random field.
##' @param rho_t Temporal autocorrelation coefficient between successive
##'   covariate fields.
##' @param sd Standard deviation used in the simulation of the spatial random
##'   field.
##' @param nu Smoothness parameter of the Matérn covariance structure.
##' @param rho_s Spatial range parameter of the Matérn covariance structure, in
##'   the units of the grid axes. If \code{NULL}, 8 times the mean cell size.
##' @param delta Small positive value added to the precision matrix diagonal to
##'   improve numerical stability.
##' @param zrange Numeric vector of length 2 giving the target range to which the
##'   simulated fields are rescaled.
##' @param trange Optional numeric vector of length 2 giving the time range
##'   covered by the simulated covariate series. If \code{NULL}, the range
##'   \code{c(0, nt - 1)} is used.
##' @param matern Logical; if \code{TRUE}, a Matérn-based covariance structure is
##'   used. Otherwise, a simpler neighbour-based precision matrix is used.
##' @param sim_buffer Logical; if \code{TRUE}, the grid is extended by a
##'   one-cell buffer before simulation.
##' @param tref Optional temporal reference attached to the returned covariate
##'   object.
##' @param verbose Logical; if \code{TRUE}, informative messages may be printed.
##'
##' @details
##' The first covariate field is simulated independently. If \code{nt > 1},
##' subsequent fields are generated using an AR(1)-type temporal dependence
##' structure with coefficient \code{rho_t}. All fields are then rescaled to the
##' interval given by \code{zrange}.
##'
##' The returned object is processed with [prep_cov()] and includes spatial and
##' temporal metadata.
##'
##' @return
##' An \code{admove_cov} object containing the simulated covariate fields. The
##' settings used for the simulation, including the effective \code{rho_s}, are
##' stored in \code{attr(cov, "sim")}.
##'
##' @examples
##' cov <- sim_cov()
##' attr(cov, "sim")$rho_s
##'
##' @export
sim_cov <- function(grid = NULL,
                    nt = 1,
                    simple = FALSE,
                    rho_t = 0.85,
                    sd = 2,
                    nu = 2,
                    rho_s = NULL, ## 0.8,
                    delta = 0.1,
                    zrange = c(20,28),
                    trange = NULL,
                    matern = TRUE,
                    sim_buffer = FALSE,
                    tref = NULL,
                    verbose = TRUE) {

  grid <- create_grid(grid)

  if (sim_buffer) {
    grid <- add_buffer(grid)
  }

  if (is.null(rho_s)) {
    rho_s <- mean(grid$cellsize) / 0.125
    if (verbose && matern && !simple) {
      message("Spatial range 'rho_s' set to ", signif(rho_s, 4),
              " (8 x mean cell size).")
    }
  }

  cov0 <- cov <- vector("list", nt)
  cov0[[1]] <- .get_cov_one(grid, sd, nu, rho_s, delta, matern, simple)
  if (nt > 1) {
    for (i in 2:nt) {
      cov0[[i]] <- rho_t * cov0[[i-1]] + sqrt(1 - rho_t^2) *
        .get_cov_one(grid, sd, nu, rho_s, delta, matern, simple)
    }
  }

  ## Rescale
  xcen <- x_centers(grid)
  ycen <- y_centers(grid)
  for (i in 1:nt) {
    cov[[i]] <- .rescale_cov(cov0, zrange, i)
    rownames(cov[[i]]) <- xcen
    colnames(cov[[i]]) <- ycen
  }

  if(is.null(trange)) trange <- c(0, nt-1)
  ## full precision: slices start exactly at these times (see t2index())
  times <- as.character(seq(trange[1], trange[2], length.out = nt))

  tref <- create_tref(tref$origin, tref$units, tref$period)

  cov <- prep_cov(cov,
                  x_centers = xcen,
                  y_centers = ycen,
                  times = times,
                  sref = sref(grid),
                  tref = tref,
                  verbose = FALSE)

  attr(cov, "sim") <- list(rho_s = rho_s, rho_t = rho_t, sd = sd,
                           nu = nu, delta = delta, zrange = zrange,
                           matern = matern, simple = simple,
                           sim_buffer = sim_buffer)

  return(cov)
}


## Turn a simulated recapture into an ambiguous one.
##
## Keeps the true recapture and adds n - 1 decoys around it, then draws
## probabilities that sum to 1. The weights are random, so the true position is
## deliberately NOT always the most likely candidate -- otherwise a fit that
## simply took the highest-probability candidate would be indistinguishable
## from one that used the mixture. Decoy times are scattered around the true
## recapture, which is what a vessel's other sets look like.
.add_sim_candidates <- function(rec, n, sd = NULL, grid = NULL) {

  n <- max(1L, as.integer(n))
  if (n < 2L) return(rec)

  rel <- rec[1, , drop = FALSE]
  tru <- rec[2, , drop = FALSE]

  if (is.null(sd) || !is.finite(sd)) {
    ## default spread: a fraction of the displacement actually travelled
    sd <- max(1e-8, 0.5 * sqrt((tru$x - rel$x)^2 + (tru$y - rel$y)^2) / 3)
  }

  cand <- tru[rep(1L, n), , drop = FALSE]
  cand$x[-1] <- tru$x + stats::rnorm(n - 1L, 0, sd)
  cand$y[-1] <- tru$y + stats::rnorm(n - 1L, 0, sd)

  ## decoy times: scattered around the true recapture, but always strictly
  ## after the release so the event stays well ordered (see check_tags())
  span <- tru$t - rel$t
  cand$t[-1] <- pmin(pmax(tru$t + stats::runif(n - 1L, -0.25, 0.25) * span,
                          rel$t + 0.05 * span), tru$t + 0.25 * span)

  if (!is.null(grid)) {
    inside <- cand$x >= grid$xrange[1] & cand$x <= grid$xrange[2] &
      cand$y >= grid$yrange[1] & cand$y <= grid$yrange[2]
    inside[1] <- TRUE
    cand <- cand[inside, , drop = FALSE]
  }

  w <- stats::runif(nrow(cand), 0.2, 1)
  cand$prob <- w / sum(w)

  rel$prob <- 1
  rel$event <- 1L
  cand$event <- 2L

  out <- rbind(rel, cand)
  rownames(out) <- NULL
  out
}


##' Simulate tagging data
##'
##' @description
##' Simulates tagging data under the \code{admove} movement model for one of the
##' supported tag types: data-storage tags, mark-resight tags, or conventional
##' mark-recapture tags.
##'
##' @param n_candidates Integer; number of candidate positions to give the final
##'   recapture of each mark-recapture tag. The default `1` simulates an exactly
##'   known recapture. Values above 1 keep the true position and add decoys,
##'   producing `event` and `prob` columns (see [prep_tags()]).
##' @param candidate_sd Numeric; spread of the simulated decoy positions around
##'   the true recapture. Defaults to a fraction of the displacement travelled.
##' @param tag_type Character string specifying the tag type to simulate.
##'   Supported values are \code{"d"} or \code{"dtags"} for data-storage tags,
##'   \code{"s"} or \code{"stags"} for mark-resight tags, and \code{"c"} or
##'   \code{"ctags"} for conventional mark-recapture tags.
##' @param x Any admove object to simulate from. It is recognised by its class
##'   and used as the argument it describes: a fitted model (\code{admove}) or
##'   simulation (\code{admove_sim}) as \code{fit}, a data object
##'   (\code{admove_data}) as \code{dat}, fields (\code{admove_cov},
##'   \code{admove_cov_list}, \code{admove_flow}, or a list of them) as
##'   \code{fields}, and anything else as \code{grid}. Arguments given explicitly
##'   always take precedence, so single pieces of a fitted model can be
##'   replaced, for instance \code{sim_tags("c", fit, grid = new_grid)}. May be
##'   \code{NULL}, in which case the individual arguments are used.
##' @param grid Optional spatial grid used for simulation. If not already of
##'   class \code{"admove_grid"}, it is converted using [create_grid()]. If no
##'   grid is given, it is taken from \code{dat} or \code{fit}, or derived from
##'   the fields (covariates or flow fields).
##' @param fields Optional named list of fields as for [setup_data()]:
##'   covariates (scalar fields, [prep_cov()]) and flow fields (vector fields,
##'   [prep_flow()]), replacing all
##'   fields of \code{dat} or \code{fit}. If \code{NULL}, the fields of
##'   \code{dat} or \code{fit} are used. Their roles are those of
##'   \code{conf} (see [default_conf()]); the transport moves the tags only for
##'   the fields in \code{conf$transport} with a non-zero \code{par$gamma},
##'   or with a non-zero \code{par$drift_const}.
##' @param par Optional named list of simulation parameters, overriding the
##'   estimates of \code{fit}. Missing parameters are filled using
##'   [default_sim_par()].
##' @param dat Optional \code{admove_data} object, overriding the data of
##'   \code{fit}. If \code{NULL}, a default data object is constructed
##'   internally from the supplied inputs.
##' @param conf Optional configuration list controlling the movement model,
##'   overriding the configuration of \code{fit}. If \code{NULL},
##'   [default_conf()] is used.
##' @param fit Optional fitted \code{admove} model, or an \code{admove_sim}
##'   object, to simulate from. Its data object, estimated parameters and
##'   configuration are used unless \code{dat}, \code{par} or \code{conf} are
##'   given explicitly.
##' @param n_tags Number of tags to simulate.
##' @param n_resightings Integer vector giving the minimum and maximum number of
##'   resightings for mark-resight tags.
##' @param trange Numeric vector of length 2 giving the simulation time range.
##'   If \code{NULL}, it is derived from the covariate time dimension when
##'   possible, or defaults to \code{c(0, 1)}.
##' @param dt_tags Optional interval at which tag positions are recorded
##'   (archival and mark-resight positions; recapture times are rounded to
##'   it). If \code{NULL}, a default value of \code{0.1} is used. Movement in
##'   between is integrated on the time grid of the likelihood: the covariate
##'   slice boundaries are cut points and steps are at most the default
##'   Kalman filter step (see \code{min_dt} in [default_conf()]), with a Heun
##'   step for the drift; the CTMC uses one exact transition per segment.
##' @param trange_rel Optional time range within which release times are
##'   generated.
##' @param xrange_rel Optional x-range within which release positions are
##'   generated.
##' @param yrange_rel Optional y-range within which release positions are
##'   generated.
##' @param n_release_events Number of release events to simulate if
##'   \code{release_events} is not supplied.
##' @param release_events Optional data frame specifying release events. If
##'   \code{NULL}, release events are generated internally.
##' @param trange_rec Optional time range within which recapture or final
##'   observation times are generated.
##' @param knots_tax Optional knot locations for the taxis component.
##' @param knots_dif Optional knot locations for the diffusion component.
##' @param n_knots_tax,n_knots_dif Optional number of default knots per
##'   covariate for the taxis and diffusion components, placed at quantiles of
##'   the whole covariate field (the tags do not exist yet when the knots are
##'   set, so not at the tags as in [setup_data()]). Ignored if the corresponding
##'   knot matrix is supplied. If \code{NULL}, the knots of a supplied data
##'   object or model are kept, and otherwise the defaults of [setup_data()] (3
##'   and 1) are used.
##' @param seasonal_fields Optional logical: whether the fields repeat every
##'   seasonal period, as in [setup_data()]. Only used when the data object is
##'   built here; if \code{NULL}, the setting of a supplied data object or
##'   model is kept for the fields it has (by name), and otherwise
##'   \code{FALSE}.
##' @param funcs Optional named list of simulation functions. If \code{NULL},
##'   defaults are created with [default_sim_funcs()].
##' @param n_reject Maximum number of attempts to redraw the diffusion part of
##'   a movement step that leaves the valid grid cells (or reaches a location
##'   where taxis or transport is undefined). \code{0} turns rejection off. A
##'   step that is still invalid after all attempts is not taken, i.e. the tag
##'   stays at its current position for that time step. Only used for
##'   \code{sim_engine = "kf"}.
##' @param sim_engine Simulation engine: \code{"kf"} for continuous-space
##'   simulation and \code{"ctmc"} for CTMC-based grid simulation. The numbers
##'   \code{1} and \code{2} are accepted as aliases.
##' @param ctmc_method Matrix-exponential method used for CTMC simulation:
##'   \code{"expm"} for [Matrix::expm()], \code{"expav"} (default) for
##'   [RTMB::expAv()] with uniformization.
##' @param sref Optional spatial reference to attach to the simulated data.
##' @param tref Optional temporal reference to attach to the simulated data.
##' @param target_dif_frac Target diffusion strength as a fraction of the
##'   characteristic spatial scale squared per unit time, used by
##'   [default_sim_par()].
##' @param target_tax_frac Target taxis strength as a fraction of the
##'   characteristic spatial scale per unit time, used by [default_sim_par()].
##' @param target_sdO_frac Target observation error as a fraction of the
##'   characteristic spatial scale, used by [default_sim_par()].
##' @param add_obs_unc Add observation uncertainty to tag locations? By default
##'   (NULL), observation uncertainty is added to archival tags (tag_type =
##'   "d"), but not to other tags.
##' @param effort Experimental (requires `options(admove.experimental = TRUE)`); leave at
##'   `NULL`.
##' @param prop_remote,popup_duration,dt_obs Used with the experimental effort
##'   module only.
##' @param release Where release events are placed: `"uniform"` (default).
##'   `"effort"` is experimental.
##' @param plot Logical; if \code{TRUE}, the simulated tags are plotted.
##' @param plot_land Logical; if \code{TRUE}, land masses are added to the plot.
##' @param verbose Logical; if \code{TRUE}, informative messages are printed.
##'
##' @details
##' The function first sets up the spatial grid, time range, covariates, and
##' model configuration required for simulation. If no data object is supplied,
##' one is created internally from the provided inputs.
##'
##' Inputs are merged as in [sim_data()]: what is given explicitly is used
##' first, anything still missing is taken from \code{dat}, then from
##' \code{fit}. Replacing a component of a fitted model rebuilds its data
##' object around the new grid, covariates, knots or time range, and its
##' estimated parameters and configuration are only carried over while they
##' still describe the covariate and seasonal structure of the simulated data.
##'
##' Tag trajectories are then simulated from generated or user-supplied release
##' events. The full simulated trajectories are retained for data-storage tags.
##' For mark-resight tags, only the release and a subset of subsequent
##' observations are kept. For conventional mark-recapture tags, only the
##' release and final observation are retained.
##'
##' The returned object contains both the simulated tags and the associated
##' simulation setup, including the grid, covariates, simulation parameters, and
##' internally constructed \code{admove_data} object.
##'
##' @return
##' An object of class \code{"admove_sim"} containing the simulated tags, grid,
##' covariates, simulation parameters, data object, and default fitting
##' components.
##'
##' @examples
##' data(skjepo)
##' sim <- sim_tags("ctags", skjepo$grid)
##'
##' @export
sim_tags <- function(tag_type,
                     x = NULL,
                     fields = NULL,
                     par = NULL,
                     dat = NULL,
                     conf = NULL,
                     fit = NULL,
                     grid = NULL,
                     n_tags = 1,
                     n_resightings = c(1,5),
                     n_candidates = 1,
                     candidate_sd = NULL,
                     trange = NULL,
                     dt_tags = NULL,
                     trange_rel = NULL,
                     xrange_rel = NULL,
                     yrange_rel = NULL,
                     n_release_events = 1,
                     release_events = NULL,
                     trange_rec = NULL,
                     knots_tax = NULL,
                     knots_dif = NULL,
                     n_knots_tax = NULL,
                     n_knots_dif = NULL,
                     seasonal_fields = NULL,
                     funcs = NULL,
                     n_reject = 20,
                     sim_engine = "kf",
                     ctmc_method = "expav",
                     sref = NULL,
                     tref = NULL,
                     target_dif_frac = 1/500, ## 1/300
                     target_tax_frac = 1/10,
                     target_sdO_frac = 1/30,
                     add_obs_unc = NULL,
                     effort = NULL,
                     prop_remote = 0,
                     popup_duration = NULL,
                     dt_obs = NULL,
                     release = c("uniform", "effort"),
                     plot = FALSE,
                     plot_land = FALSE,
                     verbose = TRUE) {

  if (n_tags == 0) return(NULL)

  release <- match.arg(release)
  if (!is.null(effort) || release == "effort") .check_experimental()


  tag_type <- .get_tag_type(tag_type)
  if (is.na(tag_type)) {
    stop("Tag type not implemented, use tag_type = 'd', 's', or 'c' for data-storage, mark-resight, and mark-recapture tags, respectively.")
  }

  sim_engine <- .get_engine_integer(.get_engine_name(sim_engine, "sim_engine"))

  if (is.null(n_tags) || is.na(n_tags[1])) stop("Please provide a valid number of tags (n_tags)!")
  n_tags <- floor(n_tags[1])

  if (length(n_resightings) == 1) {
    n_resightings <- rep(n_resightings, 2)
  }

  ## 'fields' (or fields given as 'x') replace all fields of 'dat' / 'fit': the
  ## scalar fields go on as 'cov', the flow fields as 'flow'
  if (!is.null(x) && is.null(fields) && .is_fields(x)) {
    fields <- x
    x <- NULL
  }
  fields_given <- !is.null(fields)
  fl <- .split_fields(fields)

  ## A data object dropped by .resolve_sim_inputs() (its grid, fields or
  ## knots replaced) is rebuilt below from the pieces: its vector fields must
  ## come along unless 'fields' replaces them, or the tags are simulated
  ## without the drift conf$transport asks for.
  dat_src <- .sim_src_dat(x, dat, fit)
  adv <- if (fields_given) fl$flow else dat_src$flow
  sea_src <- .sim_sea_src(dat_src)
  seasonal_fields <- .sim_name_seasonal(seasonal_fields, fl, dat_src,
                                        fields_given)

  ## 'x' takes any admove object and is routed to the argument it belongs to;
  ## an argument given explicitly always wins, so that single pieces of a
  ## fitted model can be replaced, e.g. sim_tags("c", fit, grid = new_grid)
  inp <- .resolve_sim_inputs(x, grid, fl$cov, par, dat, conf, fit,
                             trange, knots_tax, knots_dif,
                             n_knots_tax, n_knots_dif)
  grid <- inp$grid
  cov <- inp$cov
  par <- inp$par
  dat <- inp$dat
  conf <- inp$conf
  trange <- inp$trange
  knots_tax <- inp$knots_tax
  knots_dif <- inp$knots_dif
  par_in <- inp$par_in
  conf_in <- inp$conf_in
  if (fields_given) {
    cov <- fl$cov
    if (!is.null(dat) &&
          (!isTRUE(all.equal(cov, dat$cov)) || !isTRUE(all.equal(adv, dat$flow)))) {
      dat <- NULL
    }
  }

  cov <- .make_cov_list(cov)

  ## Dimensions, from the scalar fields or else the vector fields
  tsrc <- if (!is.null(cov)) cov else if (!is.null(adv)) list(adv[[1]]$u)
  if (is.null(trange) && is.null(tsrc)) {
    trange <- c(0,1)
  }else if(is.null(trange) && !is.null(tsrc)){
    if (!is.null(attributes(tsrc[[1]])$dimnames[[3]])) {
      trange <- range(as.numeric(attributes(tsrc[[1]])$dimnames[[3]]))
      if (trange[1] == trange[2]) trange[2] <- trange[1] + 1
    }else{
      trange <- c(0, max(sapply(tsrc, function(x) dim(x)[3])))
      if(verbose) warning("Time range extracted from number of covariate fields.")
    }
  }

  if (is.null(trange_rel)) {
    trange_rel <- trange
  }
  if (length(trange_rel) == 1) trange_rel <- rep(trange_rel, 2)

  if (trange_rel[2] > trange[2]) stop("trange_rel[2] > trange[2]!")

  if (is.null(trange_rec)) {
    trange_rec <- trange
  }
  if (length(trange_rec) == 1) trange_rec <- rep(trange_rec, 2)

  ## without a grid, it follows from the fields
  if (is.null(grid) && !is.null(cov)) grid <- cov
  if (is.null(grid) && !is.null(adv)) grid <- adv[[1]]$u
  grid <- create_grid(grid)

  xrange <- grid$xrange
  yrange <- grid$yrange

  if (is.null(xrange_rel)) {
    xrange_rel <- xrange
  }
  if (length(xrange_rel) == 1) xrange_rel <- rep(xrange_rel, 2)

  if (is.null(yrange_rel)) {
    yrange_rel <- yrange
  }
  if (length(yrange_rel) == 1) yrange_rel <- rep(yrange_rel, 2)

  ## Checks
  trange_rel <- sort(trange_rel)
  trange_rec <- sort(trange_rec)
  xrange_rel <- sort(xrange_rel)
  yrange_rel <- sort(yrange_rel)

  if (is.null(sref)) {
    sref_target <- sref(grid)
  } else if (inherits(sref, "admove_sref")) {
    sref_target <- sref
  } else {
    sref_target <- create_sref(sref$crs,
                                 sref$units,
                                 sref$crs_scale)
  }

  if (is.null(tref)) {
    tref_target <- .sim_fields_tref(cov, adv)
  } else if (inherits(tref, "admove_tref")) {
    tref_target <- tref
  } else {
    tref_target <- create_tref(tref$origin,
                               tref$units,
                               tref$period)
  }

  ## Setup default data and conf
  if (is.null(effort) && !is.null(dat)) effort <- dat$effort
  if (is.null(dat)) {
    dat <- setup_data(fields = .join_fields(cov, adv),
                      grid = grid,
                      seasonal_fields = .sim_seasonal(seasonal_fields, cov,
                                                      adv, sea_src),
                      effort = effort,
                      knots_tax = knots_tax,
                      knots_dif = knots_dif,
                      n_knots_tax = .n_knots_or_default(n_knots_tax, 3),
                      n_knots_dif = .n_knots_or_default(n_knots_dif, 1),
                      trange = trange,
                      sref = sref_target,
                      tref = tref_target,
                      transform_sref = TRUE,
                      ## without an origin there is nothing to shift: the tags
                      ## are simulated in the time system of the fields
                      shift_tref = !is.null(tref_target) &&
                        !.is_na_scalar(tref_target$origin),
                      verbose = FALSE)
  }
  use_eff <- !is.null(dat$effort)


  ## a configuration and a parameter list taken from a fitted model describe
  ## the covariate and seasonal structure they belong to, so they are dropped
  ## when the simulated data no longer has that structure
  if (!is.null(conf) && is.null(conf_in) && !.conf_fits_dat(conf, dat)) {
    if (verbose) {
      message("The configuration of the supplied model does not match the ",
              "fields of the simulated data (",
              paste(c(names(dat$cov), names(dat$flow)), collapse = ", "),
              ") and is replaced by default settings. Use 'conf' to control it.")
    }
    conf <- NULL
  }

  if (is.null(conf)) {
    conf <- default_conf(dat, verbose = FALSE)
  }

  if (!is.null(par) && is.null(par_in) && !.par_fits_dat(par, dat, conf)) {
    if (verbose) {
      message("The parameters of the supplied model do not match the covariate structure of the simulated data and are replaced by default simulation parameters. Use 'par' to control them.")
    }
    par <- NULL
  }

  ## Parameters
  par <- default_sim_par(par, dat,
                         conf = conf,
                         target_dif_frac = target_dif_frac,
                         target_tax_frac =  target_tax_frac,
                         target_sdO_frac = target_sdO_frac)
  conf <- .sim_drift_conf(conf, par)
  par_units <- attr(par, "units")

  ## with effort, fates need a fine step: a tenth of the smallest time spacing
  ## of the covariate and effort fields (0.1 without such fields). dat$min_dt
  ## holds no default (it is resolved at fit time, R/step.R).
  sp_eff <- if (use_eff) .min_field_spacing(dat$cov, dat$effort) else NA_real_
  if (!is.finite(sp_eff) || sp_eff <= 0) sp_eff <- 0.1
  if (is.null(dt_tags)) {
    dt_tags <- if (use_eff) sp_eff / 10 else 0.1 ## diff(trange) / 10
  }
  if (use_eff && is.null(dt_obs)) dt_obs <- sp_eff

  ## fate process of the effort module
  hazard <- if (use_eff) .sim_hazard(dat, conf, par, cells = sim_engine == 2) else NULL

  ## Functions, and the drift components of the model (see .roles())
  funcs <- default_sim_funcs(dat, conf, par, funcs)
  use_drift <- c(taxis = .use_taxis(dat, conf),
                 transport = .use_transport(dat, conf))

  ## Integration grid of the tracks: the likelihood's (field slice boundaries
  ## as cut points, KF steps of at most the KF default min_dt); dt_tags only
  ## sets when positions are recorded
  dat_grid <- c(.resolve_seasons(dat, conf)$dat, conf)
  dat_grid$use_transport <- use_drift[["transport"]]
  dat_grid$roles <- .roles(dat, conf)
  sim_breaks <- .breaks_over(dat_grid, range(c(trange, trange_rel, trange_rec), na.rm = TRUE))
  dt_int <- as.numeric(.resolve_min_dt(dat, utils::modifyList(conf, list(engine = "kf"))))

  ## Release events
  if (is.null(release_events)) {
    release_events <- sim_release_events(grid = grid,
                                         trange_rel = trange_rel,
                                         xrange_rel = xrange_rel,
                                         yrange_rel = yrange_rel,
                                         n_release_events = n_release_events,
                                         release = release,
                                         effort = if (use_eff) dat else NULL)
  } else {
    n_release_events <- nrow(release_events)
  }

  nextTo <- get_neighbours(dat$grid)
  next_dist <- .next_dist(dat$grid)
  xcen <- x_centers(dat$grid)
  ycen <- y_centers(dat$grid)

  ## to keep release events unique
  id <- .get_random_id()

  res_list <- vector("list", n_tags)
  n_stuck <- 0
  fate_list <- vector("list", n_tags)
  ## CTMC transitions shared by all tags of this call
  ctmc_cache <- new.env(parent = emptyenv())
  if (n_tags < n_release_events) n_release_events <- n_tags
  n_by_rel_event <- ceiling(n_tags / n_release_events)
  count <- 1

  for (i in 1:n_release_events) {
    for (j in 1:n_by_rel_event) {
      x0 <- release_events[i,"x0"]
      y0 <- release_events[i,"y0"]
      t0 <- release_events[i,"t0"]

      if (use_eff) {

        ## the fate decides when the track ends
        remote <- (tag_type == "s") ||
          (tag_type == "d" && stats::runif(1) < prop_remote)
        t1 <- min(trange[2], t0 + conf$max_time_tagged)
        if (remote && tag_type == "d" && !is.null(popup_duration)) {
          t1 <- min(t1, t0 + popup_duration)
        }

        tmp <- .sim_one_tag(conf, funcs, par, x0, y0, t0, t1,
                            dt = dt_tags,
                            id = paste0(id,"-",count),
                            tag_type = tag_type,
                            xygrid = dat$grid$xygrid,
                            nextTo = nextTo,
                            next_dist = next_dist,
                            xgr = dat$grid$xgr,
                            ygr = dat$grid$ygr,
                            celltable = dat$grid$celltable,
                            xcen = xcen,
                            ycen = ycen,
                            sim_engine = sim_engine,
                            n_reject = n_reject,
                            ctmc_method = ctmc_method,
                            add_obs_unc = add_obs_unc,
                            hazard = hazard,
                            ctmc_cache = ctmc_cache,
                            dt_int = dt_int,
                            breaks = sim_breaks,
                            use = use_drift)
        n_stuck <- n_stuck + attr(tmp, "n_stuck")

        out <- .sim_effort_observations(tmp, tag_type, remote, dat$effort_types,
                                        dt_obs, n_resightings, n_candidates,
                                        candidate_sd, dat$grid)
        ## monitored by detection effort until t1 unless a capture ended it
        if (!is.null(out$detector)) {
          out$t_end <- if (any(out$end_cause %in% "capture")) NA_real_ else t1
        }
        fate <- attr(tmp, "fate")
        fate_list[[count]] <- data.frame(
          id = paste0(id,"-",count), tag_type = as.character(tag_type),
          retrieval = if (remote) "remote" else "capture",
          t0 = t0, cause = fate$cause, t = fate$t,
          effort_type = if (is.na(fate$effort_type)) NA_character_ else dat$effort_types[fate$effort_type],
          reported = fate$reported, stringsAsFactors = FALSE)
        res_list[[count]] <- out
        count <- count + 1
        next()
      }

      trec1 <- ifelse(trange_rec[1] < t0, t0+dt_tags, trange_rec[1])
      t1 <- round(runif(1, trec1,
                        ifelse(trange_rec[2]-dt_tags < trec1,
                               trec1, trange_rec[2]-dt_tags))/dt_tags) * dt_tags

      tmp <- .sim_one_tag(conf,
                         funcs,
                         par,
                         x0, y0, t0, t1,
                         dt = dt_tags,
                         id = paste0(id,"-",count),
                         tag_type = tag_type,
                         xygrid = dat$grid$xygrid,
                         nextTo = nextTo,
                         next_dist = next_dist,
                         xgr = dat$grid$xgr,
                         ygr = dat$grid$ygr,
                         celltable = dat$grid$celltable,
                         xcen = xcen,
                         ycen = ycen,
                         sim_engine = sim_engine,
                         n_reject = n_reject,
                         ctmc_method = ctmc_method,
                         add_obs_unc = add_obs_unc,
                         ctmc_cache = ctmc_cache,
                         dt_int = dt_int,
                         breaks = sim_breaks,
                         use = use_drift)
      n_stuck <- n_stuck + attr(tmp, "n_stuck")

      if (tag_type == "d") {
        res_list[[count]] <- tmp
      } else if (tag_type == "s") {
        if (nrow(tmp) == 1) next()
        ind <- try(sample(2:nrow(tmp),
                          round(runif(1, n_resightings[1], n_resightings[2]))),
                   silent = TRUE)
        if (inherits(ind, "try-error")) {
          ind <- sample(2:nrow(tmp), 1)
        }
        res_list[[count]] <- tmp[c(1,ind),]
      } else if (tag_type == "c") {
        if (nrow(tmp) == 1) next()
        rec <- tmp[c(1,nrow(tmp)),]
        if (n_candidates > 1) {
          rec <- .add_sim_candidates(rec, n_candidates, candidate_sd, dat$grid)
        }
        res_list[[count]] <- rec
      }
      count <- count + 1
    }
  }

  if (verbose && n_stuck > 0) {
    warning(n_stuck, " simulated movement step(s) left the valid grid cells ",
            "after ", n_reject, " rejection attempt(s) and were not taken. ",
            "Increase 'n_reject' or reduce 'dt_tags'.")
  }

  tags <- as.data.frame(do.call(rbind, res_list))
  if (nrow(tags) == 0) stop("No tags left after simulation (and subsampling). Run again, might just be a random failure or revise the settings of your simulation.")
  tags$tag_type <- tag_type

  tags <- .add_class(tags, "admove_tags")
  tags <- add_sref(tags, sref(dat))
  tags <- add_tref(tags, tref(dat), verbose = FALSE)

  res <- list()
  res$grid <- grid
  res$cov <- cov
  res$par_true <- par
  res$tags <- tags
  res$dat <- dat

  res$conf <- conf
  ## estimate the observation error that was added (see sim_data())
  noisy <- if (is.null(add_obs_unc)) tag_type == "d" else isTRUE(add_obs_unc)
  res$conf <- .sim_obs_var_conf(res$conf, conf_in, if (noisy) tag_type)
  res$par <- default_par(dat, res$conf, verbose = FALSE)
  res$map <- default_map(dat, res$conf, res$par)
  if (use_eff) {
    res$fates <- do.call(rbind, fate_list)
    res$par <- .copy_tag_rates(res$par, par)
  }

  res <- .add_class(res, "admove_sim")

  if (plot) plot(res$tags, plot_land = plot_land)

  return(res)
}



##' Plot a summary of simulated admove data
##'
##' @description
##' Produces a set of summary plots for an object of class \code{"admove_sim"}.
##' Depending on the contents of the simulation object, the plots may include
##' one covariate field and one habitat preference function per covariate,
##' taxis, diffusion, and the simulated tag tracks.
##'
##' @param x An object of class \code{"admove_sim"}, as returned by
##'   [sim_data()].
##' @param auto_layout Logical; if \code{TRUE}, the function automatically sets
##'   and restores graphical parameters.
##' @param plot_land Logical; if \code{TRUE}, land masses are added to spatial
##'   plots.
##' @param cor_taxis Optional scaling factor for taxis arrows.
##' @param cor_diffusion Optional scaling factor for diffusion arrows.
##' @param asp Positive numeric value giving the target aspect ratio
##'   (columns / rows) of the plot arrangement.
##' @param by_tag_type Logical; if \code{TRUE}, simulated tracks are plotted
##'   separately for each tag type. If \code{FALSE}, all tracks are shown in a
##'   single panel.
##' @param ... Additional arguments passed to lower-level plotting functions.
##'
##' @details
##' When \code{auto_layout = TRUE}, the function arranges multiple panels in a
##' suitable plotting layout. The exact set of panels depends on the simulation
##' object and whether simulated tag data are available.
##'
##' If simulated tags are present and \code{by_tag_type = TRUE}, a separate plot
##' is produced for each tag type.
##'
##' @return
##' Invisibly returns \code{NULL}. The function is called for its plotting side
##' effects.
##'
##' @name plot_sim
##' @export
plot_sim <- function(x,
                     auto_layout = TRUE,
                     plot_land = FALSE,
                     cor_taxis = NULL,
                     cor_diffusion = NULL,
                     asp = 2,
                     by_tag_type = TRUE,
                     ...) {


  .check_class(x, "admove_sim")

  ## one covariate field and one preference function per covariate
  ncov <- if (inherits(x$cov, "list")) length(x$cov) else 1L

  if(auto_layout){
    opar <- par(no.readonly = TRUE)
    on.exit(par(opar))
    ## taxis + diffusion, a field and a preference function per covariate, and
    ## the tag panels (one per tag type, or a single one)
    n_tag <- if (is.null(x$tags) || nrow(x$tags) == 0) {
      0L
    } else if (by_tag_type) {
      length(unique(x$tags$tag_type))
    } else {
      1L
    }
    n <- 2 + 2 * ncov + n_tag
    par(mfrow = n2mfrow(n, asp = asp),
        mar = c(4,4,1,1), oma = c(1,1,1,1))
  }

  i = 1
  for (k in seq_len(ncov)) {
    if(inherits(x$cov, "list")) {
      tmp <- x$cov[[k]][,,1, drop=FALSE]
    } else {
      tmp <- x$cov[,,1, drop=FALSE]
    }
    plot_cov(tmp, auto_layout = FALSE, main = "", plot_land = plot_land, ...)
    add_lab(LETTERS[i])
    i = i + 1
  }
  plot_pref_func(x, auto_layout = FALSE, main = "",
                 panel_lab = LETTERS[i:(i + ncov - 1)], ...)
  i = i + ncov
  ## plot_pref_grid(x, auto_layout = TRUE, main = "")
  plot_taxis(x, auto_layout = FALSE, main = "", cor = cor_taxis,
             plot_land = plot_land, ...)
  add_lab(LETTERS[i])
  i = i + 1
  plot_diffusion(x, auto_layout = FALSE, main = "", cor = cor_diffusion,
                 plot_land = plot_land, ...)
  add_lab(LETTERS[i])
  i = i + 1

  if (!is.null(x$tags)) {
    if (by_tag_type) {
      tag_types <- unique(x$tags$tag_type)
      n_tag_types <- length(tag_types)
      tags <- x$tags
      for (j in seq_len(n_tag_types)) {
        x$tags <- tags[tags$tag_type == tag_types[j],]
        plot_grid(x, auto_layout = FALSE, main = "",
                  plot_land = plot_land, labels = FALSE,
                  plot_grid = FALSE, plot_bg = FALSE)
        plot_tags(x, auto_layout = FALSE, add = TRUE, ...)
        add_lab(LETTERS[i])
        i = i + 1
      }
    } else {
        plot_grid(x, auto_layout = FALSE, main = "",
                  plot_land = plot_land, labels = FALSE,
                  plot_grid = FALSE, plot_bg = FALSE)
      plot_tags(x, auto_layout = FALSE, add = TRUE, ...)
      add_lab(LETTERS[i])
      i = i + 1
    }
  }

}


##' Default parameter values for simulation
##'
##' @description
##' Creates a named list of simulation parameter values for \code{admove}. The
##' defaults are chosen to give movement rates and observation error that are
##' scaled to the spatial and temporal extent of the supplied data, where
##' available.
##'
##' @param par An optional named list of parameter values used to overwrite the
##'   corresponding defaults.
##' @param dat An optional data object of class \code{"admove_data"} used to
##'   scale the default simulation parameters to the spatial domain, time range,
##'   and available covariates.
##' @param time_unit Optional time unit label attached to the returned parameter
##'   object when \code{dat} is not provided.
##' @param conf Optional configuration list. Only its seasonal settings are
##'   used, to size the third dimension of \code{alpha}, \code{beta} and
##'   \code{gamma} exactly as [default_par()] does. If \code{NULL} and
##'   \code{dat} is supplied, [default_conf()] is used.
##' @param alpha_template Numeric vector giving the template spline coefficients
##'   used to construct default taxis parameters.
##' @param target_tax_per_time Optional target taxis speed in distance units per
##'   time unit. If \code{NULL}, \code{target_tax_frac} is used instead.
##' @param target_tax_frac Target taxis speed as a fraction of the characteristic
##'   spatial scale per unit time. Used only if \code{target_tax_per_time} is
##'   \code{NULL}.
##' @param target_dif_per_time Optional target diffusion coefficient in distance
##'   squared per time unit. If \code{NULL}, \code{target_dif_frac} is used
##'   instead.
##' @param target_dif_frac Target diffusion coefficient as a fraction of the
##'   squared characteristic spatial scale per unit time. Used only if
##'   \code{target_dif_per_time} is \code{NULL}.
##' @param target_sdO_frac Target observation error as a fraction of the
##'   characteristic spatial scale.
##'
##' @details
##' If \code{dat} is provided, default values are scaled to the spatial extent
##' of the grid and the total time range of the data. If covariates are
##' available, the taxis spline coefficients are additionally scaled so that the
##' resulting taxis strength is approximately consistent with the requested
##' target movement rate.
##'
##' The returned parameter list includes defaults for taxis (\code{alpha}),
##' diffusion (\code{beta}), transport (\code{gamma}), taxis scaling
##' (\code{logKappa}), and observation error (\code{logSdO}). User-supplied
##' values in \code{par} overwrite the corresponding defaults. The transport
##' coefficients \code{gamma} default to 1: the tags drift with the flow
##' fields of \code{conf$transport} (passive drift); set them to 0 for fields
##' that should not move the tags.
##'
##' The spline coefficients are arrays of knots by covariates by seasons, with
##' the same dimensions as those returned by [default_par()] for the same data
##' and configuration. With several covariates the target taxis and diffusion
##' rates are split equally between them, because the habitat preference
##' functions sum the contributions of all covariates. The taxis template in
##' \code{alpha_template} is resampled when the data use a different number of
##' taxis knots. Supplied \code{alpha}, \code{beta} and \code{gamma} values
##' must match these dimensions.
##'
##' @return
##' A named list of simulation parameter values. The returned object also
##' carries a \code{"units"} attribute containing the distance and time units,
##' when available.
##'
##' @export
default_sim_par <- function(par = NULL,
                            dat = NULL,
                            time_unit = NULL,
                            conf = NULL,
                            alpha_template = c(0, 5, 4),  ## c(0, 4, 3),
                            target_tax_per_time = NULL,
                            target_tax_frac =  1/10,
                            target_dif_per_time = NULL,
                            target_dif_frac =  1/300,
                            target_sdO_frac = 1/30) {

  D_default <- 0.05
  alpha_default <- c(0,5,1)
  kappa_default <- 1

  if (!is.null(dat)) {
    Lx <- diff(dat$grid$xrange)
    Ly <- diff(dat$grid$yrange)
    dist_diff <- sqrt(Lx * Ly)
    time_diff <- diff(dat$trange)
    dist_unit <- units_space(dat)
    time_unit <- units_time(dat)
  } else {
    dist_diff <- 1
    time_diff <- 1
    dist_unit <- NULL
    time_unit <- NULL
  }

  ## Parameter dimensions, sized from the data as in default_par(): one column
  ## per covariate and one slice per season, so that the simulation parameters
  ## can be handed to the same preference functions as the estimated ones
  par_dims <- .sim_par_dims(dat, conf, length(alpha_template))
  n_tax <- if (!is.null(par_dims$alpha)) par_dims$alpha[1] else 0L
  ncov_tax <- if (!is.null(par_dims$alpha)) par_dims$alpha[2] else 0L
  ncov_dif <- par_dims$beta[2]
  ## the scalar fields of the taxis, in the order of the columns of alpha
  idx_tax <- if (!is.null(dat)) {
    .roles(dat, if (is.null(conf)) default_conf(dat, verbose = FALSE) else conf)$tax
  } else seq_len(ncov_tax)

  ## diffusion target (e.g. km^2 / day)
  if (is.null(target_dif_per_time)) {
    D_target <- target_dif_frac * dist_diff^2 / time_diff
  } else {
    D_target <- target_dif_per_time
  }

  if (is.null(D_target) || !is.numeric(D_target) || is.na(D_target[1])) {
    D_target <- D_default
  }

  ## scaling of dH/dx
  kappa_target <- 1 * dist_diff^2 / time_diff

  ## the habitat objects sum the contributions of all covariates, so each
  ## covariate carries an equal share of the target movement rates
  alpha <- if (!is.null(par_dims$alpha)) array(0, dim = par_dims$alpha)

  if (is.null(alpha)) {

    ## no taxis fields: no alpha

  } else if (!is.null(dat$cov)) {

    ## the template describes the shape of the preference function across the
    ## knots, so resample it whenever the data use a different number of knots
    template <- .resample_knot_values(alpha_template, n_tax)

    xyr <- .get_cov_xyrange(dat$cov)

    ## target taxis speed (distance / time)
    if (is.null(target_tax_per_time)) {
      tax_target <- target_tax_frac * dist_diff / time_diff
    } else {
      tax_target <- target_tax_per_time
    }
    tax_target <- tax_target / ncov_tax

    eps <- 1e-12

    for (i in seq_len(ncov_tax)) {

      k <- idx_tax[i]
      field <- dat$cov[[k]][,,1]
      if (nrow(field) < 3 || ncol(field) < 3) next()

      xr <- xyr$xr[k,]
      yr <- xyr$yr[k,]

      onedx <- (xr[2] - xr[1]) / (nrow(field) - 1)
      onedy <- (yr[2] - yr[1]) / (ncol(field) - 1)

      dx <- (field[3:nrow(field), ] - field[1:(nrow(field)-2), ]) / (2 * onedx)
      dy <- (field[, 3:ncol(field)] - field[, 1:(ncol(field)-2)]) / (2 * onedy)

      gradC_mag <- sqrt(dx[, 2:(ncol(field)-1)]^2 +
                          dy[2:(nrow(field)-1), ]^2)

      field_sub <- field[2:(nrow(field)-1), 2:(ncol(field)-1)]
      field_vec <- as.numeric(field_sub)

      ## derivative for template at scale 1
      dS1 <- .poly_fun(as.numeric(dat$knots_tax[,k]),
                      template,
                      deriv = TRUE)

      ## degenerate knots (.poly_fun returns NULL) leave this covariate flat
      if (is.null(dS1)) next()

      ## typical |grad(h)| magnitude for scale 1
      gh1 <- abs(dS1(field_vec)) * gradC_mag
      gh1 <- gh1[is.finite(gh1)]

      m <- if (length(gh1)) median(gh1) else 0
      if (!is.finite(m) || m < eps) next()

      ## solve for x so that kappa * typical(|grad(h)|) matches tax_target
      x_scale <- tax_target / (kappa_target * m)
      ## optional clamp to avoid crazy values
      x_scale <- max(min(x_scale, 1e4), -1e4)

      alpha[,i,] <- x_scale * template

    }

  } else {

    alpha[,1,] <- .resample_knot_values(alpha_default, n_tax)

  }

  sdO <- dist_diff * target_sdO_frac

  par_out <- list(alpha = alpha,                                ## dimensionless
                  beta = array(log(D_target) / ncov_dif,        ## distance^2 / time
                               dim = par_dims$beta),
                  gamma = if (!is.null(par_dims$gamma))         ## dimensionless
                            array(1, dim = par_dims$gamma),
                  drift_const = matrix(0, par_dims$drift_const[1],  ## distance / time
                                     par_dims$drift_const[2]),
                  logKappa = log(kappa_target),                 ## distance^2 / time
                  logSdO = matrix(log(sdO),2,3))                ## distance
  par_out <- par_out[!vapply(par_out, is.null, logical(1))]

  ## effort module: mortality, capture efficiency and tag rates (1 / time)
  if (!is.null(dat) && length(dat$effort) > 0) {
    par_out <- c(par_out, .default_effort_par(dat, conf))
  }

  if (!is.null(par)) {
    for (nm in names(par)) {
      if (!is.null(dat) && nm %in% c("alpha", "beta")) {
        dim_exp <- dim(par_out[[nm]])
        dim_new <- dim(par[[nm]])
        if (length(dim_new) != 3L || !all(dim_new == dim_exp)) {
          stop(sprintf(paste0("par$%s has dimension %s, but the data imply %s ",
                              "(knots x covariates x seasons). Please check ",
                              "'par', 'conf' and the covariates in 'dat'."),
                       nm,
                       paste(if (is.null(dim_new)) length(par[[nm]]) else dim_new,
                             collapse = " x "),
                       paste(dim_exp, collapse = " x ")),
               call. = FALSE)
        }
      }
      par_out[[nm]] <- par[[nm]]
    }
  }

  par <- par_out

  attr(par, "units") <- list(
    distance = dist_unit,
    time = time_unit
  )

  return(par)
}



##' Default simulation functions for admove
##'
##' @description
##' Constructs default function objects used for simulation in \code{admove},
##' including functions for taxis, diffusion, the spatial gradient of
##' diffusion, and the transport plus constant drift.
##'
##' @param dat An \code{admove_data} object, as produced by [setup_data()].
##' @param conf A configuration list, typically produced by [default_conf()].
##' @param par A parameter list, typically produced by [default_par()] or
##'   [default_sim_par()].
##' @param funcs An optional named list of user-supplied functions that
##'   overwrite the corresponding defaults. Allowed names are \code{"tax"},
##'   \code{"dif"}, \code{"ddif"}, and \code{"transport"} (the transport by
##'   the flow fields plus the constant drift, an \code{n x 2} matrix of
##'   velocities).
##'
##' @details
##' If covariate data are available in \code{dat}, the default functions are
##' constructed from the parameter values and interpolated covariate fields.
##' This allows taxis, diffusion, transport and constant drift to vary in space
##' and time.
##'
##' If no covariate data are available, simple default functions are returned:
##' diffusion is constant, and taxis, transport, constant drift and the
##' gradient of diffusion are set to zero.
##'
##' User-supplied functions in \code{funcs} replace the corresponding default
##' functions in the returned list.
##'
##' The default functions change in time only at the covariate slices, seasons
##' and flow field slices, which \code{key(t)} labels. The CTMC simulator
##' reuses its transition probabilities while the key stays the same. A user
##' function for \code{tax}, \code{dif} or \code{transport} drops the key, unless
##' \code{funcs} supplies its own.
##'
##' @return
##' A named list of simulation functions with elements \code{tax},
##' \code{dif}, \code{ddif}, \code{adv} and \code{key} (\code{NULL} without
##' a key).
##'
##' @export
default_sim_funcs <- function(dat, conf, par, funcs = NULL) {

  ## seasonal breakpoints follow from conf, exactly as when fitting
  res_sea <- .resolve_seasons(dat, conf)
  dat <- res_sea$dat
  conf <- res_sea$conf

  roles <- .roles(dat, conf)
  per <- .get_period(dat)
  use_adv <- .use_transport(dat, conf)

  if (!is.null(dat$cov)) {

    ## preference functions and habi objects over the fields of each role, as
    ## in the likelihood
    rh <- .role_habi(dat, roles, par$alpha, par$beta, par$gamma,
                     par$drift_const, per, conf$seasonal_spline,
                     conf$smooth_method, use_adv, conf$season_basis)
    habi_tax <- rh$habi$tax
    habi_dif <- rh$habi$dif
    liv <- rh$liv
    used <- rh$used

    dif_fun <- function(xy, t){
      habi_dif$val(xy, t)
    }

    ddif_fun <- function(xy, t){
      habi_dif$grad(xy, t)
    }

    tax_fun <- function(xy, t){
      habi_tax$grad(xy, t)
    }

    ## whether every scalar field in use is defined at a single position xy.
    ## Cheaper than an NA test on the taxis gradient (no spline, no RTMB
    ## dispatch); the simulator rejects steps to where it is FALSE (see
    ## .sim_one_tag()).
    cov_ok_fun <- function(xy, t) {
      for (p in seq_along(used)) {
        i <- used[p]
        it <- t2index(t, dat$time_cov[[i]], period = per,
                      seasonal = isTRUE(dat$seasonal_cov[i]))
        if (it > 0 && !is.finite(liv$liv[[p]][[it]](xy[1], xy[2]))) return(FALSE)
      }
      TRUE
    }

  } else {

    ## diffusion only if no cov info
    dif_fun <- function(xy, t){par$beta[1,1,1]}
    ddif_fun <- function(xy, t){c(0,0)}
    tax_fun <- function(xy, t) {c(0,0)}
    habi_tax <- NULL
    habi_dif <- list(slice = function(t) 0L)
    cov_ok_fun <- function(xy, t) TRUE

  }

  ## transport plus constant drift: an n x 2 matrix of velocities at the n
  ## positions in xy
  conf <- .transport_conf(conf, dat)
  if (use_adv) {
    adv <- .role_transport(dat, roles, par$gamma, par$drift_const, per)
    adv_fun <- adv$val
  } else {
    adv <- NULL
    adv_fun <- function(xy, t) matrix(0, nrow(as.matrix(xy)), 2)
  }

  ## the slice key of the likelihood's generator cache. It must cover every way
  ## the functions depend on t, or the CTMC simulator reuses a stale transition
  ## silently.
  key_fun <- function(t) {
    .ctmc_slice_key(list(tax = habi_tax, dif = habi_dif, transport = adv), t)
  }

  funcs_out <- list(tax = tax_fun,
                    dif = dif_fun,
                    ddif = ddif_fun,
                    transport = adv_fun,
                    key = key_fun,
                    cov_ok = cov_ok_fun)

  if (!is.null(funcs)) {
    if (any(vapply(funcs[intersect(names(funcs), c("tax", "dif", "transport"))],
                   is.function, logical(1)))) {
      funcs_out["key"] <- list(NULL)
    }
    for (nm in names(funcs)) {
      if (is.function(funcs[[nm]])) {
        funcs_out[[nm]] <- funcs[[nm]]
      }
    }
  }

  return(funcs_out)
}



## Internal functions --------------------------------------------------------------

##' Resample knot values
##'
##' @description
##' Resamples a vector of knot values onto a different number of knots, keeping
##' the shape of the described function. Used to adapt the default simulation
##' templates to the number of knots implied by the data.
##'
##' @param x Numeric vector of knot values.
##' @param n Number of knots required.
##'
##' @return
##' A numeric vector of length \code{n}. A single knot describes a constant
##' function, which cannot generate taxis, and therefore returns \code{0}.
##'
##' @keywords internal
.resample_knot_values <- function(x, n) {
  if (length(x) == n) return(x)
  if (n <= 1) return(0)
  approx(seq(0, 1, length.out = length(x)), x,
         xout = seq(0, 1, length.out = n))$y
}


##' Resolve the objects a simulation is built from
##'
##' @description
##' Routes the object given as \code{x} to the argument it describes, and fills
##' in whatever is still missing from a fitted model and its data object. This
##' is shared by [sim_data()] and [sim_tags()] so that both merge their inputs
##' by the same rules.
##'
##' @param x Any admove object, or \code{NULL}. See [.admove_slot()].
##' @param grid,cov,par,dat,conf,fit,trange,knots_tax,knots_dif,n_knots_tax,n_knots_dif
##'   The arguments of the calling function, as supplied by the user.
##'
##' @details
##' Arguments given explicitly always win: values are taken from \code{fit}
##' and \code{dat} only where the caller left them empty. A data object
##' describes its own grid, covariates, knots and time range, so it is dropped
##' (and rebuilt by the caller) as soon as one of those is replaced. The knots
##' hold one column of covariate values per covariate and therefore only
##' survive a change of the covariate fields if the user supplied them. A
##' number of knots (\code{n_knots_tax}, \code{n_knots_dif}) that differs from
##' the inherited knots replaces them in the same way, unless a knot matrix was
##' supplied, which always wins.
##'
##' @return
##' A named list with the resolved \code{grid}, \code{cov}, \code{par},
##' \code{dat}, \code{conf}, \code{fit}, \code{trange}, \code{knots_tax} and
##' \code{knots_dif}, plus the values the user supplied explicitly
##' (\code{par_in}, \code{conf_in}, \code{knots_tax_in},
##' \code{knots_dif_in}), which the caller needs when it re-simulates
##' covariate fields.
##'
##' @keywords internal
.resolve_sim_inputs <- function(x = NULL,
                                grid = NULL,
                                cov = NULL,
                                par = NULL,
                                dat = NULL,
                                conf = NULL,
                                fit = NULL,
                                trange = NULL,
                                knots_tax = NULL,
                                knots_dif = NULL,
                                n_knots_tax = NULL,
                                n_knots_dif = NULL) {

  ## 'x' takes any admove object and is routed to the argument it belongs to
  if (!is.null(x)) {
    slot <- .admove_slot(x)
    already <- switch(slot,
                      fit = !is.null(fit),
                      dat = !is.null(dat),
                      fields = !is.null(cov),
                      grid = !is.null(grid))
    if (already) {
      warning("'x' was recognised as '", slot, "', but '", slot,
              "' was also supplied. Ignoring 'x'.", call. = FALSE)
    } else if (slot == "fit") {
      fit <- x
    } else if (slot == "dat") {
      dat <- x
    } else if (slot == "fields") {
      cov <- .split_fields(x)$cov
    } else {
      grid <- x
    }
  }

  ## What the user asked for explicitly ('x' included). Values inherited from
  ## 'fit' or 'dat' below must never override these
  grid_in <- grid
  cov_in <- cov
  trange_in <- trange
  knots_tax_in <- knots_tax
  knots_dif_in <- knots_dif
  par_in <- par
  conf_in <- conf

  if (!is.null(fit)) {
    if (inherits(fit, "admove")) {
      par0 <- get_par_est(fit$par, fit$map, fit$opt)
    } else if (inherits(fit, "admove_sim")) {
      par0 <- fit$par_true
    } else {
      stop("The object provided as 'fit' does not inherit class admove or admove_sim. Please check your code.")
    }
    ## simulate from what was estimated, not from generic defaults
    if (is.null(dat)) dat <- fit$dat
    if (is.null(par)) par <- par0
    if (is.null(conf)) conf <- fit$conf
  }

  if (!is.null(dat)) {
    .check_class(dat, "admove_data")
    if (is.null(trange)) trange <- dat$trange
    if (is.null(grid)) grid <- dat$grid
    if (is.null(cov)) cov <- dat$cov
    if (is.null(knots_tax)) knots_tax <- dat$knots_tax
    if (is.null(knots_dif)) knots_dif <- dat$knots_dif

    ## a data object describes its own grid, covariates, knots and time range,
    ## so it no longer applies once one of them is replaced: the caller rebuilds
    ## it from the effective pieces. Compared by value, so that passing on what
    ## the data object already holds is not treated as a replacement
    replaced <- function(new, old) {
      !is.null(new) && !isTRUE(all.equal(new, old))
    }
    if (replaced(grid_in, dat$grid) || replaced(cov_in, dat$cov) ||
          replaced(trange_in, dat$trange) ||
          replaced(knots_tax_in, dat$knots_tax) ||
          replaced(knots_dif_in, dat$knots_dif)) {
      ## knots hold one column of covariate values per covariate, so they only
      ## survive a change of the covariate fields if the user supplied them
      if (replaced(cov_in, dat$cov)) {
        knots_tax <- knots_tax_in
        knots_dif <- knots_dif_in
      }
      dat <- NULL
    }
  }

  ## a requested number of knots replaces inherited knots of another size; a
  ## knot matrix supplied by the user always wins, as in setup_data()
  if (.n_knots_differ(n_knots_tax, knots_tax_in, knots_tax)) {
    knots_tax <- NULL
    dat <- NULL
  }
  if (.n_knots_differ(n_knots_dif, knots_dif_in, knots_dif)) {
    knots_dif <- NULL
    dat <- NULL
  }

  list(grid = grid,
       cov = cov,
       par = par,
       dat = dat,
       conf = conf,
       fit = fit,
       trange = trange,
       knots_tax = knots_tax,
       knots_dif = knots_dif,
       par_in = par_in,
       conf_in = conf_in,
       knots_tax_in = knots_tax_in,
       knots_dif_in = knots_dif_in)
}


## TRUE when a requested number of knots should replace the knots inherited from
## a data object or model: a number was requested, no knot matrix was supplied,
## and the inherited knots have another number of rows.
.n_knots_differ <- function(n_knots, knots_in, knots) {
  if (is.null(n_knots) || !is.null(knots_in) || is.null(knots)) return(FALSE)
  n_knots <- .check_n_knots(n_knots, deparse(substitute(n_knots)))
  NROW(knots) != n_knots
}


.n_knots_or_default <- function(n_knots, default) {
  if (is.null(n_knots)) default else n_knots
}


##' Identify the argument an admove object belongs to
##'
##' @description
##' Maps an object to the \code{sim_data()} argument it describes, so that any
##' admove object can be passed as the first argument \code{x}.
##'
##' @param x Any object.
##'
##' @return
##' One of \code{"fit"} (a fitted model or a simulation), \code{"dat"} (a data
##' object), \code{"fields"} (covariates or flow fields, or a list of them), or
##' \code{"grid"} for the objects
##' [create_grid()] can build a grid from. Anything else is an error, because
##' [create_grid()] would silently fall back to its default grid.
##'
##' @keywords internal
.admove_slot <- function(x) {
  if (inherits(x, "admove_effort")) {
    stop("'x' is an effort object. Pass it as 'effort = ...'.", call. = FALSE)
  }
  if (inherits(x, "admove") || inherits(x, "admove_sim")) return("fit")
  if (inherits(x, "admove_data")) return("dat")
  if (inherits(x, "admove_cov") || inherits(x, "admove_cov_list") ||
        inherits(x, "admove_flow")) return("fields")
  if (is.list(x) && length(x) > 0 &&
        all(vapply(x, function(f) inherits(f, "admove_cov") ||
                     inherits(f, "admove_cov_list") ||
                     inherits(f, "admove_flow"), logical(1)))) return("fields")
  ## everything create_grid() can build a grid from
  if (inherits(x, "admove_grid") || inherits(x, "admove_tags") ||
        inherits(x, "sf") || inherits(x, "sfc") ||
        inherits(x, "RasterLayer") || is.matrix(x)) return("grid")
  ## create_grid() would silently fall back to its default grid, so stop here
  stop("'x' is of class ", paste(class(x), collapse = "/"),
       ", which admove cannot interpret. Supply a fitted model, a simulation, ",
       "a data object, covariate fields, a grid, tags, an sf object, a raster ",
       "or a matrix, or use the individual arguments.",
       call. = FALSE)
}


##' Dimensions of the simulation parameters implied by the data
##'
##' @description
##' Returns the dimensions of the spline coefficient arrays for a data object
##' and configuration, following the same rules as [default_par()]: knots by
##' fields of the role by seasons. \code{alpha} is \code{NULL} without taxis
##' fields, \code{gamma} without flow fields.
##'
##' @param dat An \code{admove_data} object, or \code{NULL}.
##' @param conf Optional configuration list. If \code{NULL} and \code{dat} is
##'   supplied, [default_conf()] is used.
##' @param n_tax_default Number of taxis knots assumed when \code{dat} carries
##'   no knots.
##'
##' @return
##' A named list with the dimensions of \code{alpha}, \code{beta} and
##' \code{gamma}.
##'
##' @keywords internal
.sim_par_dims <- function(dat, conf = NULL, n_tax_default = 3L) {

  if (is.null(dat)) {
    return(list(alpha = as.integer(c(n_tax_default, 1, 1)),
                beta = as.integer(c(1, 1, 1)),
                gamma = NULL,
                drift_const = as.integer(c(2, 1))))
  }

  if (is.null(conf)) conf <- default_conf(dat, verbose = FALSE)
  conf <- .transport_conf(conf, dat)

  ## as default_par(): one column per field of the role
  roles <- .roles(dat, conf)
  kn <- .role_knots(dat, roles)
  nsea <- .role_nsea(.resolve_seasons(dat, conf)$dat, roles)
  nsea_tax <- max(nsea$tax)
  nsea_dif <- max(nsea$dif)
  n_dif <- dim(kn$dif)
  nfield <- length(roles$transport)
  nsea_adv <- as.integer(conf$n_seasons_transport)

  list(alpha = if (length(roles$tax) > 0L)
         as.integer(c(dim(kn$tax), nsea_tax)),
       beta = as.integer(c(n_dif, nsea_dif)),
       gamma = if (nfield > 0L) as.integer(c(2, nfield, nsea_adv)),
       drift_const = as.integer(c(2, nsea_adv)))
}


##' Check whether parameters and configuration match a data object
##'
##' @description
##' \code{.par_fits_dat()} checks the spline coefficient dimensions of a
##' parameter list against those implied by a data object, and
##' \code{.conf_fits_dat()} checks the per-field settings and the field roles of a
##' configuration against the fields of a data object. Both are used to decide
##' whether values taken from a fitted model still apply to simulated data.
##'
##' @param par A parameter list, or \code{NULL}.
##' @param dat An \code{admove_data} object, or \code{NULL}.
##' @param conf A configuration list, or \code{NULL}.
##'
##' @return
##' A single logical value.
##'
##' @keywords internal
.par_fits_dat <- function(par, dat, conf = NULL) {
  if (is.null(par)) return(TRUE)
  dims <- .sim_par_dims(dat, conf)
  ## a gamma for flow fields the data do not have (or the reverse), and
  ## likewise alpha for taxis fields
  if (is.null(dims$gamma) != is.null(par$gamma)) return(FALSE)
  if (is.null(dims$alpha) != is.null(par$alpha)) return(FALSE)
  for (nm in names(dims)) {
    if (is.null(par[[nm]]) || is.null(dims[[nm]])) next
    if (!identical(as.integer(dim(par[[nm]])), dims[[nm]])) return(FALSE)
  }
  TRUE
}


##' @rdname dot-par_fits_dat
##' @keywords internal
.conf_fits_dat <- function(conf, dat) {
  if (is.null(conf)) return(TRUE)
  ncov <- max(1L, length(dat$cov))
  for (nm in c("n_seasons", "seasonal_spline")) {
    v <- conf[[nm]]
    if (is.null(v) || length(v) <= 1L) next
    if (length(v) != ncov) return(FALSE)
  }
  ## the roles name fields the data must have
  ok <- function(v, avail) is.null(v) || all(v %in% avail)
  ## [[ ]]: conf$transport would partially match conf$transport_gamma
  ok(conf[["taxis"]], names(dat$cov)) && ok(conf[["diffusion"]], names(dat$cov)) &&
    ok(conf[["transport"]], names(dat$flow))
}


## A non-zero par$drift_const moves the simulated tags: switch the constant
## drift on, since without a flow field .use_transport() (and with it the
## simulator, the likelihood and get_advection()) ignores it otherwise.
.sim_drift_conf <- function(conf, par) {
  if (!isTRUE(conf$drift_const) && isTRUE(any(par$drift_const != 0))) {
    conf$drift_const <- TRUE
  }
  conf
}


## Fields given in place of 'x' (see .admove_slot()).
.is_fields <- function(x) identical(.admove_slot(x), "fields")


## The data object a simulation inherits from, before .resolve_sim_inputs()
## may drop it.
.sim_src_dat <- function(x, dat, fit) {
  if (!is.null(dat)) return(dat)
  if (!is.null(fit)) return(fit$dat)
  if (inherits(x, "admove_data")) return(x)
  if (inherits(x, "admove") || inherits(x, "admove_sim")) return(x$dat)
  NULL
}


## Climatology flags of a data object by field name (setup_data(seasonal_fields
## = )), or NULL.
.sim_sea_src <- function(dat) {
  if (is.null(dat)) return(NULL)
  sc <- dat$seasonal_cov
  if (length(sc) != length(dat$cov)) sc <- rep(FALSE, length(dat$cov))
  out <- c(stats::setNames(as.logical(sc), names(dat$cov)),
           stats::setNames(as.logical(dat$seasonal_flow), names(dat$flow)))
  if (length(out) == 0L) NULL else out
}


## Name an unnamed seasonal_fields after the fields it refers to: those given
## in 'fields' in the user's order, otherwise those of the supplied model
## (scalar, then vector). Fields simulated here are not among them and get
## FALSE. Without any known field the value is passed on as it is.
.sim_name_seasonal <- function(seasonal_fields, fl, src, fields_given) {
  if (is.null(seasonal_fields) || !is.null(names(seasonal_fields))) {
    return(seasonal_fields)
  }
  nms <- if (fields_given) fl$names else
    as.character(c(names(src$cov), names(src$flow)))
  if (length(nms) == 0L) return(seasonal_fields)
  if (!is.logical(seasonal_fields) || anyNA(seasonal_fields) ||
        !length(seasonal_fields) %in% c(1L, length(nms))) {
    stop("'seasonal_fields' must be TRUE or FALSE, one logical value per ",
         "field (", paste(nms, collapse = ", "), "), or a named vector.",
         call. = FALSE)
  }
  stats::setNames(rep_len(seasonal_fields, length(nms)), nms)
}


## Time reference of the simulated fields: that of the scalar fields, or of
## the vector fields when there are none
.sim_fields_tref <- function(cov, adv) {
  if (!is.null(cov)) return(tref(cov))
  if (!is.null(adv)) return(tref(adv[[1]]$u))
  NULL
}


## Scalar fields 'cov' and flow fields 'adv' as one setup_data(fields = )
## list; NULL without fields.
.join_fields <- function(cov, adv) {
  cov <- .make_cov_list(cov)
  out <- c(if (!is.null(cov)) as.list(unclass(cov)), adv)
  if (length(out) == 0L) NULL else out
}


## setup_data(seasonal_fields = ) of a simulation: as given, or else inherited
## by field name from 'sea_src' (the supplied model), FALSE for other fields.
.sim_seasonal <- function(seasonal_fields, cov, adv, sea_src) {
  if (!is.null(seasonal_fields)) return(seasonal_fields)
  nms <- .split_fields(.join_fields(cov, adv))$names
  if (length(nms) == 0L) return(FALSE)
  out <- stats::setNames(rep(FALSE, length(nms)), nms)
  hit <- intersect(nms, names(sea_src))
  out[hit] <- sea_src[hit]
  out
}


##' Rescale covariate fields
##'
##' @description
##' Rescales a covariate field, or one element of a list of covariate fields, to
##' a specified numeric range.
##'
##' @param cov A covariate field or a list of covariate fields.
##' @param zrange Numeric vector of length 2 giving the target range.
##' @param i Optional index specifying which element of \code{cov} to rescale if
##'   \code{cov} is a list.
##'
##' @return
##' A rescaled covariate field with values mapped to \code{zrange}.
##'
##' @keywords internal
.rescale_cov <- function(cov, zrange, i = NULL){
  cov_range <- range(unlist(cov), na.rm = TRUE)
  covi <- if(!is.null(i)) cov[[i]] else cov
  res <- (covi - cov_range[1]) /
    (cov_range[2] - cov_range[1]) * (zrange[2] - zrange[1]) + zrange[1]
  return(res)
}



##' Simulate a single covariate field
##'
##' @description
##' Simulates a single spatial covariate field on an \code{admove_grid}.
##'
##' @param grid A grid object of class \code{"admove_grid"}, as returned by
##'   [create_grid()].
##' @param sd Standard deviation used in the simulation of the random field.
##' @param nu Smoothness parameter of the Matérn covariance structure.
##' @param rho Spatial range parameter of the Matérn covariance structure.
##' @param delta Small positive value added to the precision matrix diagonal to
##'   improve numerical stability.
##' @param matern Logical; if \code{TRUE}, a Matérn-based covariance structure is
##'   used. Otherwise, a simpler neighbour-based precision matrix is used.
##' @param simple Logical; if \code{TRUE}, a simple deterministic spatial field
##'   is generated instead of a random field.
##'
##' @details
##' If \code{simple = TRUE}, the simulated field is a smooth radial surface
##' centred on the middle of the grid. Otherwise, a random field is generated
##' from a precision matrix defined by [.get_precision_matrix()].
##'
##' @return
##' A matrix containing one simulated covariate field on the grid.
##'
##' @keywords internal
.get_cov_one <- function(grid, sd, nu, rho, delta, matern, simple) {

  dims <- dim(grid)
  rf_smooth <- matrix(NA_real_,
                      nrow = dims["nx"],
                      ncol = dims["ny"])

  if (simple) {

    x0 <- mean(grid$xrange)
    y0 <- mean(grid$yrange)
    ## half of the smaller map width/height (distance from center to edge)
    r_edge <- 0.5 * min(diff(grid$xrange), diff(grid$yrange))

    p_edge <- 0.5
    sigma <- r_edge / sqrt(2 * log(1 / p_edge))
    S <- exp(-((grid$xygrid[,1] - x0)^2 + (grid$xygrid[,2] - y0)^2) / (2 * sigma^2))

  } else {

    ## Generate a random field
    rf <- rnorm(nrow(grid$xygrid), 0, sd = sd)

    ## GMRF
    Q <- .get_precision_matrix(grid, nu, rho, delta, matern)
    L <- chol(Q)
    S <- solve(L, rf)

  }

  ind <- which(!is.na(grid$celltable))
  rf_smooth[ind] <- as.numeric(S)

  stopifnot(is.matrix(rf_smooth))

  return(rf_smooth)
}


##' Construct a precision matrix for a grid
##'
##' @description
##' Constructs a spatial precision matrix for an \code{admove_grid}, either from
##' a Matérn covariance structure or from a simple neighbour-based structure.
##'
##' @param grid A grid object of class \code{"admove_grid"}, as returned by
##'   [create_grid()].
##' @param nu Smoothness parameter of the Matérn covariance structure.
##' @param rho Spatial range parameter of the Matérn covariance structure.
##' @param delta Small positive value added to the diagonal to ensure numerical
##'   stability and positive definiteness.
##' @param matern Logical; if \code{TRUE}, a Matérn-based covariance structure is
##'   used. Otherwise, a neighbour-based graph Laplacian is constructed.
##'
##' @details
##' When \code{matern = TRUE}, pairwise distances between grid-cell centres are
##' used to build a Matérn covariance matrix, which is then inverted to obtain a
##' precision matrix. When \code{matern = FALSE}, a sparse neighbour-based
##' precision matrix is constructed from the grid adjacency structure.
##'
##' In both cases, \code{delta * I} is added to the diagonal.
##'
##' @return
##' A precision matrix for the active cells of the grid.
##'
##' @keywords internal
.get_precision_matrix <- function(grid, nu, rho, delta,
                                 matern = TRUE) {
  n <- nrow(grid$xygrid)

  if(matern){

    ## Compute the pairwise distance matrix between all points in the grid
    dist_matrix <- as.matrix(dist(grid$xygrid))

    ## Define the Matérn covariance function for distances
    matern_covariance <- function(h, nu, rho) {
      if(h == 0) return(1)  ## Variance at distance 0
      scale_factor <- (2^(1 - nu)) / gamma(nu)
      distance_factor <- (sqrt(2 * nu) * h / rho)^nu
      bessel_part <- besselK(sqrt(2 * nu) * h / rho, nu)
      return(scale_factor * distance_factor * bessel_part)
    }

    ## Construct the covariance matrix using the Matérn function
    C <- matrix(0, n, n)
    for (i in 1:n) {
      for (j in 1:n) {
        C[i, j] <- matern_covariance(dist_matrix[i, j], nu, rho)
      }
    }

    ## Invert the covariance matrix to get the precision matrix Q
    Q0 <- solve(C)

  }else{

    nextTo <- get_neighbours(grid)
    Q0 <- Matrix::sparseMatrix(1:n, 1:n, x=0, dims = c(n, n))
    diag(Q0) <- rowSums(!is.na(nextTo[,-1]), na.rm=TRUE)
    for(i in 1:nrow(nextTo)){
      Q0[i,nextTo[,-1][i,!is.na(nextTo[,-1][i,])]] <- -1
    }

  }

  ## Add delta * I to ensure positive definiteness
  I <- Matrix::sparseMatrix(1:n, 1:n, x=0, dims = c(n, n))
  diag(I) <- 1
  Q <- Q0 + delta * I

  return(Q)
}


##' Simulate a single tag track
##'
##' @description
##' Simulates the movement trajectory of a single tagged individual under the
##' \code{admove} movement model. Depending on \code{sim_engine}, movement is
##' simulated either in continuous space using an Euler-type update or on a
##' discrete spatial grid using a continuous-time Markov chain (CTMC)
##' formulation.
##'
##' @param conf A configuration list controlling which movement components are
##'   active, typically produced by [default_conf()].
##' @param funcs A named list of simulation functions, typically produced by
##'   [default_sim_funcs()]. These functions define taxis, diffusion, diffusion
##'   gradient, and transport plus constant drift.
##' @param par A parameter list containing model parameters used during
##'   simulation.
##' @param x0 Numeric scalar giving the release x-coordinate.
##' @param y0 Numeric scalar giving the release y-coordinate.
##' @param t0 Numeric scalar giving the release time.
##' @param t1 Numeric scalar giving the final time of the simulated track.
##' @param dt Time step used for simulation.
##' @param id Optional tag identifier. If \code{NULL}, a random identifier is
##'   generated.
##' @param tag_type Character string giving the tag type. Used to select the
##'   appropriate observation-error component.
##' @param xygrid Matrix or data frame of active grid-cell centres. Required for
##'   CTMC simulation.
##' @param nextTo Neighbour structure of the grid, as produced for example by
##'   [get_neighbours()]. Required for CTMC simulation.
##' @param next_dist Numeric vector of neighbour distances. Required for CTMC
##'   simulation.
##' @param xgr Numeric vector of x-direction grid breaks.
##' @param ygr Numeric vector of y-direction grid breaks.
##' @param celltable Matrix linking grid-cell positions to cell indices.
##' @param xcen Numeric vector of x-coordinates of grid-cell centres.
##' @param ycen Numeric vector of y-coordinates of grid-cell centres.
##' @param sim_engine Simulation engine, \code{"kf"} or \code{"ctmc"} (or the
##'   aliases \code{1} and \code{2}): \code{"kf"} for
##'   continuous-space simulation and \code{2} for CTMC-based grid simulation.
##' @param n_reject Maximum number of attempts to redraw the diffusion part of
##'   a move that leaves the valid domain (\code{0} turns rejection off). A move
##'   that is still invalid is not taken; the number of such steps is returned
##'   as attribute \code{"n_stuck"}.
##' @param ctmc_method Matrix-exponential method used in CTMC simulation:
##'   \code{"expm"} for [Matrix::expm()], \code{"expav"} (default) for
##'   [RTMB::expAv()] with uniformization.
##' @param add_obs_unc Add observation uncertainty to tag locations? By default
##'   (NULL), observation uncertainty is added to archival tags (tag_type =
##'   "d"), but not to other tags.
##' @param dt_int Largest integration step between recorded positions
##'   (\code{sim_engine = "kf"}); defaults to \code{dt}.
##' @param breaks Field slice boundaries; no integration step spans one.
##' @param use Logical vector with elements `taxis` and `transport`: whether the
##'   model has taxis and transport or a constant drift (see `.roles()`), so that the drift is
##'   evaluated only for the components that exist. Required: a default would
##'   silently simulate without drift.
##' @param hazard Optional list describing the fate process of the effort
##'   module, as built internally by [sim_tags()]: a function `F_fun(xy, t)`
##'   returning the capture rate of every effort type, the mortality `M`, the
##'   tag loss rate `lam`, the reporting rates `rho`, the tagging mortality
##'   `tau` and the initial tag loss `h`. If `NULL` (default), the track simply
##'   runs to `t1`.
##' @param ctmc_cache Optional environment shared by the tags of one
##'   simulation. With `funcs$key`, the CTMC generator and the transition
##'   probabilities out of each visited cell are stored per slice key and time
##'   step and reused, which gives the same tracks as recomputing them.
##'
##' @details
##' With `hazard`, tagging mortality and initial tag loss are drawn at release,
##' and at every step the tag is captured by one of the effort types, dies, or
##' loses its tag with the competing-risk probabilities
##' \eqn{(1 - e^{-Z \Delta t}) F_e / Z}, \eqn{(1 - e^{-Z \Delta t}) M / Z} and
##' \eqn{(1 - e^{-Z \Delta t}) \lambda / Z}, evaluated at the position at the
##' start of the step. A capture is reported with probability \eqn{\rho_e}.
##' The track stops at the event; the fate is returned as attribute `"fate"`.
##'
##' Positions are recorded every \code{dt}. In between, movement is integrated
##' on the time grid of the likelihood: \code{breaks} are cut points and steps
##' are at most \code{dt_int}. For \code{sim_engine = "kf"}, movement is
##' simulated in continuous space with a Heun step for the drift (the advection:
##' taxis, transport and constant drift) and a Gaussian diffusion increment with the diffusion at the
##' start of the step.
##'
##' For \code{sim_engine = "ctmc"}, movement is simulated on the spatial grid:
##' the generator of the CTMC likelihood (the same advection and
##' diffusion rates, built by the same code) is exponentiated over one time
##' step, and the next cell is drawn from the resulting distribution.
##'
##' After simulation, observation error is added to all intermediate positions,
##' while the first and last positions are left unchanged.
##'
##' @return
##' A data frame with simulated tag positions over time. The returned data frame
##' contains at least the columns \code{t}, \code{x}, \code{y}, and \code{id}.
##'
##' @keywords internal
##' @export
.sim_one_tag <- function(conf,
                        funcs,
                        par,
                        x0 = NULL,
                        y0 = NULL,
                        t0 = NULL,
                        t1 = NULL,
                        dt = 0.1,
                        id = NULL,
                        tag_type = "d",
                        xygrid = NULL,
                        nextTo = NULL,
                        next_dist = NULL,
                        xgr = NULL,
                        ygr = NULL,
                        celltable = NULL,
                        xcen = NULL,
                        ycen = NULL,
                        sim_engine = "kf",
                        n_reject = 20,
                        ctmc_method = "expav",
                        add_obs_unc = NULL,
                        hazard = NULL,
                        ctmc_cache = NULL,
                        dt_int = dt,
                        breaks = NULL,
                        use) {

  kappa <- exp(par$logKappa)
  sdO <- exp(par$logSdO)

  tag_type_int <- .get_tag_type_integer(tag_type)

  if (is.null(add_obs_unc)) {
    if (tag_type_int %in% c(1)) {
      add_obs_unc <- TRUE
    } else {
      add_obs_unc <- FALSE
    }
  }

  if (is.null(id)) id <- round(runif(1, 0, 1e4))

  xy <- matrix(c(x0, y0), 1, 2)

  ## positions are collected in vectors; growing a data frame row by row is
  ## quadratic in the number of steps
  tt_out <- unname(t0)
  xx_out <- unname(x0)
  yy_out <- unname(y0)

  t <- unname(t0)
  nc <- nrow(xygrid)

  if (is.null(n_reject) || is.na(n_reject[1])) n_reject <- 0
  n_reject <- max(0, n_reject[1])
  n_stuck <- 0

  ## a location is invalid outside the valid grid cells, where a covariate is
  ## undefined, or where taxis or transport (when used) is undefined. The
  ## covariate check stays with the taxis off: setup_data() drops tag
  ## positions where a covariate is NA, so a recapture there would silently
  ## turn into a tag never recovered. Runs for every proposed step, so the
  ## cell lookup avoids cut() and switched-off terms are not evaluated.
  ## the drift components of the model (see .roles())
  use_tax <- isTRUE(use[["taxis"]])
  use_adv <- isTRUE(use[["transport"]])
  cov_ok <- if (is.function(funcs$cov_ok)) funcs$cov_ok else function(xy, t) TRUE
  is_invalid <- function(xy, tt = t) {
    is.na(.sim_cell(xy, xgr, ygr, celltable)) ||
      !cov_ok(xy, tt) ||
      (use_tax && any(is.na(funcs$tax(xy, tt)))) ||
      (use_adv && any(is.na(funcs$transport(xy, tt))))
  }

  .check_ctmc_method(ctmc_method)
  sim_engine <- .get_engine_integer(.get_engine_name(sim_engine, "sim_engine"))
  ## the CTMC simulator caches its generator per season block
  if (sim_engine == 2 && !is.null(conf$season_basis) &&
        conf$season_basis != "block" && any(conf$n_seasons > 1L)) {
    stop("conf$season_basis = \"", conf$season_basis, "\" is only ",
         "implemented for sim_engine = \"kf\".", call. = FALSE)
  }

  ## fate at release (effort module)
  fate <- list(cause = "none", t = NA_real_, effort_type = NA_integer_,
               reported = FALSE)
  ## mark-resight tags are monitored by detection effort (see prep_effort())
  monitored <- !is.null(hazard) && length(hazard$det) > 0 && tag_type == "s"
  dets <- list()
  if (!is.null(hazard)) {
    if (stats::runif(1) < hazard$tau) {
      fate <- list(cause = "tagging_mortality", t = t0, effort_type = NA_integer_,
                   reported = FALSE)
    } else if (stats::runif(1) < hazard$h) {
      fate <- list(cause = "tag_loss_init", t = t0, effort_type = NA_integer_,
                   reported = FALSE)
    }
    if (fate$cause != "none") t1 <- t0
  }

  if (sim_engine == 2) {
    ctx <- .sim_ctmc_ctx(conf, funcs, kappa, xygrid, nextTo, next_dist,
                         ctmc_method, use_tax, use_adv)
    template <- if (identical(ctmc_method, "expav")) {
      make_mstar_template(nextTo, ad = FALSE)
    } else NULL
  }

  ## drift (taxis + transport + constant drift) times h at xy, in the slice of time tt
  drift_move <- function(xy, tt, h) {
    m <- c(0, 0)
    if (use_tax) m <- m + kappa * funcs$tax(xy, tt) * h
    if (use_adv) m <- m + funcs$transport(xy, tt) * h
    m
  }

  ## Positions are recorded every dt; in between, movement is integrated on
  ## the likelihood's time grid: field slice boundaries as cut points, steps
  ## of at most dt_int (see .time_grid() and dev/code_notes.org, "Time
  ## steps").
  while ((t + dt) < t1) {

    xy_start <- xy

    g <- .time_grid(c(t, t + dt), if (sim_engine == 1) dt_int else Inf, breaks)

    if (sim_engine == 1) {

      ## Heun drift, Euler-Maruyama noise with D at the start of the step:
      ## the Ito process of the model (a stochastic Heun step would converge
      ## to the Stratonovich process instead)
      for (k in seq_len(g$nts - 1L)) {
        tk <- g$ts[k]
        h <- g$dts[k]
        m1 <- drift_move(xy, tk, h)
        end_xy <- xy + m1
        moveDr <- if (any(is.na(m1)) || is_invalid(end_xy, tk)) {
          m1
        } else {
          0.5 * (m1 + drift_move(end_xy, tk, h))
        }
        D <- exp(funcs$dif(xy, tk))
        moveD <- rnorm(2, mean = 0, sd = sqrt(2 * D * h))

        ## Rejection method
        cntr <- 0
        while (is_invalid(xy + moveDr + moveD, tk) && cntr < n_reject) {
          moveD <- rnorm(2, mean = 0, sd = sqrt(2 * D * h))
          cntr <- cntr + 1
        }

        ## New position (an invalid move is not taken)
        if (is_invalid(xy + moveDr + moveD, tk)) {
          n_stuck <- n_stuck + 1
        } else {
          xy <- xy + moveDr + moveD
        }
      }
      xy_new <- xy

    } else if (sim_engine == 2) {

      ic <- .sim_cell(xy, xgr, ygr, celltable)

      ## transition out of cell ic over [t, t + dt]: one exact step per
      ## segment of g (the generator is constant within a field slice). The
      ## generator is cached per slice key, and the first segment's row out
      ## of ic per slice key and step length, which gives the same tracks as
      ## recomputing them.
      p <- numeric(nc)
      p[ic] <- 1
      for (k in seq_len(g$nts - 1L)) {
        tk <- g$ts[k]
        ## an unsplit step is exactly dt: (t + dt) - t carries round-off,
        ## which would give one cache entry per rounding of the same step
        hk <- if (g$nts == 2L) dt else g$dts[k]
        ent <- NULL
        if (!is.null(ctmc_cache) && is.function(funcs$key)) {
          key <- paste0(funcs$key(tk), "|dt:", sprintf("%.17g", hk))
          ent <- ctmc_cache[[key]]
          if (is.null(ent)) {
            ent <- new.env(parent = emptyenv())
            ent$Q <- .ctmc_generator(ctx, tk, template)
            if (anyNA(ent$Q)) stop("NaN in the CTMC generator!")
            ent$rows <- vector("list", nc)
            assign(key, ent, envir = ctmc_cache)
          }
        }
        ## only the first segment starts from a point mass in ic
        pk <- if (!is.null(ent) && k == 1L) ent$rows[[ic]] else NULL
        if (is.null(pk)) {
          Q <- if (is.null(ent)) .ctmc_generator(ctx, tk, template) else ent$Q
          if (anyNA(Q)) stop("NaN in the CTMC generator!")
          pk <- guard_neg(.ctmc_step(ctx, Q, hk, p))
          pk <- pk / sum(pk)
          if (!is.null(ent) && k == 1L) ent$rows[[ic]] <- pk
        }
        p <- pk
      }

      ## New position
      ind_c <- sample.int(nc, 1, prob = p)
      ind_xy <- which(celltable == ind_c, arr.ind = TRUE)
      xy_new <- c(xcen[ind_xy[1]], ycen[ind_xy[2]])

    } else stop("Only sim_engine = \"kf\" (Kalman filter) and \"ctmc\" (CTMC) implemented!")

    xy <- xy_new
    t <- t + dt
    tt_out <- c(tt_out, t)
    xx_out <- c(xx_out, xy[1])
    yy_out <- c(yy_out, xy[2])

    ## detections by detection effort over the step (mark-resight tags),
    ## Poisson with the rate at the start of the step, at times within it
    if (monitored) {
      Dl <- hazard$D_fun(matrix(xy_start, 1, 2), t - dt)
      for (m in seq_along(Dl)) {
        rate <- Dl[[m]]
        n_det <- if (sum(rate) > 0) stats::rpois(1, sum(rate) * dt) else 0L
        if (n_det == 0) next
        tab <- hazard$det_tab[[m]]
        td <- sort(t - dt + stats::runif(n_det) * dt)
        if (is.null(tab)) {
          dets[[length(dets) + 1L]] <- data.frame(
            t = td, x = xy[1], y = xy[2], e = hazard$det[m],
            detector = NA_character_, stringsAsFactors = FALSE)
        } else {
          r <- sample.int(length(rate), n_det, replace = TRUE, prob = rate)
          dets[[length(dets) + 1L]] <- data.frame(
            t = td, x = tab$x[r], y = tab$y[r], e = hazard$det[m],
            detector = tab$id[r], stringsAsFactors = FALSE)
        }
      }
    }

    ## competing risks over the step, hazards at the start of the step
    ## (capture effort only; detection effort does not remove the animal)
    if (!is.null(hazard)) {
      Fv <- hazard$F_fun(matrix(xy_start, 1, 2), t - dt)
      if (length(hazard$det) > 0) Fv[hazard$det] <- 0
      Z <- sum(Fv) + hazard$M + hazard$lam
      if (Z > 0 && stats::runif(1) < 1 - exp(-Z * dt)) {
        ne <- length(Fv)
        k <- sample.int(ne + 2L, 1, prob = c(Fv, hazard$M, hazard$lam))
        if (k <= ne) {
          fate <- list(cause = "capture", t = t, effort_type = k,
                       reported = stats::runif(1) < hazard$rho[k])
        } else if (k == ne + 1L) {
          fate <- list(cause = "mortality", t = t, effort_type = NA_integer_,
                       reported = FALSE)
        } else {
          fate <- list(cause = "tag_loss", t = t, effort_type = NA_integer_,
                       reported = FALSE)
        }
        break
      }
    }
  }

  ret <- data.frame(t = tt_out, x = xx_out, y = yy_out,
                    id = as.character(id), stringsAsFactors = FALSE)

  if (nrow(ret) >= 3 && isTRUE(add_obs_unc)) {
    ret[-c(1,nrow(ret)),"x"] <- as.numeric(ret[-c(1,nrow(ret)),"x"]) +
      rnorm(nrow(ret)-2, 0, sdO[1, tag_type_int])
    ret[-c(1,nrow(ret)),"y"] <- as.numeric(ret[-c(1,nrow(ret)),"y"]) +
      rnorm(nrow(ret)-2, 0, sdO[2, tag_type_int])
  }

  attr(ret, "n_stuck") <- n_stuck
  if (!is.null(hazard)) attr(ret, "fate") <- fate
  if (monitored) {
    attr(ret, "detections") <- if (length(dets) > 0) do.call(rbind, dets) else
      data.frame(t = numeric(0), x = numeric(0), y = numeric(0), e = integer(0),
                 detector = character(0), stringsAsFactors = FALSE)
  }

  return(ret)
}


## Cell of a single position (celltable entry, NA outside the grid). Same
## intervals as cut(x, breaks, include.lowest = TRUE): right-closed, the first
## one closed on both sides (a point on a cell edge goes to the left/lower
## cell). Much faster than cut() for one point.
.sim_cell <- function(xy, xgr, ygr, celltable) {
  ix <- findInterval(xy[1], xgr, left.open = TRUE, rightmost.closed = TRUE)
  iy <- findInterval(xy[2], ygr, left.open = TRUE, rightmost.closed = TRUE)
  if (is.na(ix) || is.na(iy) || ix < 1L || iy < 1L ||
        ix >= length(xgr) || iy >= length(ygr)) return(NA_integer_)
  celltable[ix, iy]
}


## The CTMC context the simulator steps with: the likelihood's own generator
## and step (.ctmc_generator(), .ctmc_step() in R/ctmc.R) fed with the
## simulation functions, so that simulated tags follow the model fitted to
## them. The functions stand in for the habi objects and are made shape-safe,
## since without covariates they return one value rather than one per cell.
.sim_ctmc_ctx <- function(conf, funcs, kappa, xygrid, nextTo, next_dist,
                          ctmc_method, use_tax, use_adv) {
  ctx <- list(dat = list(use_taxis = use_tax,
                         use_transport = use_adv,
                         drift_scheme = conf$drift_scheme,
                         ctmc_method = ctmc_method,
                         ctmc_nmax = conf$ctmc_nmax),
              nc = nrow(xygrid),
              xygrid = xygrid,
              nextTo = nextTo,
              next_dist = next_dist,
              kappa = kappa,
              habi = list(
                tax = list(grad = function(xy, t) {
                  matrix(funcs$tax(xy, t), nrow(xy), 2)
                }),
                dif = list(val = function(xy, t) {
                  rep_len(funcs$dif(xy, t), nrow(xy))
                }),
                transport = list(val = function(xy, t) {
                  matrix(funcs$transport(xy, t), nrow(xy), 2)
                })))
  ctx$counters <- new.env(parent = emptyenv())
  ctx$counters$nstep <- 0L
  ctx
}




## Switch on observation variance estimation for the tag types the simulator
## added observation error to (all positions but the release and the last one,
## i.e. obs_var_type = 1). A setting the user passed explicitly in 'conf' is
## kept, as is a stronger setting (2) already present. Mark-recapture tags are
## never switched on: only their release and recapture positions are kept, and
## neither carries simulated noise (nor could ctags alone estimate it).
.sim_obs_var_conf <- function(conf, conf_in, noisy_types) {

  noisy_types <- setdiff(noisy_types, "c")
  if (length(noisy_types) == 0 || is.null(conf$obs_var_type)) return(conf)
  if (!is.null(conf_in$obs_var_type)) return(conf)

  ovt <- .get_obs_var_type_integer(conf$obs_var_type)

  for (tt in noisy_types) {
    i <- .get_tag_type_integer(tt)
    ovt[i] <- max(1L, ovt[i])
  }

  conf$obs_var_type <- .get_obs_var_type_name(ovt)

  conf
}



## s3 methods ----------------------------------------------------------------------

##' @rdname print-admove
##' @method print admove_tags
##' @export
print.admove_sim <- function(x, ...) {
  tmp <- x
  attributes(tmp) <- NULL
  NextMethod("print", tmp, ...)
}


##' @rdname plot_sim
##' @export
plot.admove_sim <- function(x, ...) {
  plot_sim(x, ...)
  return(invisible(NULL))
}
