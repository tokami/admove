##' Default model configuration for admove
##'
##' @description
##' Creates a configuration list with default settings for the \code{admove}
##' model based on the supplied input data.
##'
##' @param dat A data list containing model input data, as produced by
##'   [setup_data()].
##' @param n_seasons Number of seasons per covariate, as a single number
##'   applied to all covariates or one value per covariate (in the order
##'   of `dat$cov`). \code{1} (the default) means
##'   no seasonality. Values above 1 split the seasonal cycle
##'   (\code{period(dat)}) into that many equal seasons. See [set_seasons()].
##' @param verbose Logical; if \code{TRUE}, informative messages may be printed.
##'
##' @details
##' The default configuration is determined from the available data. In
##' particular, the function detects which tag types are present and sets
##' corresponding model flags.
##'
##' The returned list contains logical flags controlling which data sources and
##' movement components are used, settings for observation-variance estimation,
##' the estimation engine, the CTMC approximation method, the drift
##' discretisation scheme, and default seasonal settings for covariates and
##' spline effects.
##'
##' `ctmc_method` selects how the matrix exponential of the CTMC generator is
##' computed: `"expav"` (the default) uses [RTMB::expAv()] with uniformization,
##' `"expm"` uses [Matrix::expm()]. Both are given as strings; the former
##' numbers (`0` and `1`) are rejected with a message naming their replacement,
##' because a `1` written for the old numbering would otherwise silently select
##' the other method.
##'
##' `"expav"` is the default because it is the only one that scales. RTMB has no
##' `expm` atomic, so [Matrix::expm()] on an AD matrix records the entire dense
##' scaling-and-squaring algorithm on the tape -- tens of millions of nodes per
##' sub-step on a grid of a hundred-odd cells, with nothing reused between tags.
##' `"expav"` forms only \eqn{e^{M^\top}\pi} from sparse matrix-vector products
##' and never densifies anything. Use `"expm"` only on small problems, or to
##' check `"expav"` against an independent route.
##'
##' `kf_groups` (KF only): with `"auto"`, the default, tags released together
##' (same release position and time, or the same event of
##' [set_release_events()]) whose observations never update the state
##' (`do_update`, i.e. mark-recapture tags by default) share one forecast
##' path, and each recapture is scored against it. A batch of 100 tags then
##' costs about as much as one. The path is cut at the union of the members'
##' observation times, so the likelihood differs from one pass per tag
##' (`"off"`) only by the time-step error of the KF (see `min_dt`).
##'
##' `ctmc_nmax` caps the number of uniformization terms per `"expav"` step
##' (passed as `Nmax` to [RTMB::expAv()]). `NULL`, the default, leaves RTMB's own
##' cap of 2e9, i.e. no cap in practice. A step is a whole segment between
##' observations and field slice boundaries (the CTMC has no sub-steps unless
##' `min_dt` is set), and the term count grows with the step length times the
##' largest exit rate on the *whole* grid, so a cap that suited the former
##' fixed steps may now bind; a finite `min_dt` shortens the steps and lowers
##' the count per step. An optimiser trial step with a large
##' diffusion or transport coefficient can retape at a huge term count and
##' exhaust memory; a cap bounds that. A capped step loses probability mass and
##' is rejected by the optimiser, but estimates that need more terms than the
##' cap are wrong, so [admove()] warns when the cap binds at the estimates.
##'
##' `drift_scheme` selects how the drift term (the advection: taxis, transport
##' *and* constant drift) is discretised on the grid when assembling the generator. `"upwind"` is
##' first-order upstream: off-diagonal rates are always
##' non-negative, so the generator is always valid, at the cost of numerical
##' diffusion of about \eqn{|v| h / 2} and of a kink in the likelihood wherever the drift
##' changes sign. With a hump-shaped preference those kinks pass through the
##' estimates and the optimiser can stop with false convergence. `"central"` is
##' second-order central difference: no numerical diffusion and a likelihood
##' that is smooth in the taxis parameters, but off-diagonal rates turn negative
##' when drift dominates diffusion (grid-Peclet > 2), an invalid generator;
##' [admove()] then warns when the predictions are added. Use `"central"` only
##' on a grid fine relative to the drift. `"sg"` (Scharfetter-Gummel,
##' exponential fitting; the default) discretises drift and diffusion of each link together:
##' rates are always non-negative and smooth in the drift, so there is no kink,
##' it equals the central difference at small grid-Peclet numbers and upwind at
##' large ones. It is not free of numerical diffusion: the jump variance of a
##' link is \eqn{2D (Pe/2) \coth(Pe/2) \approx 2D (1 + Pe^2/12)}{2D (Pe/2)
##' coth(Pe/2) ~ 2D (1 + Pe^2 / 12)} with grid-Peclet number \eqn{Pe = v h / D},
##' second order in \eqn{Pe} instead of upwind's first order, so it is small
##' where \eqn{Pe < 1} and approaches upwind's \eqn{|v| h / 2} where drift
##' dominates. It changes the estimates
##' (diffusion in particular) against an upwind fit, so compare fits only under
##' one scheme. A `conf` without `drift_scheme` is fitted with `"upwind"`.
##'
##' Seasonality is specified here rather than in the data. `n_seasons` gives the
##' number of seasons per covariate (`1`, the default, means no seasonality) and
##' is the only setting needed to make a model seasonal: the breakpoints of the
##' seasonal spline basis are derived from it and from the cycle length
##' `period(dat)` when the model is set up, so they never have to be written into
##' `dat` by hand. `seasonal_spline` is filled in from `n_seasons`; it is also
##' used by models that set breakpoints manually via `dat$time_spline`.
##' Whether the *fields* themselves repeat over the cycle (a climatology) is a
##' property of the data, set with `setup_data(seasonal_fields = TRUE)`.
##'
##' `season_basis` sets how the seasonal coefficients change over the cycle:
##' `"block"` (the default) uses one set per season and switches at the season
##' starts, so the preference and the drift jump there; `"linear"` interpolates
##' linearly between the season mids (the coefficients of a season are the
##' preference at its mid) and `"cubic"` uses cyclic cubic B-splines on the same
##' centres, smooth in time. The smooth bases are a tensor product of the
##' covariate spline and a cyclic time spline, with the same parameters as the
##' blocks. They need equal seasons (`n_seasons`, at least 2 for `"linear"` and 4
##' for `"cubic"`) and the KF engine, and apply to the taxis and to a seasonal
##' constant diffusion. [plot_pref_season()] shows the resulting surface over
##' covariate and time of year.
##'
##' `seasonal_dif` is a single logical controlling whether
##' diffusion is estimated season by season, and is **`FALSE` by default** even
##' when a seasonal spline basis is in use: diffusion is a second-moment
##' quantity, so estimating it per season divides the information available per
##' season and is easily traded off against a seasonal taxis acting on the same
##' covariate. Taxis remains season-specific. See [default_map()]
##' for how these settings translate into fixed and estimated coefficients.
##'
##' The movement model has a diffusion (undirected movement) and an advection
##' (directed movement, the drift), and the advection is the sum of the taxis,
##' the transport by flow fields and a constant drift. The fields of the data,
##' covariates (scalar fields) and flow fields (vector fields; see
##' [setup_data()]), are assigned to these components by name:
##' \describe{
##'   \item{`taxis`}{Covariates whose preference functions (`alpha`, one
##'     column per covariate) drive the directed movement up the preference
##'     gradient. Default: all covariates.}
##'   \item{`diffusion`}{Covariates whose preference functions (`beta`, one
##'     column per covariate) make up the log diffusion. Default: all covariates.
##'     With `character(0)` the diffusion is constant (a single coefficient).}
##'   \item{`transport`}{Flow fields (e.g. currents or wind, see
##'     [prep_flow()]) that carry the animals, each with an entrainment
##'     coefficient (`gamma`). Default: all flow fields.}
##' }
##' A covariate can have both of its roles, one of them, or none. Use
##' `character(0)` to switch a component off, e.g. `conf$taxis <- character(0)`
##' for a model without taxis; assigning `NULL` removes the entry, which
##' [check_conf()] then restores to the default. Since the roles live in the
##' configuration, the same data object can be fitted with different roles,
##' e.g. temperature in the taxis only versus in taxis and diffusion. The
##' parameters ([default_par()]) and the map ([default_map()]) are sized from
##' the roles, so build them after setting the roles.
##'
##' Each flow field contributes `gamma * (u, v)` with an estimated
##' entrainment coefficient `gamma`:
##' \describe{
##'   \item{`transport_gamma`}{`"shared"` (default): one coefficient per field, acting
##'     on both components alike, so the direction of the field is kept.
##'     `"xy"`: separate coefficients for the x and y components; these depend
##'     on the orientation of the grid.}
##'   \item{`drift_const`}{`FALSE` (default). `TRUE` adds an estimated constant
##'     drift (x, y) that needs no field, e.g. a persistent migration direction.
##'     It can be combined with flow fields or used on its own
##'     (`transport = character(0)`).}
##'   \item{`n_seasons_transport`}{Number of seasons of the transport coefficients
##'     (and of the constant drift), `1` by default. Values above 1 need a
##'     seasonal period, as for `n_seasons`.}
##' }
##'
##' `engine` selects the estimation engine by name: `"kf"` (the default) is the
##' Kalman filter, continuous in space and discrete in time, `"ctmc"` the
##' continuous-time Markov chain, discrete in space and continuous in time. The
##' numbers `1` (`"kf"`) and `2` (`"ctmc"`) are accepted as aliases and
##' normalised to the names by [check_conf()].
##'
##' Observation uncertainty is **off by default**
##' (`obs_var_type = c("none", "none", "none")`), meaning tag locations are
##' treated as exact. The three elements are the tag types in the order
##' data-storage, mark-resight, mark-recapture, and each is one of
##' \describe{
##'   \item{`"none"`}{locations are exact (default);}
##'   \item{`"all_but_last"`}{estimate the observation variance for all but the
##'     last observation of each tag;}
##'   \item{`"all"`}{estimate it for every observation;}
##'   \item{`"data"`}{fix it to the `sdx` and `sdy` columns of the tags.}
##' }
##' For example, to estimate the observation variance of data-storage tags:
##' `conf$obs_var_type[1] <- "all_but_last"`. The numbers `0:3` are accepted
##' as aliases in the same order and normalised to the names by [check_conf()].
##' All three tag types are supported: for mark-recapture tags
##' (`obs_var_type[3]`) the term absorbs the error in the reported recapture
##' position. Note that `"all_but_last"` and `"all"` coincide for a tag with
##' only two observations if `do_update` is `FALSE` for that type, since nothing
##' is conditioned on in between.
##'
##' `kf_boundary` controls what the Kalman filter (`engine = 1`) does when a
##' predicted position leaves the covariate field, which is only defined between
##' the outermost cell centres. With `"clamp"` (the default) the position is held
##' at the edge of the field. With `"none"` the likelihood becomes `NaN`, which
##' typically makes the optimizer stall close to the starting values ("false
##' convergence"); mark-recapture tags are most affected, because their predicted
##' track is not updated between release and recapture. As long as no position
##' leaves the field, both settings give the same likelihood. If positions are
##' still held at the edge at the estimates, [admove()] warns: the fit then
##' depends on the boundary treatment, which usually points to an unrealistic
##' taxis or flow field near the edge. The CTMC engine is not affected.
##'
##' `min_dt` is the largest time step, in the time unit of the data. Both
##' engines step every tag on a time grid whose cut points are its observation
##' times and the slice boundaries of the time-varying fields (covariates,
##' flow fields, seasons), so that no step spans two slices; each segment
##' is split into equal steps of at most `min_dt`. The CTMC needs no further
##' steps: its matrix exponential is exact within a slice, so by default
##' (`NULL`) it has none, and a number only adds cost. The Kalman filter moves
##' its predicted mean with a Heun (trapezoid) step of the drift and the
##' diffusion, so its likelihood depends on the step; by default the step is
##' 1/8 of the shortest field slice (0.125 for monthly fields in months), with
##' static fields \eqn{h^2 / (8 D_0)} (the time over which a typical
##' displacement spreads over half a grid cell \eqn{h}, with \eqn{D_0} the
##' starting diffusion of [default_par()]), and without any drift no sub-steps.
##' [admove()] checks the step at the estimates: the gap between the Euler and
##' the Heun step, accumulated between observations, estimates the step error,
##' and it warns when that exceeds 0.5 predicted standard deviations at an
##' observation, suggesting a smaller `min_dt`; the per-tag values are in
##' `fit$kf_step`. A number in `conf$min_dt` fixes the step (`Inf`: no
##' sub-steps); a number in `dat$min_dt` takes precedence over the default.
##'
##' The smooth used for the habitat preference functions is selected by
##' `conf$smooth_method`. All options interpolate the knot values exactly; the
##' first two are the same natural cubic spline — piecewise cubic, twice
##' continuously differentiable, with local support and **linear extrapolation**
##' beyond the outer knots (robust in the covariate tails) — and agree to
##' machine precision.
##' * `"rtmb"` (default) — the spline evaluated by `RTMB::splinefun()`. Its cost
##'   does not grow with the number of knots, so it is the faster choice for
##'   models with many knots.
##' * `"natural"` — the same spline written out in a truncated-power basis in
##'   plain R, using no automatic-differentiation atomic. Marginally faster for
##'   very few knots, and useful as a cross-check.
##' * `"poly"` — a single global interpolating polynomial of degree
##'   `nknots - 1`; prone to oscillation and unbounded extrapolation.
##'
##' The entries `use_effort`, `conditioning`, `effort_link`, `use_trend`,
##' `max_time_tagged`, `detection_bin` and `detection_bin_origin` belong to an
##' experimental module (requires `options(admove.experimental = TRUE)`) and
##' have no effect without it.
##'
##' @return
##' A named list of default model configuration settings.
##'
##' @examples
##' conf <- default_conf(skjepo$sim$dat)
##'
##' ## four seasons per year for every covariate
##' conf <- default_conf(skjepo$sim$dat, n_seasons = 4)
##'
##' @export
default_conf <- function(dat, n_seasons = 1, verbose = TRUE) {

  flag_dtags <- !is.null(dat$tags) && any(dat$tags$tag_type == "d")
  flag_stags <- !is.null(dat$tags) && any(dat$tags$tag_type == "s")
  flag_ctags <- !is.null(dat$tags) && any(dat$tags$tag_type == "c")

  conf <- list()

  ## Flags
  conf$use_ctags <- flag_ctags
  conf$use_dtags <- flag_dtags
  conf$use_stags <- flag_stags

  ## Roles of the fields of the data (setup_data(fields = )), by name: scalar
  ## fields carry the taxis and the diffusion, flow fields the transport.
  ## character(0) switches a component off (diffusion: constant).
  .check_field_names(dat)
  conf$taxis <- as.character(names(dat$cov))
  conf$diffusion <- as.character(names(dat$cov))
  conf$transport <- as.character(names(dat$flow))

  ## Transport (see ?prep_flow): "shared" = one entrainment coefficient per
  ## field, "xy" = separate x and y coefficients; drift_const = estimate a constant
  ## drift; n_seasons_transport = seasons of the transport coefficients
  conf$transport_gamma <- "shared"
  conf$drift_const <- FALSE
  conf$n_seasons_transport <- 1L

  ## Observation uncertainty (per tag type: dtags, stags, ctags)
  ## "none"         = not estimated (default; treat locations as exact)
  ## "all_but_last" = estimated for all but the last observation of a tag
  ## "all"          = estimated for every observation
  ## "data"         = fixed to imported values (tag$sdx, tag$sdy)
  ## Enable estimation via conf$obs_var_type[1] <- "all_but_last" (dtags) etc.
  ## The numbers 0:3 are accepted as aliases, in the same order.
  conf$obs_var_type <- rep("none", 3)

  ## CTMC/KF updating
  ## 0 = no updating (default for ctags)
  ## 1 = updating (default for d and stags)
  conf$do_update <- c(TRUE, TRUE, FALSE)

  ## Estimation engine: "kf" (Kalman filter) or "ctmc" (continuous-time Markov
  ## chain); 1 and 2 are accepted as aliases
  conf$engine <- "kf"

  ## CTMC matrix-exponential method (see .check_ctmc_method())
  ## "expav" = RTMB::expAv with uniformization (default)
  ## "expm"  = Matrix::expm
  ## Do not make "expm" the default again: RTMB has no expm atomic, so
  ## Matrix::expm() tapes the whole dense algorithm and the tape grows without
  ## bound. See dev/code_notes.org, "Why =expav= is the default".
  conf$ctmc_method <- "expav"

  ## Cap on the uniformization terms per "expav" step (NULL = RTMB's 2e9). Set
  ## with list(NULL): conf$ctmc_nmax <- NULL would drop the element.
  conf["ctmc_nmax"] <- list(NULL)

  ## CTMC time lattice and release-event grouping
  ## "auto"  = lattice aligned to the covariate/spline slice boundaries, and
  ##           tags that are never updated share one forward pass per release
  ##           event (default)
  ## "align" = aligned lattice, one pass per tag. Only for bisecting a
  ##           discrepancy: it isolates the lattice from the grouping.
  ## "off"   = the per-tag lattice anchored at each tag's own release. Steps
  ##           can then span two
  ##           covariate slices and are evaluated with the slice their start
  ##           falls in, so "off" and "align" differ; see
  ##           dev/code_notes.org, "The aligned CTMC lattice".
  conf$ctmc_groups <- "auto"

  ## KF release groups: tags released together (same position and time) that
  ## are never updated share one forecast path (see ?default_conf)
  ## "auto" = group (default); "off" = one pass per tag
  conf$kf_groups <- "auto"

  ## Discretisation of the drift term (taxis + transport + constant drift) in the generator
  ## "upwind"  = first-order upstream; rates always >= 0, but pos(v)
  ##             kinks the nll where the drift changes sign, which can stall
  ##             nlminb at the optimum of a hump-shaped preference.
  ## "central" = central difference; smooth in alpha, but off-diagonal rates
  ##             turn negative when drift dominates diffusion (grid-Peclet > 2),
  ##             an invalid generator. See dev/code_notes.org, "Generator drift
  ##             scheme".
  ## "sg"      = Scharfetter-Gummel (default): rates always >= 0 and smooth in
  ##             the drift; central at small grid-Peclet, upwind at large.
  ## A conf without drift_scheme still means "upwind" (fill_inst_mat()).
  conf$drift_scheme <- "sg"

  ## Seasonality (no seasonality by default)
  if (!is.null(dat$cov)) {
    ncov <- length(dat$cov)
  } else {
    ncov <- 1
  }

  ## Number of seasons per covariate. 1 = no seasonality. The breakpoints of the
  ## seasonal spline basis are derived from this and from period(dat), so the
  ## seasonal structure of the model lives in conf (whether the fields
  ## repeat is data: setup_data(seasonal_fields = )).
  conf$n_seasons <- .expand_n_seasons(n_seasons, ncov)

  conf$seasonal_spline <- conf$n_seasons > 1L

  if (any(conf$n_seasons > 1L)) {
    ## fail here rather than deep inside the likelihood
    .require_period(dat, conf$n_seasons)
  }

  ## Seasonal diffusion
  ## FALSE = diffusion spline coefficients are shared across seasons (default),
  ##         so only the taxis and flow fields vary seasonally.
  ## TRUE  = diffusion spline coefficients are estimated separately per season.
  ## Diffusion is a second-moment quantity, so splitting it by season divides
  ## the information available per season and is easily traded off against a
  ## seasonal taxis acting on the same covariate. It is therefore opt-in, even
  ## when conf$seasonal_spline enables a seasonal basis.
  conf$seasonal_dif <- FALSE

  ## Season basis: how the seasonal coefficients vary over the cycle
  ## "block"  = one coefficient set per season, switched at the season starts
  ##            (default; the drift jumps at each start)
  ## "linear" = cyclic hat functions centred at the season mids: the
  ##            coefficients are interpolated linearly between the mids
  ## "cubic"  = cyclic cubic B-splines on the same centres (smooth in time)
  ## The smooth bases are a tensor product of the covariate spline and a
  ## cyclic time spline; see dev/code_notes.org, "Smooth seasonal basis".
  conf$season_basis <- "block"

  ## Smooth used for the habitat preference functions
  ## "rtmb"    = natural cubic spline via RTMB::splinefun (default).
  ## "natural" = the same spline written out in plain R (.natural_spline_fun);
  ##             agrees with "rtmb" to machine precision.
  ## "poly"    = single global interpolating polynomial.
  conf$smooth_method <- "rtmb"

  ## Kalman filter: predicted positions that leave the covariate field
  ## "clamp" = hold them at the edge of the field (default)
  ## "none"  = no treatment; the likelihood is NaN once a position leaves the
  ##           field
  conf$kf_boundary <- "clamp"

  ## Effort module
  ## use_effort      = account for capture effort, mortality, tag loss and reporting
  ## conditioning    = "release" (all released tags) or "recapture" (recovered tags only)
  ## effort_link     = link between effort and capture rate per effort type
  ## use_trend       = log-linear trend in capture efficiency per effort type
  ## max_time_tagged = longest time a tag can stay at large
  ne <- length(dat$effort)
  conf$use_effort <- ne > 0
  conf$conditioning <- "release"
  conf$effort_link <- rep("linear", ne)
  conf$use_trend <- rep(FALSE, ne)
  conf$max_time_tagged <- Inf
  ## detection_bin = NULL: timed detections; a width: detected yes/no per
  ## detector and bin (see .ctmc_tag_pass_binned())
  conf["detection_bin"] <- list(NULL)
  conf$detection_bin_origin <- 0

  ## Largest time step, in the time unit of the data. NULL (default) =
  ## dat$min_dt if set (scripts set it there), else automatic: KF 1/8 of the
  ## shortest field slice (static fields h^2 / (8 D0)), CTMC no sub-steps.
  ## A number fixes it. See R/step.R and dev/code_notes.org, "Time steps".
  ## With list(NULL): conf$min_dt <- NULL would drop it.
  conf["min_dt"] <- list(NULL)

  conf
}


##' Check and complete a model configuration list
##'
##' @description
##' Checks whether a configuration list contains all required settings for
##' \code{admove}. Missing settings are filled in from [default_conf()].
##'
##' @param conf An optional configuration list. If \code{NULL}, the default
##'   configuration generated by [default_conf()] is returned.
##' @param dat A data list containing model input data, as produced by
##'   [setup_data()].
##' @param verbose Logical; if \code{TRUE}, informative messages are printed
##'   when missing settings are added or when default settings are used.
##'
##' @details
##' The function compares the user-supplied configuration list with the default
##' configuration produced by [default_conf()]. Any missing named entries are
##' added, while existing entries in \code{conf} are preserved unchanged.
##'
##' This function does not validate whether supplied configuration values are
##' internally consistent; it only ensures that all required settings are
##' present.
##'
##' @return
##' A named configuration list containing all required settings.
##'
##' @examples
##' ## no taxis: diffusion (and transport, if the data have a flow field) only
##' conf <- list(taxis = character(0))
##' conf <- check_conf(conf, skjepo$sim$dat)
##'
##' @export
check_conf <- function(conf = NULL, dat, verbose = TRUE) {

  conf_default <- default_conf(dat = dat, verbose = FALSE)

  ## If no configuration was supplied, return the defaults
  if (is.null(conf)) {
    if (verbose) {
      message("No configuration list provided, using default settings.")
    }
    return(conf_default)
  }

  ## Check input
  if (!is.list(conf)) {
    stop("'conf' must be a list or NULL.", call. = FALSE)
  }
  if ("seasonal_cov" %in% names(conf)) {
    stop("'conf$seasonal_cov' is no longer used: set it in the data with ",
         "setup_data(..., seasonal_fields = TRUE), which also needs it for the ",
         "default knots.", call. = FALSE)
  }
  .check_old_role_flags(conf)

  ## Fill in missing settings
  missing_names <- setdiff(names(conf_default), names(conf))

  if (length(missing_names) > 0) {
    for (nm in missing_names) {
      conf[[nm]] <- conf_default[[nm]]
    }

    if (verbose) {
      message(
        "Added missing configuration setting(s): ",
        paste(missing_names, collapse = ", ")
      )
    }
  }

  conf <- .check_seasonal_lengths(conf, dat)

  if (!is.null(conf$n_seasons)) {
    ncov <- if (!is.null(dat$cov)) length(dat$cov) else 1L
    conf$n_seasons <- .expand_n_seasons(conf$n_seasons, ncov)
    if (any(conf$n_seasons > 1L)) .require_period(dat, conf$n_seasons)
  }

  if (!is.null(conf$seasonal_dif) &&
        (length(conf$seasonal_dif) != 1L ||
           !is.logical(conf$seasonal_dif) ||
           is.na(conf$seasonal_dif))) {
    stop("'conf$seasonal_dif' must be a single TRUE or FALSE.", call. = FALSE)
  }

  .check_season_basis(conf, dat)

  if (!is.character(conf$transport_gamma) || length(conf$transport_gamma) != 1L ||
        !conf$transport_gamma %in% c("shared", "xy")) {
    stop("'conf$transport_gamma' must be either \"shared\" or \"xy\".", call. = FALSE)
  }
  v <- conf$drift_const
  if (length(v) != 1L || !is.logical(v) || is.na(v)) {
    stop("'conf$drift_const' must be a single TRUE or FALSE.", call. = FALSE)
  }
  .roles(dat, conf)
  conf$n_seasons_transport <- .check_n_seasons_values(conf$n_seasons_transport,
                                                "conf$n_seasons_transport")
  if (length(conf$n_seasons_transport) != 1L) {
    stop("'conf$n_seasons_transport' must be a single number.", call. = FALSE)
  }
  if (conf$n_seasons_transport > 1L) .require_period(dat, conf$n_seasons_transport)
  conf <- .transport_conf(conf, dat, verbose)

  if (!is.null(conf$drift_scheme) &&
        !(is.character(conf$drift_scheme) && length(conf$drift_scheme) == 1L &&
            conf$drift_scheme %in% c("upwind", "central", "sg"))) {
    stop("'conf$drift_scheme' must be one of \"upwind\", \"central\" or \"sg\", not ",
         deparse(conf$drift_scheme), ".", call. = FALSE)
  }

  conf <- .check_effort_conf(conf, dat)

  ## Validate the preference smooth method
  if (!is.character(conf$smooth_method) || length(conf$smooth_method) != 1L ||
        !conf$smooth_method %in% c("rtmb", "natural", "poly")) {
    stop("'conf$smooth_method' must be one of \"rtmb\", \"natural\" or \"poly\".",
         call. = FALSE)
  }

  ## Validate the CTMC lattice / grouping mode
  if (!is.character(conf$ctmc_groups) || length(conf$ctmc_groups) != 1L ||
        !conf$ctmc_groups %in% c("auto", "align", "off")) {
    stop("'conf$ctmc_groups' must be one of \"auto\", \"align\" or \"off\".",
         call. = FALSE)
  }

  ## Validate the KF grouping mode
  .check_kf_groups(conf$kf_groups)

  ## engine and observation-variance types are configured by name; numbers are
  ## accepted and normalised here, so everything downstream sees the names
  conf$engine <- .get_engine_name(conf$engine)
  conf$obs_var_type <- .get_obs_var_type_name(conf$obs_var_type)

  .check_ctmc_method(conf$ctmc_method)
  .check_ctmc_nmax(conf$ctmc_nmax)

  if (!is.character(conf$kf_boundary) || length(conf$kf_boundary) != 1L ||
        !conf$kf_boundary %in% c("clamp", "none")) {
    stop("'conf$kf_boundary' must be either \"clamp\" or \"none\".",
         call. = FALSE)
  }
  .check_min_dt(conf$min_dt)

  ## mark-recapture tags carry a single displacement per tag, whose variance
  ## the observation error and diffusion both explain; without other tag types
  ## the two cannot be separated
  tag_types <- if (!is.null(dat$tags)) unique(as.character(dat$tags$tag_type)) else character(0)
  if (length(conf$obs_var_type) >= 3L &&
        conf$obs_var_type[3] %in% c("all_but_last", "all") &&
        identical(tag_types, "c")) {
    warning("Observation error is estimated for mark-recapture tags ",
            "(conf$obs_var_type[3] = \"", conf$obs_var_type[3],
            "\"), but the data contain only mark-recapture tags. ",
            "It cannot be separated from diffusion without archival or mark-resight tags; ",
            "consider conf$obs_var_type[3] <- \"none\".",
            call. = FALSE)
  }

  conf
}

##' Set the number of seasons of a model configuration
##'
##' @description
##' Makes a model seasonal by setting the number of seasons per covariate in a
##' configuration list. This is the only step needed to turn a fitted model
##' seasonal: the breakpoints of the seasonal spline basis are derived from the
##' number of seasons and the cycle length \code{period(dat)} when the model is
##' set up, so the data list never has to be edited.
##'
##' @param conf A configuration list, as produced by [default_conf()].
##' @param dat A data list containing model input data, as produced by
##'   [setup_data()]. Used to look up the fields and the seasonal period.
##' @param n Number of seasons, as a single number or one value per selected
##'   field. \code{1} switches seasonality off again.
##' @param fields Covariates to apply \code{n} to, given as names or indices
##'   into \code{dat$cov}. If \code{NULL} (the default), \code{n} is applied to
##'   all covariates.
##' @param verbose Logical; if \code{TRUE}, a summary of the resulting seasonal
##'   structure is printed.
##'
##' @details
##' Seasons are equal divisions of the cycle, anchored at the time origin of
##' \code{dat}: with \code{n = 4} and a period of 12 months, the seasons run
##' \code{[0, 3)}, \code{[3, 6)}, \code{[6, 9)} and \code{[9, 12)} months after
##' the origin. The cycle length must be set on the data beforehand, e.g. through
##' \code{create_tref(period = 12)} or \code{period(dat) <- 12}.
##'
##' Seasonality of the *fields* is a separate question, set in the
##' data with \code{setup_data(seasonal_fields = TRUE)} when a field is a
##' climatology that should repeat every cycle, rather than a time series
##' covering the whole study period.
##'
##' Diffusion stays constant across seasons unless \code{conf$seasonal_dif} is
##' set to \code{TRUE}; see [default_map()].
##'
##' @return
##' The configuration list with \code{n_seasons} and \code{seasonal_spline}
##' updated.
##'
##' @examples
##' dat <- skjepo$sim$dat
##' period(dat) <- 12
##' conf <- set_seasons(default_conf(dat), dat, n = 4)
##'
##' @export
set_seasons <- function(conf, dat, n, fields = NULL, verbose = TRUE) {

  if (!is.list(conf)) stop("'conf' must be a configuration list.", call. = FALSE)

  ncov <- if (!is.null(dat$cov)) length(dat$cov) else 1L
  cov_names <- names(dat$cov)

  if (is.null(fields)) {
    idx <- seq_len(ncov)
  } else if (is.character(fields)) {
    idx <- match(fields, cov_names)
    if (anyNA(idx)) {
      stop("Unknown covariate(s): ", paste(fields[is.na(idx)], collapse = ", "),
           if (!is.null(cov_names)) paste0(". Available: ", paste(cov_names, collapse = ", ")),
           call. = FALSE)
    }
  } else {
    idx <- as.integer(fields)
    if (anyNA(idx) || any(idx < 1L) || any(idx > ncov)) {
      stop("'fields' must index the covariates 1:", ncov, ".", call. = FALSE)
    }
  }

  n <- .check_n_seasons_values(n, "n")
  if (length(n) == 1L) n <- rep(n, length(idx))
  if (length(n) != length(idx)) {
    stop("'n' has length ", length(n), " but ", length(idx),
         " field(s) were selected. Supply a single value or one per field.",
         call. = FALSE)
  }

  ns <- .expand_n_seasons(conf$n_seasons, ncov)
  ns[idx] <- n
  conf$n_seasons <- ns

  ## n > 1 drives the basis; n == 1 keeps a manually specified one, if any
  ss <- .expand_seasonal_spline(conf$seasonal_spline, ncov)
  conf$seasonal_spline <- ifelse(ns > 1L, TRUE, ss & .has_manual_breaks(dat, ncov))

  if (any(ns > 1L)) .require_period(dat, ns)

  if (isTRUE(verbose)) {
    per <- .get_period(dat)
    lab <- if (!is.null(cov_names)) cov_names else paste0("cov ", seq_len(ncov))
    sel <- ns > 1L
    if (!any(sel)) {
      message("Seasonality switched off for all fields.")
    } else {
      message("Seasonal cycle of ", signif(per, 6), " ",
              tryCatch(units_time(dat), error = function(e) ""),
              " split into: ",
              paste0(lab[sel], ": ", ns[sel], " seasons", collapse = ", "), ".")
    }
  }

  conf
}


## Internal functions ---------------------------------------------------------------

## Validate a number-of-seasons specification without knowing the covariates yet
.check_n_seasons_values <- function(n, nm = "conf$n_seasons") {
  if (!is.numeric(n) || length(n) < 1L || any(!is.finite(n))) {
    stop("'", nm, "' must be one or more finite numbers.", call. = FALSE)
  }
  if (any(n < 1) || any(abs(n - round(n)) > 1e-8)) {
    stop("'", nm, "' must be whole numbers >= 1 (1 means no seasonality).",
         call. = FALSE)
  }
  as.integer(round(n))
}

## Recycle a number-of-seasons specification to one value per covariate
.expand_n_seasons <- function(n, ncov) {
  if (is.null(n)) return(rep(1L, ncov))
  n <- .check_n_seasons_values(n)
  if (length(n) == 1L) return(rep(n, ncov))
  if (length(n) != ncov) {
    stop("'conf$n_seasons' has length ", length(n), " but there ",
         if (ncov == 1L) "is 1 covariate" else paste0("are ", ncov, " covariates"),
         ". Supply a single value (recycled to all covariates) or one value per covariate.",
         call. = FALSE)
  }
  n
}

.expand_seasonal_spline <- function(v, ncov) {
  if (is.null(v)) return(rep(FALSE, ncov))
  if (length(v) == 1L) return(rep(as.logical(v), ncov))
  as.logical(v)
}

## Covariates whose spline breakpoints were written into dat by hand
.has_manual_breaks <- function(dat, ncov) {
  ts <- dat$time_spline
  if (is.null(ts) || length(ts) != ncov) return(rep(FALSE, ncov))
  vapply(ts, function(x) length(x) > 1L && !isTRUE(attr(x, "seasonal")),
         logical(1L))
}

## Seasonal cycle length of a data list, or NULL when none is defined
.get_period <- function(dat) {
  per <- tryCatch(period(dat), error = function(e) NULL)
  if (is.null(per) || length(per) != 1L) per <- dat$period
  if (is.null(per) || length(per) != 1L || !is.numeric(per) ||
        is.na(per) || !is.finite(per) || per <= 0) {
    return(NULL)
  }
  as.numeric(per)
}

.require_period <- function(dat, n_seasons) {
  per <- .get_period(dat)
  if (!is.null(per)) return(invisible(per))
  stop("A seasonal model was requested (n_seasons = ",
       paste(n_seasons, collapse = ", "),
       ") but no seasonal cycle length is defined for the data. Set one before ",
       "configuring the model, e.g. period(dat) <- 12 for monthly time units ",
       "with an annual cycle, or create_tref(..., period = 12) when preparing ",
       "the inputs.", call. = FALSE)
}

## conf$season_basis: a known basis; a smooth one needs equal seasons from
## conf$n_seasons (not manual breakpoints), enough seasons for its support,
## and the KF engine (the CTMC caches its generator per season block).
.check_season_basis <- function(conf, dat) {
  b <- conf$season_basis
  if (is.null(b)) return(invisible(NULL))
  if (!is.character(b) || length(b) != 1L || !b %in% .season_bases) {
    stop("'conf$season_basis' must be one of ",
         paste0("\"", .season_bases, "\"", collapse = ", "), ".", call. = FALSE)
  }
  if (b == "block") return(invisible(NULL))
  ncov <- if (!is.null(dat$cov)) length(dat$cov) else 1L
  ns <- .expand_n_seasons(conf$n_seasons, ncov)
  ss <- .expand_seasonal_spline(conf$seasonal_spline, ncov)
  if (any(ss & ns <= 1L)) {
    stop("conf$season_basis = \"", b, "\" needs the seasons to be set with ",
         "conf$n_seasons (equal seasons), not by manual breakpoints in ",
         "dat$time_spline.", call. = FALSE)
  }
  nmin <- .season_min_n(b)
  if (any(ns > 1L & ns < nmin)) {
    stop("conf$season_basis = \"", b, "\" needs at least ", nmin,
         " seasons (conf$n_seasons).", call. = FALSE)
  }
  if (any(ns > 1L) && .get_engine_name(conf$engine) != "kf") {
    stop("conf$season_basis = \"", b, "\" is only implemented for the KF ",
         "engine (conf$engine = \"kf\"); use \"block\" with the CTMC.",
         call. = FALSE)
  }
  invisible(NULL)
}

## Breakpoints of n equal seasons, as phases within the cycle starting at 0
.season_breaks <- function(period, n) {
  br <- (seq_len(n) - 1L) * period / n
  attr(br, "seasonal") <- TRUE
  br
}

## Derive the spline breakpoints implied by conf$n_seasons.
##
## Seasonality is specified in conf, in seasons rather than in time units, so
## that it survives changes of time origin and time unit and so that the same
## data list can be fitted with different seasonal structures. This translates
## that specification into the dat$time_spline breakpoints the likelihood
## indexes, and marks them as phases within the cycle rather than absolute
## times (see .shift_time_values()). It is idempotent: re-resolving an already
## resolved data list is a no-op.
.resolve_seasons <- function(dat, conf) {

  ncov <- if (!is.null(dat$cov)) length(dat$cov) else 1L
  ns <- .expand_n_seasons(conf$n_seasons, ncov)
  ss <- .expand_seasonal_spline(conf$seasonal_spline, ncov)

  if (any(ns > 1L)) {
    per <- .require_period(dat, ns)

    if (is.null(dat$time_spline) || length(dat$time_spline) != ncov) {
      dat$time_spline <- rep(list(0), ncov)
    }

    for (i in seq_len(ncov)) {
      if (ns[i] <= 1L) next
      old <- dat$time_spline[[i]]
      if (length(old) > 1L && !isTRUE(attr(old, "seasonal"))) {
        warning("Covariate ", i, " has manual breakpoints in dat$time_spline ",
                "and conf$n_seasons[", i, "] = ", ns[i],
                "; the configuration takes precedence and the manual ",
                "breakpoints are replaced.", call. = FALSE)
      }
      dat$time_spline[[i]] <- .season_breaks(per, ns[i])
      ss[i] <- TRUE
    }
  }

  ## Mark manually specified seasonal breakpoints too, so that they are also
  ## treated as phases rather than absolute times.
  if (!is.null(dat$time_spline) && length(dat$time_spline) == ncov) {
    for (i in seq_len(ncov)) {
      if (isTRUE(ss[i])) attr(dat$time_spline[[i]], "seasonal") <- TRUE
    }
  }

  conf$n_seasons <- ns
  conf$seasonal_spline <- ss

  list(dat = dat, conf = conf)
}

.check_seasonal_lengths <- function(conf, dat) {
  ncov <- if (!is.null(dat$cov)) length(dat$cov) else 1L
  for (nm in "seasonal_spline") {
    v <- conf[[nm]]
    if (is.null(v)) next
    if (length(v) == 1L) {
      conf[[nm]] <- rep(v, ncov)
    } else if (length(v) != ncov) {
      stop("'conf$", nm, "' has length ", length(v), " but there ",
           if (ncov == 1L) "is 1 covariate" else paste0("are ", ncov, " covariates"),
           ". Supply a single value (recycled to all covariates) or one logical value per covariate.",
           call. = FALSE)
    }
  }
  conf
}


## Matrix-exponential method of the CTMC engine: "expm" = Matrix::expm(),
## "expav" = RTMB::expAv() with uniformization. expAv() without uniformization
## is not offered: it runs a fixed number of series terms (Nmax, 2e9 by
## default), and with a small Nmax the plain series is numerically unstable for
## stiff generators.
.check_ctmc_method <- function(ctmc_method) {

  if (is.null(ctmc_method)) return(invisible(NULL))

  ## Numbers are rejected with the matching string rather than remapped: a
  ## number in a script is ambiguous and would silently change the method.
  if (is.numeric(ctmc_method)) {
    was <- .ctmc_method_from_number(ctmc_method)
    stop("'ctmc_method' is now given as a string: \"expm\" (Matrix::expm) or ",
         "\"expav\" (RTMB::expAv with uniformization). The old numbering was ",
         "0 = \"expm\" and 1 = \"expav\", so replace ", deparse(ctmc_method),
         if (is.na(was)) " with one of those two." else
           paste0(" with ", deparse(was), "."),
         call. = FALSE)
  }

  if (!is.character(ctmc_method) || length(ctmc_method) != 1L ||
        is.na(ctmc_method) || !ctmc_method %in% c("expm", "expav")) {
    stop("'ctmc_method' must be either \"expm\" (Matrix::expm) or \"expav\" ",
         "(RTMB::expAv with uniformization), not ", deparse(ctmc_method), ".",
         call. = FALSE)
  }

  invisible(NULL)
}


.check_ctmc_nmax <- function(ctmc_nmax) {

  if (is.null(ctmc_nmax)) return(invisible(NULL))
  if (!is.numeric(ctmc_nmax) || length(ctmc_nmax) != 1L ||
        !is.finite(ctmc_nmax) || ctmc_nmax < 1 ||
        ctmc_nmax != round(ctmc_nmax)) {
    stop("'conf$ctmc_nmax' must be NULL or a single positive integer, not ",
         deparse(ctmc_nmax), ".", call. = FALSE)
  }
  return(invisible(NULL))
}


## The string a numeric ctmc_method stands for, for the error message.
.ctmc_method_from_number <- function(x) {
  if (length(x) == 1L && !is.na(x) && x == 0) return("expm")
  if (length(x) == 1L && !is.na(x) && x == 1) return("expav")
  NA_character_
}


## Validate the effort module settings against the data
.check_effort_conf <- function(conf, dat) {

  ne <- length(dat$effort)

  if (!is.logical(conf$use_effort) || length(conf$use_effort) != 1L ||
        is.na(conf$use_effort)) {
    stop("'conf$use_effort' must be a single TRUE or FALSE.", call. = FALSE)
  }
  if (isTRUE(conf$use_effort) && ne == 0) {
    stop("'conf$use_effort' is TRUE but the data have no effort fields. ",
         "Provide them via setup_data(..., effort = prep_effort(...)).", call. = FALSE)
  }
  ## the bins only enter the CTMC likelihood of detection effort: reduced data
  ## fitted as timed detections underestimate q
  if (!is.null(conf[["detection_bin"]])) {
    if (!isTRUE(conf$use_effort)) {
      warning("'conf$detection_bin' is ignored without effort (conf$use_effort = ",
              "FALSE): detections are fitted as timed positions.", call. = FALSE)
    } else if (!identical(.get_engine_name(conf$engine), "ctmc")) {
      warning("'conf$detection_bin' is ignored with the KF engine: binned ",
              "detections need the CTMC (conf$engine = \"ctmc\").", call. = FALSE)
    }
  }
  if (!isTRUE(conf$use_effort)) return(conf)

  if (!is.character(conf$conditioning) || length(conf$conditioning) != 1L ||
        !conf$conditioning %in% c("release", "recapture")) {
    stop("'conf$conditioning' must be either \"release\" or \"recapture\".",
         call. = FALSE)
  }

  if (length(conf$effort_link) == 1L) conf$effort_link <- rep(conf$effort_link, ne)
  if (length(conf$effort_link) != ne) {
    stop("'conf$effort_link' needs one entry per effort type (", ne, ").", call. = FALSE)
  }
  bad <- setdiff(conf$effort_link, names(.effort_links))
  if (length(bad)) {
    stop("Unknown effort link(s): ", paste(bad, collapse = ", "), ". Available: ",
         paste(names(.effort_links), collapse = ", "), ".", call. = FALSE)
  }
  ## detectors: the rate of all detectors is that of the summed field only
  ## with the linear link (see prep_detectors())
  has_det <- !vapply(dat$effort_det, is.null, logical(1))
  if (length(has_det) == ne && any(has_det & conf$effort_link != "linear")) {
    stop("Effort type(s) ", paste(dat$effort_types[has_det & conf$effort_link != "linear"],
                                  collapse = ", "),
         " are detectors (prep_detectors()) and need conf$effort_link = \"linear\".",
         call. = FALSE)
  }

  if (length(conf$use_trend) == 1L) conf$use_trend <- rep(conf$use_trend, ne)
  if (length(conf$use_trend) != ne || !is.logical(conf$use_trend) ||
        anyNA(conf$use_trend)) {
    stop("'conf$use_trend' needs one TRUE/FALSE per effort type (", ne, ").", call. = FALSE)
  }

  if (!is.numeric(conf$max_time_tagged) || length(conf$max_time_tagged) != 1L ||
        is.na(conf$max_time_tagged) || conf$max_time_tagged <= 0) {
    stop("'conf$max_time_tagged' must be a single positive number (or Inf).", call. = FALSE)
  }

  if (!is.null(conf[["detection_bin"]])) {
    b <- conf[["detection_bin"]]
    if (!is.numeric(b) || length(b) != 1L || !is.finite(b) || b <= 0) {
      stop("'conf$detection_bin' must be NULL or a single positive number (the bin ",
           "width in the time unit of the data).", call. = FALSE)
    }
    if (!any(!vapply(dat$effort_det, is.null, logical(1)))) {
      stop("'conf$detection_bin' needs detection effort with detectors ",
           "(prep_detectors()).", call. = FALSE)
    }
  }
  if (is.null(conf$detection_bin_origin)) conf$detection_bin_origin <- 0
  o <- conf$detection_bin_origin
  if (!is.numeric(o) || length(o) != 1L || !is.finite(o)) {
    stop("'conf$detection_bin_origin' must be a single finite number.", call. = FALSE)
  }

  conf
}


.check_kf_groups <- function(x) {
  if (is.null(x)) return(invisible(TRUE))
  if (!is.character(x) || length(x) != 1L || !x %in% c("auto", "off")) {
    stop("'conf$kf_groups' must be \"auto\" or \"off\".", call. = FALSE)
  }
  invisible(TRUE)
}


## Roles ---------------------------------------------------------------------------

## The fields in each role of a configuration, as indices: 'tax' and 'dif' into
## dat$cov (the scalar fields), 'transport' into dat$flow (the flow fields). The
## columns of par$alpha, par$beta and par$gamma follow these, in this order.
## Without diffusion fields the diffusion is constant ('dif_const', one
## coefficient per season) and reads no field. A role missing from
## conf (NULL) takes the default of default_conf(), all fields of its kind.
.roles <- function(dat, conf) {

  .check_old_role_flags(conf)
  .check_field_names(dat)
  cov_nms <- as.character(names(dat$cov))
  adv_nms <- as.character(names(dat$flow))

  pick <- function(nm, avail, kind, other, other_kind, other_role) {
    v <- conf[[nm]]
    if (is.null(v)) return(seq_along(avail))
    if (!is.character(v) || anyNA(v) || anyDuplicated(v)) {
      stop("'conf$", nm, "' must be a character vector of distinct field names ",
           "(character(0) for none).", call. = FALSE)
    }
    idx <- match(v, avail)
    if (anyNA(idx)) {
      bad <- v[is.na(idx)]
      wrong <- bad[bad %in% other]
      stop("Unknown ", kind, "(s) in 'conf$", nm, "': ",
           paste(bad, collapse = ", "), ". ",
           if (length(avail)) paste0("Available: ", paste(avail, collapse = ", "), ".")
           else paste0("The data have no ", kind, "s."),
           if (length(wrong)) paste0(" ", paste0("'", wrong, "'", collapse = ", "),
                                     if (length(wrong) == 1L) " is a " else " are ",
                                     other_kind,
                                     if (length(wrong) == 1L) "" else "s",
                                     "; use ", other_role, "."),
           call. = FALSE)
    }
    idx
  }

  tax <- pick("taxis", cov_nms, "covariate", adv_nms, "flow field",
              "conf$transport")
  dif <- pick("diffusion", cov_nms, "covariate", adv_nms, "flow field",
              "conf$transport")
  transport <- pick("transport", adv_nms, "flow field", cov_nms, "covariate",
                    "conf$taxis or conf$diffusion")

  ## constant diffusion: no field. Its seasons (conf$seasonal_dif) follow the
  ## spline breakpoints of the scalar field with the most seasons ('dif_sea');
  ## only those breakpoints are read, never the field itself.
  dif_const <- length(dif) == 0L
  dif_sea <- integer(0)
  if (dif_const && length(cov_nms) > 0L) {
    ns <- .expand_n_seasons(conf$n_seasons, length(cov_nms))
    dif_sea <- which.max(ns)
  }

  list(tax = tax, dif = dif, dif_const = dif_const, dif_sea = dif_sea,
       transport = transport)
}


## Number of seasons of alpha and beta (their third dimension): the most of
## any field of the role; a constant diffusion has those of its breakpoints.
.role_nsea <- function(dat, roles) {
  nsea <- rep_len(.get_nsea(dat), max(1L, length(dat$cov)))
  sea_dif <- if (roles$dif_const) roles$dif_sea else roles$dif
  list(tax = if (length(roles$tax) > 0L) nsea[roles$tax] else 1L,
       dif = if (length(sea_dif) > 0L) nsea[sea_dif] else 1L)
}


## Knot matrices of the fields in each role. A constant diffusion gets a single
## (undefined) knot, which only sizes par$beta: it is evaluated by
## .make_habi_const(), not through a smooth.
.role_knots <- function(dat, roles) {
  ## a data list without knots (built by hand) gets one undefined knot per field
  kt <- dat$knots_tax
  kd <- dat$knots_dif
  if (is.null(kt)) kt <- matrix(NA_real_, 1L, max(1L, length(dat$cov)))
  if (is.null(kd)) kd <- matrix(NA_real_, 1L, max(1L, length(dat$cov)))
  tax <- kt[, roles$tax, drop = FALSE]
  dif <- if (roles$dif_const) matrix(NA_real_, 1L, 1L) else
    kd[, roles$dif, drop = FALSE]
  list(tax = tax, dif = dif)
}


## Stops on settings admove does not use: conf$use_taxis and
## conf$use_advection (the fields of each component are set by the roles) and
## the adv_* names of the transport settings. A conf$advection must stop here:
## read as the new names it would silently drop the flow fields.
.check_old_role_flags <- function(conf) {
  old <- intersect(c("use_taxis", "use_advection"), names(conf))
  if (length(old) > 0L) {
    stop("'conf$", old[1], "' is no longer used: the fields of each model ",
         "component are set by name in conf$taxis, conf$diffusion and ",
         "conf$transport (see ?default_conf). Use conf$taxis <- character(0) for ",
         "no taxis and conf$transport <- character(0) for no flow field, and ",
         "remove conf$", old[1], ".", call. = FALSE)
  }
  renamed <- c(advection = "transport", adv_gamma = "transport_gamma",
               adv_const = "drift_const", n_seasons_adv = "n_seasons_transport")
  old <- intersect(names(renamed), names(conf))
  if (length(old) > 0L) {
    stop("'conf$", old[1], "' was renamed to 'conf$", renamed[[old[1]]], "' ",
         "(advection now means the whole drift: taxis, transport by flow ",
         "fields and the constant drift; see ?default_conf). Rename ",
         paste0("conf$", old, collapse = ", "), ".", call. = FALSE)
  }
  invisible(NULL)
}


## Stops on par$adv_const, whose name is par$drift_const.
.check_old_par_names <- function(par) {
  if (!is.null(par) && "adv_const" %in% names(par)) {
    stop("'par$adv_const' was renamed to 'par$drift_const' (and likewise in ",
         "'map'). Rebuild 'par' and 'map' with default_par() and default_map(), ",
         "or rename the element.", call. = FALSE)
  }
  invisible(NULL)
}


## The roles refer to the fields by name, which setup_data() always gives them.
## A data object with unnamed scalar fields would get empty default roles
## (no taxis, constant diffusion) without notice, so it stops.
.check_field_names <- function(dat) {
  if (!is.null(dat$adv)) {
    stop("The data object stores its vector fields in 'dat$adv', the layout of ",
         "an earlier version of admove (vector fields are now flow fields, ",
         "'dat$flow'). Rebuild it with setup_data(fields = list(...)), preparing ",
         "the vector fields with prep_flow().", call. = FALSE)
  }
  nms <- names(dat$cov)
  if (length(dat$cov) > 0L && (is.null(nms) || any(is.na(nms) | !nzchar(nms)))) {
    stop("The covariates (scalar fields) of the data have no names, so the ",
         "model cannot refer to them (conf$taxis, conf$diffusion). The data ",
         "object was ",
         "probably built by an older version of admove: rebuild it with ",
         "setup_data(fields = list(<name> = <field>, ...)).", call. = FALSE)
  }
  invisible(NULL)
}


## Names of the fields in a role ("tax", "dif", "transport") of a fit or simulation;
## character(0) for none (a constant diffusion has none).
.role_field_names <- function(x, role) {
  r <- .roles(x$dat, x$conf)
  nms <- if (role == "transport") names(x$dat$flow) else names(x$dat$cov)
  as.character(nms[r[[role]]])
}
