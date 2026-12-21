
## Main functions ----------------------------------------------------------------------

##' Fit an admove movement model
##'
##' @description
##' Fits the \code{admove} movement model to tagging data to estimate movement
##' processes and, where applicable, habitat preference and transport by flow
##' fields.
##' The model supports different types of tagging data and can be fitted using
##' either a Kalman filter (continuous space, discrete time) or a continuous-time
##' Markov chain (CTMC; discrete space, continuous time) formulation.
##'
##' @param dat A data list containing model input data, as produced by
##'   [setup_data()].
##' @param conf An optional configuration list, typically created by
##'   [default_conf()]. If \code{NULL}, a default configuration is generated
##'   from \code{dat}.
##' @param par An optional named list of initial parameter values, typically
##'   created by [default_par()]. If \code{NULL}, default initial values are
##'   generated from \code{dat} and \code{conf}.
##' @param map An optional parameter map, typically created by [default_map()].
##'   If \code{NULL}, a default map is generated from \code{dat}, \code{conf},
##'   and \code{par}.
##' @param engine Optional override of \code{conf$engine}: \code{"kf"} for the
##'   Kalman filter or \code{"ctmc"} for the CTMC formulation (the numbers
##'   \code{1} and \code{2} are accepted as aliases). If \code{NULL}, the value
##'   in \code{conf} is used.
##' @param run Logical; if \code{TRUE} (default), the model is optimized. If
##'   \code{FALSE}, only the RTMB objective object is constructed and returned.
##' @param lower Optional lower bounds for optimization: a named list with
##'   one element per bounded parameter, either an array of the parameter's
##'   shape or a single value for all of its elements, e.g.
##'   \code{list(beta = log(1e-5))}. Parameters not named are unbounded. If
##'   several elements share one estimated value through the \code{map}, the
##'   tightest of their bounds applies. An estimate on a finite bound fails the
##'   \code{bounds} convergence check (see [summarise_fit()]).
##' @param upper Optional upper bounds for optimization, as \code{lower}.
##' @param rel_tol Relative convergence tolerance passed to [stats::nlminb()].
##'   Default is \code{1e-10}. \code{control$rel.tol} takes precedence.
##' @param grad_tol Convergence tolerance on the gradient: one of the
##'   convergence checks passes when the largest absolute gradient component at
##'   the estimates is below \code{grad_tol}. Default \code{1e-3}. The
##'   gradient grows with the number of observations; on large data sets the
##'   Newton steps (\code{newton_steps}) are usually what brings it below the
##'   tolerance, otherwise a larger \code{grad_tol} may be needed. The maximum
##'   gradient component is stored in the fitted object as
##'   \code{max_gradient}. See [summarise_fit()] for all convergence checks.
##' @param newton_steps Maximum number of Newton steps taken from the
##'   [stats::nlminb()] optimum before the convergence checks. Default \code{1}.
##'   nlminb stops on the relative change of the objective, which on a large
##'   objective can leave a gradient well above \code{grad_tol} at an optimum
##'   that is in fact well determined; a Newton step with the exact gradient
##'   closes that gap. A step is kept only if the Hessian is positive definite,
##'   the step stays within \code{lower} and \code{upper}, the largest gradient
##'   component decreases and the objective does not increase by more than
##'   \code{rel_tol} (relative). Otherwise the nlminb estimates are kept. The
##'   Hessian is \code{obj$he()} or, with \code{ad_hessian = FALSE},
##'   [stats::optimHess()]. The steps taken are stored as \code{newton} in the
##'   fitted object. \code{0} switches the steps off.
##' @param fd_check Logical; if \code{TRUE} (default), the AD gradient at the
##'   estimates is compared with a central finite-difference gradient (two
##'   objective evaluations per estimated parameter, step \code{1e-6}). The
##'   other checks read only AD derivatives at the estimates, which on a jagged
##'   objective describe one narrow dip: the gradient is ~0 and the Hessian
##'   positive definite although nearby objective values are lower, and the
##'   standard errors are far too small. The check fails when the two gradients
##'   differ by more than \code{0.01 |FD| + 0.01} in any component. The
##'   comparison is stored as \code{fd_gradient} in the fitted object.
##'   \code{FALSE} skips it (the check is then "not checked").
##' @param do_predictions Logical; if \code{TRUE} (default), model predictions
##'   are computed after fitting. If \code{FALSE}, prediction-related outputs are
##'   skipped, and some plotting methods may not be available.
##' @param do_sdreport Logical; if \code{TRUE} (default), [RTMB::sdreport()] is
##'   run to obtain uncertainty estimates for model parameters and derived
##'   quantities.
##' @param do_report Logical; if \code{TRUE} (default), \code{obj$report()} is
##'   run to extract reported RTMB quantities.
##' @param save_covariance Logical; if \code{TRUE}, the covariance matrix from
##'   [RTMB::sdreport()] is retained. This may substantially increase memory use.
##' @param ad_hessian Logical; if \code{TRUE} (default), the exact AD Hessian
##'   from \code{obj$he()} is used for the uncertainty step. Forwarded to
##'   [add_sdreport()], where the accuracy and memory trade-off is documented:
##'   \code{FALSE} roughly halves the peak memory of a large fit, at the cost of
##'   TMB's fixed-step gradient differencing. Note that \code{...} goes to
##'   [RTMB::MakeADFun()], not to [RTMB::sdreport()], so sdreport arguments have
##'   to be given to [add_sdreport()] directly with \code{do_sdreport = FALSE}.
##' @param dbg Logical; if \code{TRUE}, the function is run in debugging mode.
##'   Default is \code{FALSE}.
##' @param control An optional named list of control settings passed to
##'   [stats::nlminb()]. Its elements replace the defaults
##'   (\code{trace = verbose}, \code{eval.max = 2000}, \code{iter.max = 1000},
##'   \code{rel.tol = rel_tol}) or are added to them.
##' @param verbose Logical; if \code{TRUE}, progress messages are printed.
##' @param ... Additional arguments passed to [RTMB::MakeADFun()].
##'
##' @details
##' This is the main model-fitting function in \code{admove}. It combines the
##' supplied data, configuration, parameter values, and parameter mapping,
##' constructs an RTMB objective function, and optionally optimizes it using
##' [stats::nlminb()].
##'
##' If configuration settings, initial parameter values, or parameter maps are
##' not supplied, they are generated automatically using [default_conf()],
##' [default_par()], and [default_map()], respectively.
##'
##' @return
##' A fitted model object of class \code{"admove"}. Depending on the function
##' arguments, the returned object may include the RTMB objective function, the
##' optimization output, reported quantities, predictions, and uncertainty
##' estimates.
##'
##' @examples
##' \donttest{
##' fit <- admove(skjepo$sim, do_sdreport = FALSE)
##' }
##'
##' @importFrom RTMB MakeADFun sdreport
##' @importFrom stats nlminb
##'
##' @export
admove <- function(dat,
                   conf = NULL,
                   par = NULL,
                   map = NULL,
                   engine = NULL,
                   run = TRUE,
                   lower = NULL,
                   upper = NULL,
                   rel_tol = 1e-10,
                   grad_tol = 1e-3,
                   newton_steps = 1,
                   fd_check = TRUE,
                   do_predictions = TRUE,
                   do_sdreport = TRUE,
                   do_report = TRUE,
                   save_covariance = FALSE,
                   ad_hessian = TRUE,
                   dbg = FALSE,
                   control = NULL,
                   verbose = TRUE,
                   ...) {

  ## Flags
  sim_flag <- ifelse(inherits(dat, "admove_sim"), TRUE, FALSE)

  ## RTMB does not allow you to pass the dat to MakeADFun
  cmb <- function(f, d) function(p) f(p, d)

  if (sim_flag) {
    sim <- dat
    dat <- sim$dat
    if(is.null(conf)) conf <- sim$conf
    if(!is.null(engine)) conf$engine <- engine
    if(is.null(par)) par <- sim$par
    if(is.null(map)) map <- sim$map
  }

  ## Assume defaults if not provided
  if(is.null(conf)) conf <- default_conf(dat)
  if(!is.null(engine)) conf$engine <- engine
  .check_old_role_flags(conf)
  .check_old_par_names(par)
  .check_old_par_names(map)

  ## Derive the seasonal spline breakpoints implied by conf$n_seasons before
  ## anything reads them: the parameter dimensions, the map and the likelihood
  ## all index dat$time_spline.
  res_sea <- .resolve_seasons(dat, conf)
  dat <- res_sea$dat
  conf <- res_sea$conf

  conf <- .transport_conf(conf, dat, verbose)

  ## effort module settings and the field roles (a hand-written conf may leave
  ## them out; they are written into the fit's conf so that it records them)
  .check_old_role_flags(conf)
  conf_def <- default_conf(dat, verbose = FALSE)
  for (nm in c("use_effort", "conditioning", "effort_link", "use_trend",
               "max_time_tagged", "detection_bin_origin",
               "taxis", "diffusion", "transport")) {
    if (is.null(conf[[nm]])) conf[[nm]] <- conf_def[[nm]]
  }
  conf <- .check_effort_conf(conf, dat)

  if(is.null(par)) par <- default_par(dat, conf, verbose = verbose)
  if(is.null(map)) map <- default_map(dat, conf, par)

  if (isTRUE(conf$use_effort)) {
    if (is.null(par$logQ)) {
      stop("The effort module is switched on (conf$use_effort) but 'par' has no ",
           "effort parameters. Regenerate it with default_par(dat, conf).",
           call. = FALSE)
    }
    ## a map without effort entries would free the tag rates
    map_eff <- .make_effort_map(par, conf, dat$effort_kind, dat$effort_ping)
    for (nm in names(map_eff)) {
      if (is.null(map[[nm]])) map[[nm]] <- map_eff[[nm]]
    }
  }

  ## detection effort is fitted with the CTMC; the KF uses the detections as
  ## positions only
  if (verbose && isTRUE(conf$use_effort) && any(dat$effort_kind == "detection") &&
        identical(.get_engine_name(conf$engine), "kf")) {
    message("Note: with the Kalman filter, detections by detection effort are used as ",
            "positions only; the non-detections between them need the CTMC engine.")
  }

  ## the capture hazard should not step over changes in the fields. Slice
  ## boundaries are cut points of the time grid, so this concerns only how far
  ## the KF mean moves within one step.
  sp_fields <- .min_field_spacing(dat$cov, dat$effort)
  md <- as.numeric(.resolve_min_dt(dat, conf))
  if (verbose && isTRUE(conf$use_effort) && is.finite(sp_fields) && is.finite(md) &&
        md > sp_fields * (1 + 1e-8)) {
    message("Note: min_dt (", signif(md, 4), ") is larger than the ",
            "smallest time spacing of the covariate/effort fields (",
            signif(sp_fields, 4), "), so integration steps can skip over changes ",
            "in the fields.")
  }


  conf$engine <- .get_engine_name(conf$engine)
  conf$obs_var_type <- .get_obs_var_type_name(conf$obs_var_type)
  engine_int <- .get_engine_integer(conf$engine)
  obs_var_type_int <- .get_obs_var_type_integer(conf$obs_var_type)
  conf <- .check_seasonal_lengths(conf, dat)

  ## release-event grouping (CTMC only), checked before anything expensive
  ## happens so that a wrong object fails immediately
  if (!is.null(dat$release_events)) {
    if (!inherits(dat$release_events, "admove_release_events")) {
      stop("'dat$release_events' must be an object of class ",
           "'admove_release_events', as returned by set_release_events().",
           call. = FALSE)
    }
    if (verbose && engine_int != 2L && identical(conf$kf_groups, "off")) {
      message("dat$release_events is ignored because conf$kf_groups = ",
              "\"off\".")
    } else if (verbose && engine_int == 2L &&
                 identical(conf$ctmc_groups, "off")) {
      message("dat$release_events is ignored because conf$ctmc_groups = ",
              "\"off\".")
    }
  }

  .check_kf_groups(conf$kf_groups)

  ## knot matrices must line up with the covariate fields and the spline arrays
  .check_knots_dims(dat, par, conf)

  ## check and clean tags
  dat$tags <- check_tags(dat$tags, dat$grid, dat, conf,
                         !isTRUE(conf$use_effort), verbose)

  ## period for seasonality
  dat$period <- period(dat)

  ## check time_spline starts at 0 for seasonal covariates
  if (any(conf$seasonal_spline) && !is.null(dat$time_spline)) {
    for (i in seq_along(conf$seasonal_spline)) {
      if (isTRUE(conf$seasonal_spline[i])) {
        ts_i <- dat$time_spline[[i]]
        if (!is.null(ts_i) && length(ts_i) >= 1L && ts_i[1L] != 0) {
          stop("dat$time_spline[[", i, "]] starts at ", ts_i[1L],
               " but must start at 0 when conf$seasonal_spline[", i, "] is TRUE. ",
               "The seasonal spline uses time modulo the period, so the first ",
               "breakpoint must be 0 to ensure all observations are covered. ",
               "Either set the number of seasons in the configuration instead, ",
               "with conf <- set_seasons(conf, dat, n = ", max(length(ts_i), 2L),
               "), which derives the breakpoints for you, or fix them by hand: ",
               "dat$time_spline[[", i, "]] <- c(0, ", ts_i[-1L], ")",
               call. = FALSE)
        }
      }
    }
  }

  ## admove() does not call check_conf(); a smooth season basis needs equal
  ## seasons and the KF
  .check_season_basis(conf, dat)

  ## check that kappa is not estimated alongside alpha
  .check_kappa_map(par, map, conf)

  .check_ctmc_method(conf$ctmc_method)
  .check_ctmc_nmax(conf$ctmc_nmax)

  ## check that mapping in line with obs_var_type
  ind_t_use <- c(conf$use_dtags, conf$use_stags, conf$use_ctags)
  obs_var_type_map <- !apply(matrix(map$logSdO, 2, 3)[,ind_t_use, drop = FALSE], 2, function(x) any(is.na(x)))
  obs_var_type_conf <- obs_var_type_int[ind_t_use] %in% c(1, 2)
  if(any(obs_var_type_conf != obs_var_type_map)) stop("conf$obs_var_type and mapped parameters (map) do not agree. Did you manipulate map, but not conf? Please check!")

  ## check that sdx and sdy in tags if obs_var_type == 3
  if (any(obs_var_type_int == 3) &&
        (!any(colnames(dat$tags) == "sdx") ||
           !any(colnames(dat$tags) == "sdy"))) stop("Option to use imported observation uncertainty specified (conf$obs_var_type = 3), but columns 'sdx' and 'sdy' not provided in dat$tags! Please add these columns with the respective information.")

  ## extra checks for CTMC
  if (engine_int == 2L) {
    if (is.null(dat$grid)) stop("No grid provided! CTMC (engine = \"ctmc\") requires a grid (dat$grid). See create_grid()!")
    if (!any(colnames(dat$tags) == "ic")) stop("Tags are not matched to the grid cells (column tags$ic is missing). Run check_tags()!")

    ## conf$ctmc_groups is validated here as well as in check_conf(), because
    ## admove() does not call check_conf()
    if (!is.null(conf$ctmc_groups) &&
          (!is.character(conf$ctmc_groups) || length(conf$ctmc_groups) != 1L ||
             !conf$ctmc_groups %in% c("auto", "align", "off"))) {
      stop("'conf$ctmc_groups' must be one of \"auto\", \"align\" or \"off\".",
           call. = FALSE)
    }

    if (verbose && identical(conf$drift_scheme, "central")) {
      message("Using central-difference drift scheme (conf$drift_scheme). ",
              "If the optimizer fails to converge or predictions warn about ",
              "negative generator rates, the grid is too coarse for the drift ",
              "(grid-Peclet > 2): refine the grid or switch to conf$drift_scheme = \"sg\".")
    }
  }

  ## effort module: classify the tags and drop those it cannot use, then build
  ## the release groups. dat$tags keeps the rows used, so that the fit's tags
  ## are the ones nll() sees.
  if (isTRUE(conf$use_effort)) {
    prep_eff <- .prep_effort_model(dat, conf, verbose)
    dat$tags <- .subset_tags(dat$tags, prep_eff$keep)
    ## candidate probabilities renormalised over the candidates kept
    if (!is.null(dat$tags$prob)) dat$tags$prob <- prep_eff$tags$prob
  }

  tmb_all <- .nll_data(dat, conf)
  tmb_all$dbg <- dbg
  min_dt <- .resolve_min_dt(dat, conf)
  if (verbose && identical(tmb_all$engine, 1L)) {
    msg <- .min_dt_message(min_dt)
    if (!is.null(msg)) message(msg)
  }

  effort_groups <- NULL
  if (isTRUE(conf$use_effort)) {
    tmb_all <- .nll_data_effort(tmb_all, prep_eff, conf)
    effort_groups <- tmb_all$groups
  }

  if(verbose) message("Building the model, that can take a few minutes.")

  t1 <- Sys.time()
  obj <- RTMB::MakeADFun(func = cmb(nll, tmb_all),
                         parameters = par,
                         map = map,
                         silent = TRUE,
                         ...)
  t2 <- Sys.time()


  ## parameter bounds
  ## a bound is given per parameter name, as a full array or one value for
  ## all its elements; see .bounds_from_map() for how it meets the map
  user_logQ <- !is.null(upper[["logQ"]])
  if (is.null(lower)) lower <- .get_lower_bounds(par)
  if (is.null(upper)) upper <- .get_upper_bounds(par)
  lower2 <- .get_lower_bounds(par)
  for (nn in intersect(names(lower), names(par))) lower2[[nn]][] <- lower[[nn]]
  lower2 <- .bounds_from_map(lower2, map, max)
  upper2 <- .get_upper_bounds(par)
  for (nn in intersect(names(upper), names(par))) upper2[[nn]][] <- upper[[nn]]
  ## binned detections: logQ of detection types bounded unless 'upper' sets it
  if (!user_logQ) upper2 <- .det_bin_upper_logQ(upper2, tmb_all)
  upper2 <- .bounds_from_map(upper2, map, min)

  if(!run) return(list(sdrep = NA,
                       pl = obj$par,
                       plsd = NA,
                       dat = dat,
                       conf = conf,
                       par = par,
                       map = map,
                       opt = NA,
                       obj = obj,
                       effort_groups = effort_groups))

  if(verbose) message(paste0("Model built (",
                                signif(as.numeric(difftime(t2, t1,
                                                           units = "mins")),2),
                                "min). Minimizing neg. loglik."))

  ## default list
  ctrl <- list(trace = as.integer(verbose),
               eval.max = 2000,
               iter.max = 1000,
               rel.tol = rel_tol)

  if (!is.null(control)) {
    if (!is.list(control) || length(control) > 0 &&
          (is.null(names(control)) || any(names(control) == ""))) {
      stop("'control' must be a named list of nlminb() control settings.",
           call. = FALSE)
    }
    ctrl[names(control)] <- control
  }

  ## a start outside the bounds (e.g. logQ above the binned-detection bound)
  start <- pmin(pmax(obj$par, lower2), upper2)
  opt <- stats::nlminb(start, obj$fn, obj$gr,
                       control = ctrl,
                       lower = lower2,
                       upper = upper2)

  newton <- .newton_steps(obj, opt, newton_steps, lower2, upper2,
                          ad_hessian, rel_tol)
  opt <- newton$opt
  if (verbose && nrow(newton$steps) > 1) {
    message("Newton step(s): max|gradient| ",
            signif(newton$steps$max_gradient[1], 3), " -> ",
            signif(newton$steps$max_gradient[nrow(newton$steps)], 3), ".")
  }

  max_gradient <- .max_abs_gradient(obj, opt$par)
  at_bound <- .at_bound(opt$par, lower2, upper2)
  fd_gradient <- if (isTRUE(fd_check)) .fd_gradient(obj, opt) else NULL

  t3 <- Sys.time()

  if (verbose) message(paste0("Minimisation done (",
                              signif(as.numeric(difftime(t3, t2, units = "mins")), 2),
                              "min)."))

  res <- list(dat = dat,
              conf = conf,
              par = par,
              map = map,
              opt = opt,
              obj = obj,
              effort_groups = effort_groups,
              max_gradient = max_gradient,
              grad_tol = grad_tol,
              fd_gradient = fd_gradient,
              newton = newton$steps,
              at_bound = at_bound,
              low = lower,
              hig = upper)

  res$times <- c(makeadfun = signif(as.numeric(difftime(t2, t1, units = "mins")),2),
                 nlminb = signif(as.numeric(difftime(t3, t2, units = "mins")),2))

  attr(res, "RemoteSha") <- substr(packageDescription("admove")$RemoteSha, 1, 12)
  attr(res, "Version") <- packageDescription("admove")$Version
  res <- .add_class(res, "admove")
  res <- add_sref(res, sref(res$dat))
  res <- add_tref(res, tref(res$dat), verbose = FALSE)


  if (do_predictions) {

    if (is.null(dat$pred$grid$igrid)) {

      if(verbose) message(paste0("No prediction grid provided; skipping predictions."))

    } else {

      if (verbose) message(paste0("Predicting movement rates."))

      res <- add_predictions(res)

      if(verbose) message(paste0("Predictions done (",
                                    res$times[which(names(res$times) == "predictions")],
                                    "min)."))

    }
  }


  if(do_sdreport){

    if(verbose) message(paste0("Estimating uncertainty."))

    res <- add_sdreport(res, save_covariance, ad_hessian)

    if(verbose) message(paste0("SDreporting done (",
                                  res$times[which(names(res$times) == "sdreport")],
                                  "min)."))

  } else {
    res$pl <- .get_pl_from_opt(par, map, opt)
  }

  if(do_report){

    if(verbose) message(paste0("Reporting variables."))

    res <- add_report(res)

    if(verbose) message(paste0("Reporting done (",
                                  res$times[which(names(res$times) == "report")],
                                  "min)."))
  }

  ## tags whose predicted positions are held at the edge of the covariate field
  ## at the estimates (KF, conf$kf_boundary = "clamp"); reuses the report when
  ## there is one
  res$boundary_tags <- if (do_report) {
    .boundary_ids(res$rep$boundary_excess, names(tmb_all$tags))
  } else {
    .boundary_tags(obj, opt$par, names(tmb_all$tags))
  }
  if (length(res$boundary_tags) > 0) {
    warning(.boundary_warning(res$boundary_tags), call. = FALSE)
  }

  ## KF: step error at the estimates relative to the predicted SD at the
  ## observations; see dev/code_notes.org, "Time steps"
  if (identical(tmb_all$engine, 1L)) {
    err2 <- if (do_report) {
      res$rep$kf_step_err
    } else {
      tryCatch(obj$report(opt$par)$kf_step_err, error = function(e) NULL)
    }
    res$kf_step <- .kf_step_check(err2, names(tmb_all$tags), tmb_all$min_dt)
    if (!is.null(res$kf_step)) {
      w <- .kf_step_warning(res$kf_step)
      if (!is.null(w)) warning(w, call. = FALSE)
    }
  }

  ## a ctmc_nmax cap that binds at the estimates truncates the exponential
  ## there, not only on rejected trial steps
  if (identical(engine_int, 2L) && identical(conf$ctmc_method, "expav") &&
        !is.null(conf$ctmc_nmax)) {
    exit <- if (do_report) res$rep$ctmc_exit else obj$report(opt$par)$ctmc_exit
    res$ctmc_rho <- max(exit)
    .check_ctmc_nmax_binds(res$ctmc_rho, conf$ctmc_nmax)
  }

  res$convergence <- .convergence_checks(res)
  verdict <- .convergence_verdict(res$convergence)
  if (identical(verdict, "fail")) {
    warning(.convergence_message(res, res$convergence), call. = FALSE)
  } else if (verbose) {
    message(.convergence_message(res, res$convergence))
  }

  return(res)
}


##' Add an RTMB sdreport to a fitted admove model
##'
##' @description
##' Runs [RTMB::sdreport()] for a fitted \code{admove} model and adds the result
##' to the fitted object. Estimated values and standard deviations are also
##' extracted as named lists and stored in the returned object.
##'
##' @param fit A fitted model object of class \code{"admove"}, as returned by
##'   [admove()].
##' @param save_covariance Logical; if \code{TRUE}, the full covariance matrix
##'   from the sdreport is retained. If \code{FALSE} (default), the covariance
##'   matrix is removed to reduce memory use.
##' @param ad_hessian Logical; if \code{TRUE} (default), the exact AD Hessian
##'   from \code{obj$he()} is supplied to [RTMB::sdreport()] instead of letting
##'   it difference the gradient numerically. See Details. Set to \code{FALSE}
##'   to restore the [RTMB::sdreport()] default behaviour.
##' @param ... Further arguments passed to [RTMB::sdreport()], e.g.
##'   \code{skip.delta.method} or \code{getReportCovariance}. Note that neither
##'   of those reduces memory use here -- see Details. Matched after
##'   \code{save_covariance} and \code{ad_hessian}, so an abbreviated name that
##'   matches one of those is taken as that argument, not passed on. See Details
##'   for when this matters.
##'
##' @details
##' This function adds three components to the fitted object:
##'
##' \itemize{
##'   \item \code{sdrep}: the full sdreport object returned by [RTMB::sdreport()]
##'   \item \code{pl}: a named list of estimates extracted with \code{as.list(sdrep, "Est")}
##'   \item \code{plsd}: a named list of standard deviations extracted with \code{as.list(sdrep, "Std")}
##' }
##'
##' If these components already exist in \code{fit}, they are overwritten.
##'
##' For models without random effects -- which is every \code{admove} model --
##' [RTMB::sdreport()] builds the Hessian with
##' \code{stats::optimHess(par, obj$fn, obj$gr)}, i.e. by differencing the
##' gradient with a fixed step (\code{ndeps}, default \code{1e-3}). That is both
##' inaccurate and fragile here:
##'
##' \itemize{
##'   \item the step is absolute, so it is far too coarse whenever the
##'     parameters sit on a small scale, and the resulting standard errors can be
##'     wrong by factors of several;
##'   \item if the likelihood is not finite \code{ndeps} away from the optimum --
##'     which happens readily when a predicted track leaves the covariate domain
##'     or crosses a masked (\code{NA}) cell -- the whole Hessian becomes
##'     \code{NaN}, and with it every standard error, including those of the
##'     \code{ADREPORT}ed quantities.
##' }
##'
##' \code{obj$he()} instead returns the exact second derivatives from the AD
##' tape, at no extra cost (the runtime of [RTMB::sdreport()] is dominated by the
##' delta-method step for the \code{ADREPORT}ed quantities). It does not mask
##' genuine problems: an indefinite Hessian is still reported via
##' \code{sdrep$pdHess}, and if the objective really is \code{NaN} at the
##' optimum, \code{obj$he()} returns \code{NaN} too. If \code{obj$he()} is
##' unavailable or fails, the function silently falls back to the
##' [RTMB::sdreport()] default.
##'
##' Both steps re-tape the whole likelihood -- \code{obj$he()} builds an ADHess
##' tape and the delta method an \code{ADreport} tape -- and on a large model
##' that is where the memory goes, spent *after* the fit itself has succeeded.
##' The two are not equal, and the cheap-looking one is not the expensive one.
##' Measured on a CTMC fit of the Indian Ocean yellowfin tags
##' (\code{ctmc_method = "expav"}, 133 grid cells, \code{min_dt = 1}, 120 tags
##' = 1045 integration sub-steps, baseline 0.44 GB), peak memory was
##'
##' \tabular{lrr}{
##'   fit only (\code{do_sdreport = FALSE}) \tab 1.37 GB \tab -- \cr
##'   \code{+ sdreport(ad_hessian = FALSE)} \tab 1.56 GB \tab 30.1 s \cr
##'   \code{+ sdreport()} (default) \tab 3.01 GB \tab 30.0 s \cr
##'   \code{+ sdreport(skip.delta.method = TRUE)} \tab 3.01 GB \tab 29.2 s
##' }
##'
##' i.e. \code{obj$he()} accounts for essentially all of it (+1.47 GB) and the
##' delta method for almost none (+0.19 GB). Peak grows linearly in the number
##' of sub-steps: ~0.9 MB each for the fit alone, ~1.1 MB with
##' \code{ad_hessian = FALSE}, ~2.5 MB with the default.
##'
##' So \code{skip.delta.method = TRUE} does *not* save memory here, despite
##' being the obvious candidate: \code{RTMB:::sdreport_patch()} builds the
##' \code{ADreport} tape on its first line, before the flag is consulted, and
##' the flag only skips the sweeps over it. Where the default does not fit, the
##' levers that work are
##'
##' \itemize{
##'   \item \code{ad_hessian = FALSE} -- roughly halves peak memory and keeps
##'     the full sdreport output, but lands on exactly the gradient-differencing
##'     path described above, so check the result rather than trusting it;
##'   \item \code{do_sdreport = FALSE} in [admove()], then the parameter
##'     standard errors from \code{stats::optimHess(fit$opt$par, fit$obj$fn)} on
##'     the objective alone. Lowest memory of all, needs no second tape, and the
##'     step is yours to choose (\code{control = list(ndeps = ...)}); the
##'     default \code{1e-3} can land inside the objective's own numerical noise.
##'     You lose the \code{ADREPORT}ed preference-curve uncertainty.
##' }
##'
##' @return
##' An updated object of class \code{"admove"} with sdreport results added.
##'
##' @export
add_sdreport <- function(fit, save_covariance = FALSE, ad_hessian = TRUE, ...) {

  .check_class(fit, "admove")

  res <- fit

  hess <- if (isTRUE(ad_hessian)) .get_ad_hessian(fit$obj) else NULL

  t1 <- Sys.time()
  if (is.null(hess)) {
    sdrep <- RTMB::sdreport(obj = fit$obj, ...)
  } else {
    sdrep <- RTMB::sdreport(obj = fit$obj, hessian.fixed = hess, ...)
  }
  t2 <- Sys.time()

  pl <- as.list(sdrep, "Est")
  plsd <- as.list(sdrep, "Std")

  if (!save_covariance) {
    sdrep$cov <- NULL ## save memory
  }

  ## overwrite
  if (any(names(res) == "sdrep")) {
    res$sdrep <- sdrep
  } else {
    res <- c(res, list(sdrep = sdrep))
  }
  if (any(names(res) == "pl")) {
    res$pl <- pl
  } else {
    res <- c(res, list(pl = pl))
  }
  if (any(names(res) == "plsd")) {
    res$plsd <- plsd
  } else {
    res <- c(res, list(plsd = plsd))
  }

  res$times <- c(res$times,
                 sdreport = signif(as.numeric(difftime(t2, t1, units = "mins")),2))

  res$convergence <- .convergence_checks(res)


  res <- .add_class(res, "admove")
  res <- add_sref(res, sref(res$dat))
  res <- add_tref(res, tref(res$dat), verbose = FALSE)

  return(res)
}


##' Add reported RTMB quantities to a fitted admove model
##'
##' @description
##' Runs \code{obj$report()} for a fitted \code{admove} model and adds the
##' reported quantities to the fitted object.
##'
##' @param fit A fitted model object of class \code{"admove"}, as returned by
##'   [admove()].
##'
##' @details
##' The reported quantities are stored in the \code{rep} component of the
##' returned object. If this component already exists, it is overwritten.
##'
##' @return
##' An updated object of class \code{"admove"} with reported quantities added.
##'
##' @export
add_report <- function(fit) {

  .check_class(fit, "admove")

  t1 <- Sys.time()
  pp <- fit$obj$env$last.par.best
  rep <- if (is.null(pp)) fit$obj$report() else fit$obj$report(pp)
  t2 <- Sys.time()
  fit$rep <- rep

  fit$times <- c(fit$times,
                 report = signif(as.numeric(difftime(t2, t1, units = "mins")),2))

  fit <- .add_class(fit, "admove")
  return(fit)
}



##' Add model predictions to a fitted admove model
##'
##' @description
##' Computes and adds model predictions for a fitted \code{admove} model.
##'
##' @param fit A fitted model object of class \code{"admove"}, as returned by
##'   [admove()].
##' @param grid Optional \code{"admove_grid"} (from [create_grid()]) giving a new
##'   spatial grid to predict on. If \code{NULL} (default), the grid stored in
##'   \code{fit$dat$pred$grid} is used. The grid must be in the same spatial
##'   reference as the fit (no reprojection is done) and, when covariates are
##'   present, should lie within their spatial coverage; a warning is issued
##'   otherwise, as habitat fields extrapolate to \code{NA} beyond it.
##' @param time Optional strictly increasing numeric vector of prediction times
##'   on the model-time scale (see [tref()]). If \code{NULL} (default), the times
##'   in \code{fit$dat$pred$time} are used.
##'
##' @details
##' This function evaluates the model prediction step and stores the resulting
##' predicted quantities in \code{fit$pred}, including the habitat, the diffusion
##' and the components of the advection (taxis, transport by the flow fields,
##' constant drift) on the prediction grid; see [get_advection()].
##'
##' Predictions are a pure recomputation from the fitted parameters and
##' covariates evaluated on \code{fit$dat$pred$grid} at \code{fit$dat$pred$time}.
##' Supplying \code{grid} and/or \code{time} re-targets the prediction (updating
##' \code{fit$dat$pred$grid} / \code{fit$dat$pred$time} in the returned object)
##' without refitting, so a single fit can be predicted onto different grids or
##' time sequences. Because habitat is obtained by local interpolation of the
##' fitted covariate fields, predictions are only valid within the covariate
##' spatial and temporal coverage.
##'
##' The two edges of the temporal coverage behave differently. A prediction time
##' \emph{before} a covariate's first time drops that covariate from the habitat
##' sum entirely, leaving the habitat term at zero: diffusion then collapses to
##' \code{exp(0)} and taxis to zero, giving a generator that looks valid but
##' carries no habitat information at all. Since the result is a plain zero
##' rather than \code{NA}, nothing downstream can detect it, so a warning is
##' issued instead. A prediction time \emph{after} the last covariate time is
##' not warned about: the lookup clamps and reuses the last available field,
##' which is stale rather than empty, and is the intended behaviour for a static
##' covariate carrying a single time stamp. The same clamping applies to gaps in
##' an irregular covariate time series, where the most recent earlier field is
##' reused.
##'
##' It also stores \code{fit$pred$mstar}, a list of length \code{nt} holding the
##' continuous-time Markov chain (CTMC) generator matrices, one sparse
##' (\code{"dgCMatrix"}) \code{nc x nc} matrix per prediction time slice (see
##' [calc_mstar()]). Off-diagonal entries are instantaneous cell-to-cell
##' movement rates in units of \strong{1 / time} (the reciprocal of the model
##' time unit); diagonal entries are the negative row sums. The generator does
##' not include a time step, so movement (transition) probabilities over a step
##' \code{dt} are obtained by exponentiating it, e.g.
##' \code{Matrix::expm(fit$pred$mstar[[t]] * dt)}.
##'
##' @return
##' An updated object of class \code{"admove"} with model predictions added in
##' \code{fit$pred}, including the CTMC generator list \code{fit$pred$mstar}
##' (units 1 / time).
##'
##' @export
add_predictions <- function(fit, grid = NULL, time = NULL) {

  .check_class(fit, "admove")

  res <- fit
  dat <- fit$dat
  conf <- fit$conf

  ## optionally re-target the prediction grid / time before computing, and
  ## persist the new target in the returned object
  if (!is.null(grid) || !is.null(time)) {
    dat <- .set_pred_target(dat, grid = grid, time = time)
    res$dat <- dat
  }

  ## checked here rather than in .set_pred_target() so that a prediction time
  ## written straight into dat$pred$time is caught as well
  .check_pred_time_coverage(dat, conf)


  ## dimensions
  ncov <- length(dat$cov)
  nt <- length(dat$time)
  nc <- nrow(dat$grid$igrid)
  ntp <- length(dat$pred$time)
  ncp <- nrow(dat$pred$grid$igrid)


  t1 <- Sys.time()
  par_est <- get_par_est(fit$par, fit$map, fit$opt)
  kappa <- exp(par_est$logKappa)


  ## Preference functions, local interpolation and habi objects --------------
  hb <- .build_habi(dat, conf, par_est, period(fit))
  pref_funcs <- hb$pref_funcs
  habi_tax <- hb$habi$tax
  habi_dif <- hb$habi$dif
  adv <- hb$habi$transport
  ## The drift components are stored apart (taxis, transport by the flow
  ## fields, constant drift); calc_mstar() and .advection_components() add them
  ## up. The transport closure without the constant reads the same gamma and
  ## seasons as the one in the likelihood (.role_transport()).
  per <- period(fit)
  roles <- .roles(dat, conf)
  tr_only <- if (length(roles$transport) > 0L) {
    .role_transport(dat, roles, par_est$gamma, NULL, per)
  }


  hT_pred <- hTdx_pred <- hTdy_pred <- hD_pred <-
    hFx_pred <- hFy_pred <- matrix(0, ncp, ntp)
  for (t in 1:ntp) {
    hD_pred[,t] <- habi_dif$val(dat$pred$grid$xygrid,
                                dat$pred$time[t])
    hT_pred[,t] <- habi_tax$val(dat$pred$grid$xygrid,
                                dat$pred$time[t])
    tmp <- habi_tax$grad(dat$pred$grid$xygrid,
                         dat$pred$time[t])
    hTdx_pred[,t] <- kappa * tmp[,1]
    hTdy_pred[,t] <- kappa * tmp[,2]
    if (!is.null(tr_only)) {
      tmp <- tr_only$val(dat$pred$grid$xygrid, dat$pred$time[t])
      hFx_pred[,t] <- tmp[,1]
      hFy_pred[,t] <- tmp[,2]
    }
  }
  hC_pred <- if (!is.null(adv)) {
    .drift_const_at(par_est$drift_const, dat$pred$time, per)
  } else matrix(0, 2L, ntp)
  t2 <- Sys.time()

  ## habitat fields are NA where the prediction grid/time falls outside the
  ## fitted covariate coverage (interpolation cannot extrapolate); flag it
  na_cells <- which(!stats::complete.cases(
    cbind(as.vector(hD_pred), as.vector(hTdx_pred), as.vector(hFx_pred))))
  if (length(na_cells) > 0L) {
    warning("Predictions contain ", length(na_cells), " NA value(s): the ",
            "prediction grid/time extends beyond the fitted covariate coverage, ",
            "so habitat fields (and the CTMC generator) are undefined there. ",
            "Restrict 'grid'/'time' to the covariate domain.", call. = FALSE)
  }


  pred <- list()
  pred$pref_funcs <- pref_funcs
  pred$habi <- list(tax = habi_tax,
                    dif = habi_dif,
                    transport = adv)
  pred$hTdx <- hTdx_pred
  pred$hTdy <- hTdy_pred
  pred$hD <- hD_pred
  pred$hFx <- hFx_pred
  pred$hFy <- hFy_pred
  pred$hC <- hC_pred


  ## overwrite
  if (any(names(res) == "pred")) {
    res$pred <- pred
  } else {
    res <- c(res, list(pred = pred))
  }

  res$pred$mstar <- calc_mstar(res)

  ## capture rates of the effort module (cells x times x effort types)
  if (isTRUE(conf$use_effort) && !is.null(dat$effort)) {
    res$pred$capture_rate <- .predict_capture_rate(dat, conf, par_est)
  }

  res$times <- c(res$times,
                 predictions = signif(as.numeric(difftime(t2, t1, units = "mins")),2))

  res <- .add_class(res, "admove")
  res <- add_sref(res, sref(res$dat))
  res <- add_tref(res, tref(res$dat), verbose = FALSE)

  return(res)
}


## Warn when prediction times precede the time coverage of a covariate.
##
## .make_habi() accumulates a covariate only while both its time index and its
## spline index are >= 1, and t2index() (findInterval) returns 0 for a time
## before the first entry of either. The covariate is then skipped and the
## habitat term is simply left at zero rather than becoming NA -- which is
## indistinguishable in the output from a genuine zero: diffusion collapses to
## exp(0) = 1 and taxis to 0, producing a valid-looking but meaningless
## generator that the NA check in add_predictions() cannot catch.
##
## Only times *before* the coverage are flagged. findInterval clamps above it,
## so a later time reuses the last available layer -- stale rather than empty,
## and deliberate for a static covariate carrying a single time stamp.
##
## The indices are recomputed with t2index() itself so this can never disagree
## with what .make_habi() actually does.
.check_pred_time_coverage <- function(dat, conf) {

  time <- dat$pred$time
  if (is.null(time) || length(time) == 0L) return(invisible(NULL))

  roles <- .roles(dat, conf)

  ## flow fields: before their first slice the field is zero
  if (length(roles$transport) > 0L) {
    for (f in roles$transport) {
      tc <- dat$time_flow[[2L * f - 1L]]
      sea <- isTRUE(dat$seasonal_flow[f])
      bad <- vapply(time, function(t) {
        t2index(t, tc, period = dat$period, seasonal = sea) < 1L
      }, logical(1L))
      if (any(bad)) {
        warning("Prediction times precede the flow field '",
                names(dat$flow)[f], "' (starts at ", .fmt_num(min(tc)), ") at ",
                sum(bad), " of ", length(time), " time(s); the field is zero ",
                "there.", call. = FALSE)
      }
    }
  }

  if (is.null(dat$cov)) return(invisible(NULL))

  ncov <- length(dat$cov)
  per <- dat$period
  sea_cov <- if (length(dat$seasonal_cov) == ncov) dat$seasonal_cov else rep(FALSE, ncov)
  sea_spl <- if (!is.null(conf$seasonal_spline)) conf$seasonal_spline else rep(FALSE, ncov)

  msg <- character(0)

  for (i in sort(unique(c(roles$tax, roles$dif)))) {

    tc <- dat$time_cov[[i]]
    ts <- dat$time_spline[[i]]
    if (is.null(tc) || length(tc) == 0L) next

    idx <- function(tv, seasonal) vapply(time, function(t)
      as.integer(t2index(t, tv, period = per, seasonal = seasonal)), integer(1L))

    bad <- idx(tc, sea_cov[i]) < 1L
    if (!is.null(ts) && length(ts) > 0L) bad <- bad | idx(ts, sea_spl[i]) < 1L

    if (!any(bad)) next

    nm <- names(dat$cov)[i]
    if (is.null(nm) || is.na(nm) || !nzchar(nm)) nm <- paste0("cov", i)

    msg <- c(msg, paste0("'", nm, "' (starts at ", .fmt_num(min(tc)),
                         ") is undefined at ", sum(bad), " of ", length(time),
                         " prediction time(s), from ", .fmt_num(min(time[bad])),
                         " to ", .fmt_num(max(time[bad]))))
  }

  if (length(msg) == 0L) return(invisible(NULL))

  warning("Prediction times precede the covariate time coverage: ",
          paste(msg, collapse = "; "), ". The habitat term is zero at those ",
          "times, so diffusion collapses to exp(0) and taxis to zero: the ",
          "predictions and the CTMC generator are not meaningful there. ",
          "Restrict 'dat$pred$time' to the covariate time range.",
          call. = FALSE)

  invisible(NULL)
}


.fmt_num <- function(x) format(x, trim = TRUE, digits = 6)


## Validate a user-supplied prediction grid / time and write it into dat$pred.
## Hard errors for structurally invalid input; warnings for likely-invalid input
## (sref mismatch, extrapolation beyond covariate coverage).
.set_pred_target <- function(dat, grid = NULL, time = NULL) {

  if (!is.null(grid)) {

    if (!inherits(grid, "admove_grid"))
      stop("'grid' must be an 'admove_grid' object created by create_grid().",
           call. = FALSE)
    if (is.null(grid$igrid) || is.null(grid$xygrid))
      stop("'grid' is missing required fields (igrid/xygrid); rebuild it with ",
           "create_grid().", call. = FALSE)

    ## spatial reference must match the fitted data (admove does not reproject)
    sref_new <- tryCatch(sref(grid), error = function(e) NULL)
    sref_dat <- tryCatch(sref(dat),  error = function(e) NULL)
    if (!is.null(sref_new) && !is.null(sref_dat) &&
          !sref_equal(sref_new, sref_dat)) {
      warning("The spatial reference of 'grid' differs from the fitted data. ",
              "admove does not reproject; rebuild the grid in the fit's sref.",
              call. = FALSE)
    }

    ## drop cells where the fitted covariates are undefined (outside coverage or
    ## masked), exactly as setup_data() prunes the fitting grid, so the resulting
    ## prediction grid is valid everywhere and the CTMC generator is well-defined
    if ((!is.null(dat$cov) && !is.null(dat$xrange_cov)) ||
          !is.null(dat$xrange_flow)) {
      n0 <- nrow(grid$xygrid)
      pr <- .prune_grid_to_cov(grid,
                               c(unclass(dat$cov), unclass(.flow_flatten(dat$flow))),
                               rbind(dat$xrange_cov, dat$xrange_flow),
                               rbind(dat$yrange_cov, dat$yrange_flow))
      if (length(pr$removed) >= n0)
        stop("None of the cells in 'grid' fall within the fitted covariate ",
             "coverage; nothing to predict on.", call. = FALSE)
      if (length(pr$removed) > 0L)
        message(length(pr$removed), " of ", n0, " prediction grid cell(s) ",
                "removed because the fitted covariates are undefined there ",
                "(outside coverage or masked).")
      grid <- pr$grid
    }

    dat$pred$grid <- grid
  }

  if (!is.null(time)) {

    if (!is.numeric(time) || length(time) < 2L)
      stop("'time' must be a numeric vector of length >= 2 on the model-time ",
           "scale.", call. = FALSE)
    if (any(diff(time) <= 0))
      stop("'time' must be strictly increasing.", call. = FALSE)

    ## Out-of-range times are not pre-flagged: the habitat interpolation clamps
    ## rather than always returning NA, so a heuristic here would false-alarm.
    ## Genuine NA (e.g. undefined habitat) is caught by the post-hoc check in
    ## add_predictions().
    dat$pred$time <- time
  }

  dat
}


## Remove grid cells where any fitted covariate interpolates to NA (outside the
## covariate extent or over masked regions). Mirrors the pruning setup_data()
## applies to the fitting grid, and rebuilds celltable so neighbour lookups and
## cell indexing stay consistent. Returns the pruned grid and removed cell ids.
.prune_grid_to_cov <- function(grid, cov, xrange_cov, yrange_cov) {

  grid <- .snap_grid_to_cov(grid, cov, xrange_cov, yrange_cov)
  err <- .cov_na_cells(cov, grid, xrange_cov, yrange_cov)

  if (length(err) == 0L) return(list(grid = grid, removed = integer(0)))

  ind <- match(err, grid$celltable)
  grid$celltable[ind] <- NA
  grid$celltable[!is.na(grid$celltable)] <- seq_len(sum(!is.na(grid$celltable)))
  grid$xygrid <- grid$xygrid[-err, , drop = FALSE]
  grid$igrid <- grid$igrid[-err, , drop = FALSE]

  list(grid = grid, removed = err)
}


## The data list nll() is taped with: dat and conf combined, the engine and the
## observation-variance types as the integer codes nll() reads (conf keeps the
## names the user set), and the tags split per id. tag_predictions() and
## release_predictions() rebuild it from a fit, so it must stay the one
## construction of it.
.nll_data <- function(dat, conf) {
  if (!is.null(dat$dt) && !all(is.na(dat$dt))) {
    stop("'dat$dt' (fixed equal time steps) is no longer supported: the time ",
         "grid is built from the observation times and field slices, split ",
         "into steps of at most conf$min_dt. Set conf$min_dt instead.",
         call. = FALSE)
  }
  res <- c(dat, conf)
  ## dat and conf can both carry min_dt; nll() reads the resolved value
  res <- res[names(res) != "min_dt"]
  res$min_dt <- as.numeric(.resolve_min_dt(dat, conf))
  res$engine <- .get_engine_integer(.get_engine_name(conf$engine))
  res$obs_var_type <- .get_obs_var_type_integer(
    .get_obs_var_type_name(conf$obs_var_type))
  res$tags <- split(dat$tags, dat$tags$id)
  ## the fields of each model component (see .roles())
  res$roles <- .roles(dat, conf)
  res$use_taxis <- length(res$roles$tax) > 0L
  res$use_transport <- length(res$roles$transport) > 0L || isTRUE(conf$drift_const)
  res
}


##' Summarise a fitted admove model
##'
##' @description
##' Summarises the main results of a fitted \code{admove} model, including
##' parameter estimates and, where available, associated uncertainty measures.
##'
##' @param object A fitted model object of class \code{"admove"}, as returned by
##'   [admove()].
##' @param CI Numeric scalar giving the confidence level used for confidence
##'   intervals. Default is \code{0.95}.
##' @param ... Additional arguments passed to internal summary methods.
##'
##' @details
##' The parameter table has one row per estimated parameter. Elements that are
##' held equal by the parameter map (e.g. the \eqn{x}- and \eqn{y}-direction
##' transport coefficients, which [default_map()] couples) are a single
##' estimated parameter and are therefore shown once, with a row name listing
##' all element indices they cover, such as \code{gamma3,6}. Fixed elements
##' (\code{NA} in the map) are omitted, so the number of rows matches the model
##' degrees of freedom reported by [logLik()].
##'
##' The taxis scaling parameter \code{kappa} is fixed rather than estimated (see
##' [default_par()]) and is reported separately above the table.
##'
##' The summary opens with a list of convergence checks. The fit passes only if
##' all of them pass:
##' \itemize{
##'   \item the optimizer reports convergence (\code{fit$opt$convergence == 0});
##'     "false convergence" fails;
##'   \item the objective at the estimates is finite;
##'   \item the largest absolute gradient component is below \code{grad_tol}
##'     (see [admove()]);
##'   \item no estimate sits on a lower or upper bound given to [admove()];
##'   \item the AD gradient agrees with a finite-difference gradient at the
##'     estimates (\code{fd_check} in [admove()]; catches a jagged objective);
##'   \item the Hessian is positive definite (\code{fit$sdrep$pdHess});
##'   \item all parameter standard errors are finite.
##' }
##' The last two need [add_sdreport()] and are shown as not checked without it.
##' The results are stored in \code{fit$convergence} (\code{NA} = not
##' checked).
##'
##' @return
##' A summary object, typically printed for inspection.
##'
##' @name summarise_fit
##' @export
summarise_fit <- function(object, CI = 0.95, ...) {
  x <- object

  .check_class(x, "admove")

  if (!"digits" %in% names(list(...))) digits <- 7
  ndigits <- digits # Present values with this number of digits after the dot.

  if(CI > 1 || CI < 0) stop("CI has to be between 0 and 1!")
  zscore <- qnorm(CI + (1 - CI)/2)

  cat("<admove>\n")

  checks <- .convergence_checks(x)
  verdict <- .convergence_verdict(checks)
  bad <- identical(verdict, "fail")

  cat(" Convergence checks:\n")
  lab <- .convergence_labels(x)
  for (nm in names(checks)) {
    tick <- if (is.na(checks[[nm]])) "[--]  " else if (checks[[nm]]) "[ok]  " else "[FAIL]"
    cat(paste0("   ", tick, " ", lab[[nm]],
               if (is.na(checks[[nm]])) " (not checked)", "\n"))
  }
  if (bad) {
    cat("WARNING: Model did not pass convergence checks. Estimates and uncertainties cannot be trusted.\n")
  } else if (identical(verdict, "partial")) {
    cat("NOTE: Model passed the checks that were run; run add_sdreport() for the rest.\n")
  }


  if (length(x$boundary_tags) > 0) {
    cat(paste0('NOTE: Predicted positions of ', length(x$boundary_tags),
               ' tag(s) are held at the edge of the covariate field at the estimates\n',
               '      (conf$kf_boundary = "clamp"); the fit depends on this boundary treatment.\n'))
  }

  if (bad) {
    txtobj <- 'Objective function: '
  } else {
    txtobj <- 'Objective function at optimum: '
  }
  cat(paste0(" ", txtobj, round(x$obj$fn(), ndigits), '\n'))

  tags <- x$dat$tags
  if (inherits(tags, "list")) {
    tags <- do.call(rbind, tags)
  }
  dims <- dim(tags)

  tags_split <- split(tags, tags$tag_type)
  tags_split2 <- lapply(tags_split, function(x) split(x, x$id))
  n_tags <- lapply(tags_split2, function(x) ifelse(length(x) == 0, NA, length(x)))

  labw <- 22

  cat("\n")

  for (i in 1:3) {
    if (is.na(n_tags[[i]]) || n_tags[[i]] == 0) next
    cat(sprintf(paste0("  %-", labw, "s %s\n"), paste0(c("data-storage","mark-resight","mark-recapture")[i]," tags:"),
                n_tags[[i]]))
  }

  if (isTRUE(x$conf$use_effort)) {
    n_ev <- tapply(if (is.null(tags$event)) seq_len(nrow(tags)) else tags$event,
                   as.character(tags$id), function(z) length(unique(z)))
    cat(sprintf(paste0("  %-", labw, "s %s\n"), "never recovered:", sum(n_ev == 1)))
  }

  cat("\n")

  if (isTRUE(x$conf$use_effort) && !is.null(x$pl$logQ)) {
    .summarise_effort(x, labw, ndigits)
  }

  ## Fields of each model component
  roles <- .roles(x$dat, x$conf)
  role_txt <- function(nm, idx) if (length(idx) == 0L) "none" else
    paste(nm[idx], collapse = ", ")
  role_line <- function(lab, txt) {
    cat(sprintf(paste0("  %-", labw, "s %s\n"), lab, txt))
  }
  role_line("taxis:", role_txt(names(x$dat$cov), roles$tax))
  role_line("diffusion:", if (roles$dif_const) "constant" else
    role_txt(names(x$dat$cov), roles$dif))
  if (length(x$dat$flow) > 0L) {
    role_line("transport:", role_txt(names(x$dat$flow), roles$transport))
  }
  if (isTRUE(x$conf$drift_const)) role_line("constant drift:", "estimated")
  cat("\n")

  ## Seasonality
  ss <- x$conf$seasonal_spline
  sc <- x$dat$seasonal_cov
  sa <- x$dat$seasonal_flow
  if (isTRUE(any(ss, na.rm = TRUE)) || isTRUE(any(sc, na.rm = TRUE)) ||
        isTRUE(any(sa, na.rm = TRUE))) {

    per  <- tryCatch(period(x), error = function(e) NA_real_)
    unit <- tryCatch(tref(x)$units, error = function(e) NA_character_)

    per_txt <- if (length(per) == 1L && !is.na(per) && is.finite(per)) {
      paste0(signif(per, ndigits),
             if (!is.null(unit) && !is.na(unit) && nzchar(unit)) paste0(" ", unit) else "")
    } else {
      "unspecified"
    }
    cat(sprintf(paste0("  %-", labw, "s %s\n"), "seasonal period:", per_txt))

    ## conf$n_seasons is the specification; fall back to the array dimensions for
    ## models whose breakpoints were set by hand
    nsea_of <- function(a) if (!is.null(a) && length(dim(a)) >= 3L) dim(a)[3L] else NA_integer_
    if (!is.null(x$conf$n_seasons) && any(x$conf$n_seasons > 1L)) {
      cn <- names(x$dat$cov)
      nsea_vals <- x$conf$n_seasons
      names(nsea_vals) <- if (!is.null(cn) && length(cn) == length(nsea_vals)) {
        cn
      } else {
        paste0("cov", seq_along(nsea_vals))
      }
    } else {
      nsea_vals <- c(taxis = nsea_of(x$par$alpha),
                     diffusion = nsea_of(x$par$beta),
                     transport = .transport_nsea(x$par))
    }
    nsea_vals <- nsea_vals[!is.na(nsea_vals)]
    if (length(nsea_vals) > 0L) {
      nsea_txt <- if (length(unique(nsea_vals)) <= 1L) {
        as.character(nsea_vals[1L])
      } else {
        paste(paste0(names(nsea_vals), "=", nsea_vals), collapse = ", ")
      }
      cat(sprintf(paste0("  %-", labw, "s %s\n"), "number of seasons:", nsea_txt))
      sb <- if (is.null(x$conf$season_basis)) "block" else x$conf$season_basis
      cat(sprintf(paste0("  %-", labw, "s %s\n"), "season basis:", sb))
    }

    ## beta carries a seasonal dimension whenever a seasonal basis is used, but
    ## its coefficients are coupled across seasons unless conf$seasonal_dif is
    ## set, so report what is actually estimated rather than the array dimension.
    cat(sprintf(paste0("  %-", labw, "s %s\n"), "seasonal diffusion:",
                if (isTRUE(x$conf$seasonal_dif)) "yes" else "no (coupled)"))

    cov_names <- names(x$dat$cov)
    lab_cov <- function(flag) {
      wi <- which(isTRUE(flag) | flag)
      if (length(wi) == 0L) return("none")
      if (!is.null(cov_names) && length(cov_names) >= max(wi)) {
        paste(cov_names[wi], collapse = ", ")
      } else {
        paste(wi, collapse = ", ")
      }
    }
    if (isTRUE(any(ss, na.rm = TRUE)))
      cat(sprintf(paste0("  %-", labw, "s %s\n"), "seasonal spline:", lab_cov(ss)))
    if (isTRUE(any(sc, na.rm = TRUE)) || isTRUE(any(sa, na.rm = TRUE)))
      cat(sprintf(paste0("  %-", labw, "s %s\n"), "seasonal fields:",
                  paste(c(if (isTRUE(any(sc, na.rm = TRUE))) lab_cov(sc),
                          names(x$dat$flow)[sa]), collapse = ", ")))

    cat("\n")
  }

  ## kappa is a fixed scale factor (only kappa * alpha is identifiable), so it
  ## is never part of the estimates below -- report it separately so that it is
  ## visible which scale the taxis parameters refer to.
  kappa_fixed <- !is.null(x$map$logKappa) && all(is.na(x$map$logKappa))
  if (kappa_fixed && !is.null(x$pl$logKappa) && length(roles$tax) > 0L) {

    us <- tryCatch(units_space(x$dat), error = function(e) NA_character_)
    ut <- tryCatch(units_time(x$dat), error = function(e) NA_character_)

    kappa_unit <- if (length(us) == 1L && !is.na(us) && nzchar(us) &&
                        length(ut) == 1L && !is.na(ut) && nzchar(ut)) {
      paste0(" ", us, "^2/", ut)
    } else {
      ""
    }

    cat(sprintf(paste0("  %-", labw, "s %s\n"), "kappa (fixed scale):",
                paste0(signif(exp(x$pl$logKappa), ndigits), kappa_unit)))
    cat("\n")
  }

  sel <- .select_estimated_par(x$pl, x$map)
  keep <- sel$keep

  pl <- unlist(x$pl, use.names = FALSE)[keep]
  names(pl) <- sel$labels[keep]

  plsd_all <- unlist(x$plsd, use.names = FALSE)
  plsd <- if (length(plsd_all) == length(keep)) plsd_all[keep] else numeric(0)

  pllow <- pl - zscore * plsd
  plup <- pl + zscore * plsd

  cat(' Model parameter estimates w ', CI * 100, '% CI \n', sep = "")

  res <- round(cbind(pl, pllow, plup, plsd), ndigits)
  rownames(res) <- names(pl)
  if (length(pllow) > 0) {
    colnames(res) <- c("estimate","cilow","ciupp","sd")
  } else {
    colnames(res) <- c("estimate")
  }

  cat('',paste(capture.output(res), '\n'), '\n')

  invisible(NULL)
}


##' Summary plots for a fitted `admove` object
##'
##' @description
##' `plot_fit()` creates one or several diagnostic summary plots for a fitted
##' object of class `admove`. Depending on the selected `quantity`, the function
##' visualises habitat preference functions, taxis, diffusion, or parameter
##' estimates. Multiple quantities are arranged automatically in a multi-panel
##' layout.
##'
##' @param x A fitted object of class `admove`, as returned by [admove()].
##' @param quantity Character vector specifying which quantities to plot.
##'   Available options are:
##'   \describe{
##'     \item{`"pref"`}{Taxis habitat-preference function vs the field(s) of
##'       `conf$taxis`.}
##'     \item{`"taxis"`}{Taxis (movement direction and magnitude) in space.}
##'     \item{`"transport"`}{Transport by the flow fields plus the constant
##'       drift (direction and magnitude) in space, one panel per season.
##'       Skipped automatically when the model has none (no field in
##'       `conf$transport` and no constant drift, or every coefficient zero),
##'       since the whole field would be zero.}
##'     \item{`"advection"`}{Advection: taxis, transport and constant drift
##'       added up, one panel per season (see [plot_advection()]). Not drawn by
##'       default.}
##'     \item{`"dif"`}{Diffusion in space.}
##'     \item{`"pref_dif"`}{Diffusion as a function of the field(s) of
##'       `conf$diffusion`. Only informative when diffusion has more than one
##'       knot (`nknots_dif > 1`); with a single knot, or without diffusion
##'       fields, diffusion is constant and this panel is skipped
##'       automatically.}
##'     \item{`"par"`}{Estimated model parameters.}
##'   }
##'   Multiple quantities can be selected. The default includes `"pref_dif"`, so
##'   a covariate-dependent diffusion spline is shown automatically when present.
##'
##'   For the preference quantities (`"pref"` and `"pref_dif"`), a field whose
##'   spline coefficients are all fixed in the parameter map (all `NA`, i.e.
##'   nothing estimated for it) has no fitted preference relationship and its
##'   panel is omitted. If every field is fixed, or the model has no field in
##'   that role, the quantity contributes no panels.
##' @param plot_land Logical; if `TRUE`, land masses are added to spatial plots
##'   using [plot_land()]. Default: `FALSE`.
##' @param auto_layout Logical; if `TRUE`, graphical parameters are set and
##'   restored automatically, and plots are arranged in a multi-panel layout.
##'   Default: `TRUE`.
##' @param col Colours used in the plots. Defaults to `.est_line_cols(10)`:
##'   black, then colours that stay visible on the estimate surfaces.
##' @param cor_tax Optional scaling factor for taxis arrows. If `NULL`,
##'   a default scaling is used internally.
##' @param cor_dif Optional scaling factor for diffusion symbols. If `NULL`,
##'   a default scaling is used internally.
##' @param cor_transport,cor_adv Optional scaling factors for the transport and
##'   the advection arrows. If `NULL`, a default scaling is used internally.
##' @param asp Positive numeric value specifying the target aspect ratio
##'   (columns / rows) for the plot layout. Default: `2`.
##' @param plot.legend Integer controlling legend placement. If `1` (default),
##'   a shared legend is drawn in a separate panel below the plots. If `2`,
##'   the legend is added to the final plot panel.
##' @param bg Optional background colour for the plotting device. If `NULL`
##'   (default), the current background setting is used.
##' @param ... Additional arguments
##'
##' @details
##' The function is a wrapper around [plot_compare_one()] and is designed for
##' quick visual inspection of fitted models. If `auto_layout = TRUE`, the
##' plotting layout is determined automatically using [n2mfrow()], and graphical
##' parameters are reset after plotting.
##'
##' @return
##' Invisibly returns `NULL`. Called for its side effect of producing plots.
##'
##' @seealso [plot_compare_one()]
##'
##' @name plot_fit
##' @export
plot_fit <- function(x,
                     quantity = c("pref","taxis","transport",
                                  "pref_dif","dif",
                                  "par"),
                     plot_land = FALSE,
                     auto_layout = TRUE,
                     col = .est_line_cols(10),
                     cor_tax = NULL,
                     cor_dif = NULL,
                     cor_transport = NULL,
                     cor_adv = NULL,
                     asp = 2,
                     plot.legend = 1,
                     bg = NULL,
                     ...) {

  fit <- x

  fitlist <- list(fit)

  quantity <- match.arg(quantity, c("pref", "taxis", "transport", "advection",
                                    "pref_dif", "dif", "par"), several.ok = TRUE)
  nq <- length(quantity)

  if (!is.null(bg)) {
    par(bg = bg)
  }

  ncov <- if (!is.null(fit$dat$cov)) length(fit$dat$cov) else 1L
  ## Covariates whose spline coefficients are all fixed (mapped NA) contribute
  ## no fitted preference relationship, so their preference panels are dropped.
  ## A covariate is "active" if any of its coefficients across knots/seasons is
  ## estimated (non-NA in map).
  active_cov <- function(map_par, par_arr) {
    if (is.null(par_arr)) return(integer(0))
    d <- dim(par_arr)                       ## [nknots, ncov, nsea]
    if (is.null(map_par)) return(seq_len(d[2L]))
    m <- array(as.integer(map_par), dim = d)
    which(apply(m, 2L, function(z) any(!is.na(z))))
  }
  sel_tax <- active_cov(fit$map$alpha, fit$par$alpha)
  ## diffusion varies with the covariate only when it has more than one knot; with
  ## a single knot it is an estimated constant and the "pref_dif" panel is
  ## uninformative, so pref_dif is shown only for multi-knot, non-fixed covariates
  nknots_dif <- if (!is.null(fit$par$beta)) dim(fit$par$beta)[1L] else 1L
  sel_dif <- if (nknots_dif > 1L && !.roles(fit$dat, fit$conf)$dif_const) {
    active_cov(fit$map$beta, fit$par$beta)
  } else integer(0)
  ## the spatial components are drawn per season rather than per covariate, so
  ## active_cov() does not apply; the transport is dropped when the model has
  ## none at all, in which case every arrow and the whole field is zero
  has <- .advection_has(fit)
  has[c("transport", "constant")] <- has[c("transport", "constant")] &
    .transport_active(fit)
  n_sea <- function(q) {
    comps <- .quantity_components(q)
    if (!any(has[comps])) 0L else as.integer(.advection_seasons(fit, comps)$n)
  }
  panels_per_q <- vapply(quantity, function(q) {
    if (q == "pref") length(sel_tax)
    else if (q %in% c("taxis", "transport", "advection")) n_sea(q)
    else if (q == "pref_dif") length(sel_dif)
    else 1L
  }, integer(1L))
  total_panels <- sum(panels_per_q)

  if (total_panels == 0L) {
    warning("Nothing to plot: all requested quantities have zero panels ",
            "(e.g. only preference quantities were selected but every covariate ",
            "is fixed/mapped, or only transport was selected for a model fitted ",
            "without it). Nothing drawn.")
    return(invisible(NULL))
  }

  if (auto_layout) {
    opar <- par(no.readonly = TRUE)
    on.exit(par(opar))
    mfrow <- n2mfrow(total_panels, asp = asp)
    par(mar = c(4.5,4,1,1)+0.1, oma = c(1,1,1,1))
    if(as.integer(plot.legend) == 1){
      layout(rbind(matrix(seq_len(max(total_panels, prod(mfrow))),
                          nrow = mfrow[1],
                          ncol = mfrow[2],
                          byrow = TRUE),
                   rep(total_panels + 1L, mfrow[2])),
             heights = c(rep(1, mfrow[1]), 0.15))
    }else{
      ## pad to the full grid so an odd panel count does not warn/recycle;
      ## unused regions (> total_panels) are simply left blank
      layout(matrix(seq_len(prod(mfrow)),
                    nrow = mfrow[1],
                    ncol = mfrow[2],
                    byrow = TRUE))
    }
  }

  panel_start <- cumsum(c(0L, panels_per_q[-nq]))
  all_labs <- if (nq > 1L) LETTERS[seq_len(total_panels)] else NULL
  for(i in 1:nq){
    if (panels_per_q[i] == 0L) next   ## all covariates fixed (e.g. pref_dif with a single knot)
    q_labs <- if (!is.null(all_labs)) all_labs[panel_start[i] + seq_len(panels_per_q[i])] else NULL
    q_select <- if (quantity[i] == "pref") sel_tax
                else if (quantity[i] == "pref_dif") sel_dif
                else NULL
    plot_compare_one(fitlist,
                     quantity = quantity[i],
                     col = col,
                     plot.legend = as.integer(plot.legend) == 2 && i == nq,
                     plot_land = plot_land,
                     auto_layout = TRUE,
                     panel_lab = q_labs,
                     select = q_select,
                     cor_tax = cor_tax,
                     cor_dif = cor_dif,
                     cor_transport = cor_transport,
                     cor_adv = cor_adv,
                     bg = bg)
  }
}




## Internal functions -----------------------------------------------------------------

## TRUE when a fitted object carries a non-zero transport or constant drift: it
## was fitted with them and at least one gamma or constant-drift coefficient is
## non-zero. Fixed (mapped NA) but non-zero coefficients still produce a real
## field, so the test is on the values rather than on the map. Without them,
## or with every coefficient at zero, the field is identically zero everywhere
## and there is nothing to draw -- plot_fit() drops the panels in that case.
.transport_active <- function(fit) {

  if (!.use_transport(fit$dat, fit$conf)) return(FALSE)

  est <- function(nm) if (!is.null(fit$pl[[nm]])) fit$pl[[nm]] else fit$par[[nm]]
  vals <- c(est("gamma"), est("drift_const"))
  if (length(vals) == 0L) return(FALSE)

  any(vals != 0, na.rm = TRUE)
}


## kappa enters the likelihood only as kappa * grad(h), and h is linear in
## alpha, so rescaling (kappa, alpha) -> (c * kappa, alpha / c) leaves the
## objective unchanged: the two are exactly confounded and the Hessian is
## singular in that direction. The default map fixes logKappa; warn if a
## user-supplied map frees it again.
##
## The one exception is a map that holds some alpha coefficient at a non-zero
## value. That pins the scale of alpha, kappa becomes identifiable, and the
## warning would be wrong -- so it is skipped in that case.
.check_kappa_map <- function(par, map, conf) {

  if (is.null(par$alpha) || is.null(par$logKappa)) return(invisible(NULL))

  kappa_free <- is.null(map$logKappa) || !all(is.na(map$logKappa))
  if (!kappa_free) return(invisible(NULL))

  alpha_fixed <- if (is.null(map$alpha)) {
    rep(FALSE, length(par$alpha))
  } else {
    is.na(map$alpha)
  }
  anchored <- any(alpha_fixed & as.vector(par$alpha) != 0)
  if (anchored) return(invisible(NULL))

  warning("logKappa is not fixed in 'map', but kappa is confounded with alpha: ",
          "only the product kappa * alpha is identifiable, so the likelihood is ",
          "flat along that direction and the Hessian is singular. Estimates and ",
          "standard errors cannot be trusted. Fix it with ",
          "map$logKappa <- factor(NA) (the default_map() behaviour) and set the ",
          "scale via par$logKappa instead. See ?default_par.",
          call. = FALSE)

  invisible(NULL)
}

## Check that the taxis and diffusion knot matrices are consistent with the
## number of covariate fields and with the spline-coefficient arrays. A common
## trap is to call setup_data(), then overwrite dat$knots_tax or dat$knots_dif
## by hand without regenerating par -- the mismatch would otherwise surface as
## an opaque subscript error deep inside the likelihood.
.check_knots_dims <- function(dat, par, conf) {

  if (is.null(dat$cov)) return(invisible(NULL))

  ncov <- length(dat$cov)

  check_knots <- function(knots, knots_name) {

    if (is.null(knots)) {
      stop("dat$cov has ", ncov, " covariate(s) but dat$", knots_name,
           " is NULL. Provide a knot matrix with one column per covariate, ",
           "or regenerate the data with setup_data().", call. = FALSE)
    }

    if (!is.matrix(knots)) {
      stop("dat$", knots_name, " must be a matrix (knots in rows, one column ",
           "per covariate), but it is a ", class(knots)[1L], ".",
           call. = FALSE)
    }

    if (ncol(knots) != ncov) {
      stop("dat$", knots_name, " has ", ncol(knots), " column(s) but dat$cov ",
           "has ", ncov, " covariate(s); they must match (one knot ",
           "column per covariate). Did you edit dat$", knots_name,
           " after setup_data() without matching the fields?", call. = FALSE)
    }

    invisible(NULL)
  }

  check_knots(dat$knots_tax, "knots_tax")
  check_knots(dat$knots_dif, "knots_dif")

  ## the coefficient arrays must match the fields of their role
  roles <- .roles(dat, conf)
  kn <- .role_knots(dat, roles)
  regen <- paste0("Regenerate the parameters with par <- default_par(dat, conf) ",
                  "and the map with map <- default_map(dat, conf, par) after ",
                  "changing the roles (conf$taxis, conf$diffusion, ",
                  "conf$transport) or the knots.")
  check_coef <- function(knots, coef, coef_name, role) {
    want <- if (is.null(knots)) c(0L, 0L) else dim(knots)
    have <- if (is.null(coef)) c(0L, 0L) else dim(coef)[1:2]
    if (!identical(as.integer(want), as.integer(have))) {
      stop("par$", coef_name, " is ",
           if (is.null(coef)) "absent" else paste(have, collapse = " x "),
           " (knots x fields), but ", role, " implies ",
           if (is.null(knots)) "none" else paste(want, collapse = " x "),
           ". ", regen, call. = FALSE)
    }
  }
  check_coef(if (length(roles$tax) > 0L) kn$tax, par$alpha, "alpha",
             "conf$taxis")
  check_coef(kn$dif, par$beta, "beta",
             if (roles$dif_const) "a constant diffusion (no conf$diffusion fields)"
             else "conf$diffusion")
  nadv <- if (is.null(par$gamma)) 0L else dim(par$gamma)[2L]
  if (nadv != length(roles$transport)) {
    stop("par$gamma has ", nadv, " field(s), but conf$transport has ",
         length(roles$transport), ". ", regen, call. = FALSE)
  }

  invisible(NULL)
}

## Which elements of the parameter list are estimated, and how to label them.
##
## Elements of a parameter that share a map level are a single estimated
## parameter -- they contribute one entry to opt$par and always carry identical
## estimates and standard errors -- so only the first element of each level is
## kept. The label lists all element indices the level covers (e.g. "gamma3,6"),
## following the naming of unlist(pl): no index for length-one parameters.
##
## Returns a list with 'keep' (logical, over unlist(pl)) and 'labels'
## (character, same length).
.select_estimated_par <- function(pl, map) {

  keep <- vector("list", length(pl))
  labels <- vector("list", length(pl))
  names(keep) <- names(labels) <- names(pl)

  for (nm in names(pl)) {

    n <- length(unlist(pl[[nm]]))
    mp <- map[[nm]]

    lab <- function(ii) paste0(nm, if (n > 1) paste(ii, collapse = ",") else "")

    ## no map entry: every element is estimated on its own
    if (is.null(mp)) {
      keep[[nm]] <- rep(TRUE, n)
      labels[[nm]] <- vapply(seq_len(n), lab, character(1))
      next
    }

    ## empty or malformed map entry: nothing to report
    if (length(mp) != n) {
      keep[[nm]] <- rep(FALSE, n)
      labels[[nm]] <- rep(NA_character_, n)
      next
    }

    mp <- as.character(mp)
    k <- rep(FALSE, n)
    l <- rep(NA_character_, n)

    for (lev in unique(mp[!is.na(mp)])) {
      ii <- which(mp == lev)
      k[ii[1L]] <- TRUE
      l[ii[1L]] <- lab(ii)
    }

    keep[[nm]] <- k
    labels[[nm]] <- l
  }

  list(keep = unlist(keep, use.names = FALSE),
       labels = unlist(labels, use.names = FALSE))
}


## Display labels for the estimated parameters of a fitted or simulated object,
## looked up by the element names of unlist(pl) (e.g. "gamma3" -> "gamma3,6").
## Keeps summary() and plot_compare(quantity = "par") referring to coupled
## parameters in the same way. Keys without a label are returned unchanged.
.par_display_labels <- function(x, keys) {

  pl <- if (inherits(x, "admove_sim")) x$par_true else x$pl
  if (is.null(pl) || is.null(x$map)) return(keys)

  sel <- .select_estimated_par(pl, x$map)

  lookup <- sel$labels[sel$keep]
  names(lookup) <- names(unlist(pl))[sel$keep]

  out <- unname(lookup[keys])
  out[is.na(out)] <- keys[is.na(out)]
  out
}


## The fitted parameter list of an admove object, in the full parameter shape
## (fixed entries included). admove() stores this as `pl` either from sdreport()
## or from .get_pl_from_opt(), so it is available whether or not do_sdreport was
## run; the fallback covers objects that predate that.
##
## Plotting code must use this rather than reshaping opt$par by hand: opt$par
## holds only the FREE parameters, and which ones those are depends entirely on
## the map. Assuming "the first row is fixed and the rest are free" is right for
## the default alpha map, wrong for beta (.make_beta_map() frees the intercept
## of one covariate and fixes the others), and wrong for any hand-edited map.
.fitted_par <- function(x) {

  if (!is.null(x$pl)) return(x$pl)

  .get_pl_from_opt(x$par, x$map, x$opt)
}


.get_pl_from_opt <- function(par, map, opt) {

  pl <- par
  onm <- names(opt$par)

  ## opt$par holds one value per map level (in level order) for mapped
  ## parameters, and one per element for parameters without a map entry
  for (nm in names(par)) {
    ind <- which(onm == nm)
    if (length(ind) == 0) next()
    mp <- map[[nm]]
    if (is.null(mp)) {
      pl[[nm]][] <- opt$par[ind]
    } else {
      code <- as.integer(factor(mp))
      free <- !is.na(code)
      pl[[nm]][free] <- opt$par[ind][code[free]]
    }
  }

  pl
}

## Exact AD Hessian of the fixed effects, for RTMB::sdreport(hessian.fixed=).
## Returns NULL whenever it cannot be produced, so the caller falls back to
## sdreport()'s own finite-difference default.
##
## The evaluation point is derived exactly as TMB::sdreport() derives par.fixed,
## so the two paths are comparable: obj$env$last.par.best, minus the random
## effects if there are any. admove never uses random effects, but the check
## costs nothing and keeps this correct if that ever changes -- obj$he() is the
## Hessian of the inner objective, not of the Laplace approximation, so it must
## not be used in that case.
.get_ad_hessian <- function(obj) {

  if (is.null(obj) || !is.function(obj$he)) return(NULL)

  rand <- obj$env$random
  if (!is.null(rand) && length(rand) > 0) return(NULL)

  par_fixed <- obj$env$last.par.best
  if (is.null(par_fixed)) return(NULL)

  hess <- try(obj$he(par_fixed), silent = TRUE)
  if (inherits(hess, "try-error")) return(NULL)
  if (!is.matrix(hess)) return(NULL)
  if (nrow(hess) != length(par_fixed) || ncol(hess) != length(par_fixed)) return(NULL)

  hess
}


## Newton steps from the nlminb optimum, at most n. Each is kept only if the
## Hessian is positive definite, the step stays within the bounds, max|g|
## decreases and the objective does not rise by more than rel_tol (relative;
## at the optimum the change is at the level of round-off). The accepted point
## is written to obj$env$last.par.best as well as opt, because sdreport(),
## the predictions and the reports all read last.par.best. See
## dev/code_notes.org, "Convergence checks".
.newton_steps <- function(obj, opt, n, lower, upper, ad_hessian = TRUE,
                          rel_tol = 1e-10) {

  n <- if (is.null(n)) 0L else as.integer(n)
  p <- opt$par
  f <- opt$objective
  g <- tryCatch(as.numeric(obj$gr(p)), error = function(e) NULL)
  steps <- data.frame(step = 0L, objective = f,
                      max_gradient = if (is.null(g)) NA_real_ else max(abs(g)))
  out <- list(opt = opt, steps = steps)
  if (n < 1L || length(p) == 0L || is.null(g) || !all(is.finite(g)) ||
        !is.finite(f)) {
    return(out)
  }
  rand <- obj$env$random
  if (!is.null(rand) && length(rand) > 0) return(out)

  lower <- rep_len(as.numeric(unlist(lower)), length(p))
  upper <- rep_len(as.numeric(unlist(upper)), length(p))

  for (k in seq_len(n)) {
    H <- if (isTRUE(ad_hessian) && is.function(obj$he)) {
      tryCatch(obj$he(p), error = function(e) NULL)
    } else {
      tryCatch(stats::optimHess(p, obj$fn, obj$gr), error = function(e) NULL)
    }
    if (!is.matrix(H) || any(!is.finite(H))) break
    L <- tryCatch(chol((H + t(H)) / 2), error = function(e) NULL)
    if (is.null(L)) break
    p_new <- p - as.numeric(backsolve(L, forwardsolve(t(L), g)))
    names(p_new) <- names(p)
    if (any(p_new < lower | p_new > upper, na.rm = TRUE)) break
    f_new <- obj$fn(p_new)
    g_new <- tryCatch(as.numeric(obj$gr(p_new)), error = function(e) NULL)
    if (!is.finite(f_new) || is.null(g_new) || !all(is.finite(g_new)) ||
          max(abs(g_new)) >= max(abs(g)) ||
          f_new > f + rel_tol * max(1, abs(f))) {
      break
    }
    p <- p_new
    f <- f_new
    g <- g_new
    steps <- rbind(steps, data.frame(step = k, objective = f,
                                     max_gradient = max(abs(g))))
  }

  if (nrow(steps) > 1) {
    opt$par <- p
    opt$objective <- f
  }
  ## also after a rejected step: fn() moves last.par.best to any lower value it
  ## sees, which need not be the point returned
  obj$env$last.par.best <- opt$par
  obj$env$value.best <- opt$objective
  ## leave the tape evaluated at the estimates, as nlminb would
  obj$fn(opt$par)

  list(opt = opt, steps = steps)
}


## Largest absolute gradient component at `par`, or NA when it cannot be
## evaluated (e.g. every parameter fixed in the map, so there is nothing to
## differentiate).
.max_abs_gradient <- function(obj, par) {

  if (is.null(obj) || !is.function(obj$gr)) return(NA_real_)
  if (length(par) == 0) return(0)

  g <- tryCatch(obj$gr(par), error = function(e) NULL)
  if (is.null(g) || length(g) == 0) return(NA_real_)

  max(abs(as.numeric(g)))
}


## AD against central finite-difference gradient at the estimates. fn() moves
## obj$env$last.par.best to any lower value it evaluates, and sdreport(), the
## predictions and the reports read last.par.best, so it is put back on
## opt$par (as in .newton_steps()). Tolerances as in the IOTC
## check_fit_smooth(). See dev/code_notes.org, "Convergence checks".
.fd_h <- 1e-6

.fd_gradient <- function(obj, opt, h = .fd_h) {

  p <- opt$par
  if (is.null(obj) || !is.function(obj$fn) || length(p) == 0) return(NULL)
  on.exit(obj$env$last.par.best <- p, add = TRUE)

  g_ad <- tryCatch(as.numeric(obj$gr(p)), error = function(e) NULL)
  if (length(g_ad) != length(p)) return(NULL)
  g_fd <- vapply(seq_along(p), function(j) {
    a <- p
    b <- p
    a[j] <- a[j] + h
    b[j] <- b[j] - h
    fa <- tryCatch(obj$fn(a), error = function(e) NaN)
    fb <- tryCatch(obj$fn(b), error = function(e) NaN)
    (fa - fb) / (2 * h)
  }, numeric(1))
  obj$fn(p)

  ok <- is.finite(g_fd) & abs(g_ad - g_fd) <= 0.01 * abs(g_fd) + 0.01
  data.frame(par = .par_labels(names(p)), ad = g_ad, fd = g_fd, ok = ok,
             row.names = NULL)
}


## Ids of the tags whose predicted KF positions are held at the edge of the
## covariate field at `par` (see conf$kf_boundary), from the per-tag distance
## reported by nll(). Empty when nothing is clamped, for the CTMC engine, and when
## the report cannot be evaluated.
.boundary_tags <- function(obj, par, ids) {

  if (is.null(obj) || !is.function(obj$report)) return(character(0))

  excess <- tryCatch(obj$report(par)$boundary_excess, error = function(e) NULL)

  .boundary_ids(excess, ids)
}


.boundary_ids <- function(excess, ids) {
  if (is.null(excess) || length(excess) != length(ids)) return(character(0))
  ids[is.finite(excess) & excess > 1e-8]
}


.boundary_warning <- function(ids) {
  n <- length(ids)
  paste0("At the estimates, the predicted positions of ", n, " tag(s) (",
         paste(utils::head(ids, 5), collapse = ", "),
         if (n > 5) paste0(", ... and ", n - 5, " more"),
         ") leave the covariate field and are held at its edge ",
         "(conf$kf_boundary = \"clamp\"). The fit depends on this boundary ",
         "treatment, which usually points to an unrealistic taxis or transport ",
         "field near the edge: check the preference functions, use fewer knots, ",
         "or extend the covariate field.")
}


## Convergence checks of a fit: TRUE = pass, FALSE = fail, NA = not checked
## (no sdreport, or the quantity is not stored in the fit). A fit passes only
## if no check is FALSE. See dev/code_notes.org, "Convergence checks".
.convergence_checks <- function(fit) {

  opt <- fit$opt
  max_gradient <- fit$max_gradient
  if (is.null(max_gradient)) max_gradient <- .max_abs_gradient(fit$obj, opt$par)
  grad_tol <- if (is.null(fit$grad_tol)) 1e-3 else fit$grad_tol
  sdrep <- fit$sdrep
  has_sdrep <- inherits(sdrep, "sdreport")

  c(optimizer = isTRUE(opt$convergence == 0),
    objective = isTRUE(is.finite(opt$objective)),
    gradient = isTRUE(max_gradient < grad_tol),
    bounds = if (is.null(fit$at_bound)) NA else length(fit$at_bound) == 0,
    smooth = if (is.null(fit$fd_gradient)) NA else all(fit$fd_gradient$ok),
    hessian = if (has_sdrep) isTRUE(sdrep$pdHess) else NA,
    se = if (has_sdrep) all(is.finite(.se_fixed(sdrep))) else NA)
}


## a negative variance (indefinite Hessian) gives NaN, not a warning
.se_fixed <- function(sdrep) {
  suppressWarnings(sqrt(diag(as.matrix(sdrep$cov.fixed))))
}


.convergence_verdict <- function(checks) {
  if (any(!checks, na.rm = TRUE)) return("fail")
  if (anyNA(checks)) return("partial")
  "pass"
}


## One label per check, for summarise_fit() and .convergence_message()
.convergence_labels <- function(fit) {

  max_gradient <- fit$max_gradient
  if (is.null(max_gradient)) max_gradient <- .max_abs_gradient(fit$obj, fit$opt$par)
  grad_tol <- if (is.null(fit$grad_tol)) 1e-3 else fit$grad_tol
  n_bad_se <- if (inherits(fit$sdrep, "sdreport")) {
    sum(!is.finite(.se_fixed(fit$sdrep)))
  } else 0

  list(optimizer = paste0("optimizer: ", fit$opt$message),
       objective = "objective finite",
       gradient = paste0("max|gradient| ", signif(max_gradient, 3),
                         " (tolerance ", signif(grad_tol, 3), ")"),
       bounds = if (length(fit$at_bound) > 0) {
         paste0("estimates at a bound: ", paste(fit$at_bound, collapse = ", "))
       } else "no estimate at a bound",
       smooth = .fd_label(fit$fd_gradient),
       hessian = "Hessian positive definite",
       se = if (n_bad_se > 0) {
         paste0("standard errors finite (", n_bad_se, " not finite)")
       } else "standard errors finite")
}


.fd_label <- function(fd) {
  if (is.null(fd) || all(fd$ok)) {
    return("AD gradient = finite differences")
  }
  bad <- which(!fd$ok)
  paste0("AD gradient != finite differences (objective jagged?) for ",
         paste0(fd$par[bad], ": ", signif(fd$ad[bad], 2), " vs ",
                signif(fd$fd[bad], 2), collapse = ", "))
}


.convergence_message <- function(fit, checks) {

  verdict <- .convergence_verdict(checks)
  if (identical(verdict, "pass")) return("Model passed all convergence checks.")

  lab <- .convergence_labels(fit)
  if (identical(verdict, "partial")) {
    return(paste0("Model passed the convergence checks that were run; not checked: ",
                  paste(names(checks)[is.na(checks)], collapse = ", "), "."))
  }

  failed <- names(checks)[!is.na(checks) & !checks]
  paste0("Model did not pass convergence checks: ",
         paste(unlist(lab[failed]), collapse = "; "),
         ". Estimates and uncertainties cannot be trusted; see summary().")
}


## Labels for a vector of estimated parameters: name plus index within the name
## (alpha1, alpha2, beta1, ...), as names(opt$par) repeats the name.
.par_labels <- function(nms) {
  paste0(nms, stats::ave(seq_along(nms), nms, FUN = seq_along))
}


## Estimated parameters within a relative 1e-8 of a finite lower or upper bound.
## NULL (not checked) when the bounds do not line up one-to-one with 'par';
## .bounds_from_map() gives one bound per estimated parameter, so this only
## happens with bounds built some other way.
.at_bound <- function(par, lower, upper) {

  lower <- as.numeric(unlist(lower))
  upper <- as.numeric(unlist(upper))
  if (!any(is.finite(c(lower, upper)))) return(character(0))
  if (length(lower) != length(par) || length(upper) != length(par)) return(NULL)
  tol <- 1e-8 * pmax(1, abs(par))
  hit <- (is.finite(lower) & par <= lower + tol) |
    (is.finite(upper) & par >= upper - tol)

  .par_labels(names(par))[which(hit)]
}


.get_lower_bounds <- function(par){
  lower <- lapply(par, function(z) {
    z[] <- -Inf
    z
  })
  lower
}

.get_upper_bounds <- function(par){
  upper <- lapply(par, function(z) {
    z[] <- Inf
    z
  })
  upper
}



## s3 methods -------------------------------------------------------------------------

##' @rdname plot_fit
##' @export
plot.admove <- function(x, ...) {
  plot_fit(x, ...)
  return(invisible(NULL))
}

##' @rdname print-admove
##' @method print admove
##' @export
print.admove <- function(x, ...) {
  tmp <- x
  attributes(tmp) <- NULL
  NextMethod("print", tmp, ...)
}


##' @method summary admove
##' @rdname summarise_fit
##' @export
summary.admove <- function(object, ...) {
  summarise_fit(object, ...)
}


##' Log-likelihood of a fitted admove model
##'
##' @description
##' Extracts the log-likelihood from a fitted \code{admove} model. The result
##' can be passed to [stats::AIC()] or [stats::BIC()], or used for likelihood
##' ratio tests.
##'
##' @param object A fitted model object of class \code{"admove"}.
##' @param ... Currently unused.
##'
##' @return An object of class \code{"logLik"} with attributes \code{df}
##'   (number of estimated parameters) and \code{nobs} (number of used
##'   observations).
##'
##' @examples
##' fit <- admove(skjepo$sim, do_sdreport = FALSE)
##' logLik(fit)
##' AIC(fit)
##' BIC(fit)
##'
##' @importFrom stats logLik
##' @method logLik admove
##' @export
logLik.admove <- function(object, ...) {
  ll <- -object$opt$objective
  k <- length(object$opt$par)
  tags <- object$dat$tags
  if (is.data.frame(tags)) {
    nobs <- sum(tags$use == 1L, na.rm = TRUE)
  } else {
    nobs <- sum(vapply(tags, function(t) sum(t$use == 1L, na.rm = TRUE), integer(1L)))
  }
  structure(ll, df = k, nobs = nobs, class = "logLik")
}


##' Description of model
##'
##' @description Writes a string to install the version of the package which was
##'     used to run the model.
##'
##' @param fit A fitted admove list of class `admove` as returned by the
##'     function [admove].
##' @param ... Additional parameters to be passed to [message].
##'
##' @export
model_version_info <-function(fit, ...){
    .check_class(fit, "admove")

    ret <- c(
        '# The fit was run with a specific version of admove package.',
        '# If in the mean time version on your system has been updated',
        '# you can revert back to the version used by inserting this:',
        '',
        paste0('devtools::install_github("tokami/admove@',
               attr(fit, "RemoteSha"),'")'),
        '',
        '# right before the admove package is loaded'
    )

    message(ret, ...)
}
