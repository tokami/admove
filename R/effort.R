## Main functions ---------------------------------------------------------------------

##' Prepare capture effort fields for admove
##'
##' @description
##' `prep_effort()` converts gridded capture effort into an object of class
##' `admove_effort`, the input for the effort module of \emph{admove}. Effort
##' describes where and when animals can be captured -- fishing effort by fleet,
##' trapping or hunting effort by method -- and makes the probability that a
##' tag is recovered vary in space and time.
##'
##' Each effort type (fleet, gear, trapping method, ...) is stored as its own
##' x × y × time array, exactly like a covariate (see [prep_cov()]), so the
##' effort grid can differ from the model grid and from the covariate grids.
##'
##' @param x Effort data. One of
##'   \itemize{
##'     \item a long data frame with one row per cell, time and effort type
##'       (see `names`),
##'     \item a 3-D array (x, y, time) or an `admove_cov` object for a single
##'       effort type,
##'     \item a (named) list of such arrays or `admove_cov` objects, one per
##'       effort type; elements may also be `admove_effort` objects (e.g. from
##'       [prep_detectors()]), whose effort types are taken over with their
##'       kind and detectors, or
##'     \item an existing `admove_effort` object, which is returned unchanged.
##'   }
##' @param names For a data frame: named character vector mapping the columns,
##'   `c(x = "...", y = "...", t = "...", effort = "...")`, optionally with
##'   `effort_type = "..."`. Without `effort_type` all rows belong to one effort
##'   type.
##' @param effort_types Optional character vector of effort type names. By
##'   default the list names, the levels of the `effort_type` column, or
##'   `type1`, `type2`, ... are used. The names must match the `effort_type`
##'   column of the tags.
##' @param effort_is_total Logical; if `TRUE`, the values are totals per time
##'   slice (e.g. fishing days per month) and are divided by the slice duration,
##'   so that effort is an intensity per model time unit. Use this when slices
##'   differ in length. Default: `FALSE`.
##' @param kind What an event of the effort type does to the animal, one value
##'   for all types or one per type: `"capture"` (default) removes it -- fishing,
##'   trapping, hunting -- and `"detection"` only records it -- acoustic
##'   receivers, observers, cameras, resighting effort. See Details.
##' @param date_decimal,date_format,date_origin,tz Passed to [prep_cov()] to
##'   convert the time labels into model time.
##' @param sref,tref Optional spatial and temporal reference.
##' @param verbose Logical; print informative messages. Default: `TRUE`.
##'
##' @details
##' The time labels of an effort field are slice \strong{start} times: slice
##' \eqn{j} covers \eqn{[t_j, t_{j+1})}, and the last slice lasts as long as the
##' spacing before it. Outside the effort time range the capture rate is zero. A
##' field with a single time slice applies to all times.
##'
##' Missing values are treated as zero effort. Negative values are an error.
##'
##' The capture rate of effort type \eqn{e} is
##' \deqn{F_e(x, t) = q_e \exp(\mathrm{trend}_e (t - t_0)) \, g(E_e(x, t)),}
##' where \eqn{g} is the link selected by `conf$effort_link` (`"linear"`:
##' \eqn{g(E) = E}; `"power"`: \eqn{g(E) = E^b}). Because \eqn{F} is a rate per
##' model time unit, effort should be an intensity per time unit; use
##' `effort_is_total = TRUE` for totals per slice of unequal length.
##'
##' \strong{Detection effort} (`kind = "detection"`) uses the same rate,
##' \eqn{\lambda_e(x, t)}, as an intensity of detections that do not remove the
##' animal. It applies to mark-resight tags (`tag_type = "s"`), which are then
##' \emph{monitored} by every detection effort type: their rows with an
##' `effort_type` of a detection type are detections, and the times between them
##' are informative non-detections. With the CTMC engine a detection adds
##' \eqn{\log \lambda_e} at the position, and the survival between
##' observations includes \eqn{\exp(-\int \lambda)}, the probability of no
##' detection. Detection types do not enter the capture hazard, and their
##' reporting rate is ignored. With the Kalman filter, detection rows are
##' ordinary position observations and non-detections are not used. Detection
##' rows are taken as the complete detection record: thinning them (e.g. one
##' row per day) makes the non-detection term too optimistic and the estimated
##' rate a rate of the recorded rows.
##'
##' @return An object of class `admove_effort` (inheriting from
##'   `admove_cov_list`): a named list with one `admove_cov` array per effort
##'   type.
##'
##' @seealso [setup_data()], [set_tag_rates()], [sim_effort()]
##'
##' @examples
##' eff <- array(runif(5 * 5 * 3), dim = c(5, 5, 3),
##'              dimnames = list(1:5, 1:5, 0:2))
##' effort <- prep_effort(list(longline = eff))
##'
##' @keywords internal
##' @noRd
prep_effort <- function(x,
                        names = NULL,
                        effort_types = NULL,
                        effort_is_total = FALSE,
                        kind = "capture",
                        date_decimal = FALSE,
                        date_format = NULL,
                        date_origin = NULL,
                        tz = "UTC",
                        sref = NULL,
                        tref = NULL,
                        verbose = TRUE) {

  .check_experimental()
  if (inherits(x, "admove_effort")) return(x)

  if (inherits(x, "data.frame")) {
    x <- .effort_df_2_arrays(x, names)
  }

  ## a list holding admove_effort objects: flatten, keeping kind and detectors
  if (is.list(x) && !is.array(x) && !inherits(x, "admove_cov") &&
        any(vapply(x, inherits, logical(1), "admove_effort"))) {
    return(.combine_effort(x, effort_types = effort_types, kind = kind,
                           effort_is_total = effort_is_total,
                           date_decimal = date_decimal, date_format = date_format,
                           date_origin = date_origin, tz = tz, sref = sref,
                           tref = tref, verbose = verbose))
  }

  if (inherits(x, "admove_cov_list") || (is.list(x) && !is.array(x))) {
    lst <- unclass(x)
    attributes(lst) <- list(names = base::names(x))
  } else {
    lst <- list(x)
  }

  if (length(lst) == 0) stop("No effort fields provided.", call. = FALSE)
  kind <- .check_effort_kind(kind, length(lst))

  nms <- effort_types
  if (is.null(nms)) nms <- base::names(lst)
  if (is.null(nms) || any(!nzchar(nms))) nms <- paste0("type", seq_along(lst))
  if (length(nms) != length(lst)) {
    stop("'effort_types' has ", length(nms), " entries but ", length(lst),
         " effort fields were provided.", call. = FALSE)
  }
  if (anyDuplicated(nms)) stop("Effort type names must be unique.", call. = FALSE)

  res <- lapply(seq_along(lst), function(i) {
    xi <- lst[[i]]
    if (!inherits(xi, "admove_cov")) {
      xi <- prep_cov(xi,
                     date_decimal = date_decimal,
                     date_format = date_format,
                     date_origin = date_origin,
                     tz = tz,
                     sref = sref,
                     tref = tref,
                     layers = "time",
                     verbose = verbose)
    } else {
      if (!is.null(sref)) xi <- add_sref(xi, sref, verbose = verbose)
      if (!is.null(tref)) xi <- add_tref(xi, tref, verbose = verbose)
    }

    if (any(xi < 0, na.rm = TRUE)) {
      stop("Negative effort values in effort type '", nms[i], "'.", call. = FALSE)
    }
    n_na <- sum(is.na(xi))
    if (n_na > 0) {
      xi[is.na(xi)] <- 0
      if (verbose) message(n_na, " missing effort value(s) of effort type '",
                           nms[i], "' set to 0.")
    }

    if (isTRUE(effort_is_total)) {
      tt <- as.numeric(dimnames(xi)[[3]])
      if (length(tt) < 2) {
        if (verbose) message("Effort type '", nms[i], "' has a single time slice; ",
                             "'effort_is_total' has no effect.")
      } else {
        dur <- .slice_durations(tt)
        for (j in seq_along(tt)) xi[, , j] <- xi[, , j] / dur[j]
      }
    }
    xi
  })
  base::names(res) <- nms

  res <- .add_class(res, "admove_cov_list")
  res <- .add_class(res, "admove_effort")
  attr(res, "sref") <- try(sref(res[[1]]), silent = TRUE)
  if (inherits(attr(res, "sref"), "try-error")) attr(res, "sref") <- NULL
  attr(res, "tref") <- try(tref(res[[1]]), silent = TRUE)
  if (inherits(attr(res, "tref"), "try-error")) attr(res, "tref") <- NULL
  attr(res, "kind") <- stats::setNames(kind, nms)

  res
}


## Kind of every effort type: "capture" (removes the animal) or "detection"
.effort_kinds <- c("capture", "detection")

.check_effort_kind <- function(kind, n) {
  if (!is.character(kind) || anyNA(kind) || !all(kind %in% .effort_kinds)) {
    stop("'kind' must be \"capture\" or \"detection\" (one value or one per ",
         "effort type).", call. = FALSE)
  }
  if (length(kind) == 1L) kind <- rep(kind, n)
  if (length(kind) != n) {
    stop("'kind' has ", length(kind), " entries but there are ", n,
         " effort types.", call. = FALSE)
  }
  unname(kind)
}


## Indices of the effort types of one kind in dat (no dat$effort_kind: all
## capture effort)
.eff_types_of <- function(dat, kind) {
  k <- dat$effort_kind
  if (is.null(k)) k <- rep("capture", length(dat$effort))
  which(k == kind)
}


## Kind of the effort types of an admove_effort object; without the "kind"
## attribute all are capture effort
.get_effort_kind <- function(effort) {
  k <- attr(effort, "kind")
  if (is.null(k)) k <- rep("capture", length(effort))
  stats::setNames(as.character(k), base::names(effort))
}


## Combine admove_effort objects (and plain fields) into one admove_effort
.combine_effort <- function(x, effort_types = NULL, kind = "capture", ...) {
  parts <- lapply(seq_along(x), function(i) {
    xi <- x[[i]]
    if (inherits(xi, "admove_effort")) return(xi)
    nm <- base::names(x)[i]
    prep_effort(stats::setNames(list(xi), if (is.null(nm) || !nzchar(nm)) NULL else nm),
                kind = if (length(kind) == length(x)) kind[i] else kind[1], ...)
  })
  fields <- do.call(base::c, lapply(parts, function(p) {
    l <- unclass(p)
    attributes(l) <- list(names = base::names(p))
    l
  }))
  kinds <- unlist(lapply(parts, .get_effort_kind), use.names = FALSE)
  dets <- do.call(base::c, lapply(parts, function(p) {
    d <- attr(p, "detectors")
    if (is.null(d)) d <- stats::setNames(vector("list", length(p)), base::names(p))
    d
  }))
  nms <- if (is.null(effort_types)) base::names(fields) else effort_types
  if (length(nms) != length(fields)) {
    stop("'effort_types' has ", length(nms), " entries but ", length(fields),
         " effort fields were provided.", call. = FALSE)
  }
  if (anyDuplicated(nms)) stop("Effort type names must be unique.", call. = FALSE)
  base::names(fields) <- nms
  res <- .add_class(fields, "admove_cov_list")
  res <- .add_class(res, "admove_effort")
  attr(res, "sref") <- attr(parts[[1]], "sref")
  attr(res, "tref") <- attr(parts[[1]], "tref")
  attr(res, "kind") <- stats::setNames(kinds, nms)
  if (any(!vapply(dets, is.null, logical(1)))) {
    attr(res, "detectors") <- stats::setNames(unname(dets), nms)
  }
  res
}


##' Prepare detectors (e.g. acoustic receivers) as detection effort
##'
##' @description
##' `prep_detectors()` turns fixed detectors -- acoustic receivers, camera
##' traps, observer stations -- with their deployment periods into one detection
##' effort type (see [prep_effort()], `kind = "detection"`). Each detector
##' \eqn{r} detects an animal at distance \eqn{d} with the kernel
##' \deqn{k(d) = p_0 / (1 + \exp((d - d_{50}) / s)),}
##' and the effort field is the sum of the kernels of the detectors deployed at
##' a time, averaged over each cell of `grid`.
##'
##' @param x Data frame with one row per detector deployment: an id, its
##'   position and the start and end of the deployment (see `names`). A
##'   detector deployed several times has several rows with the same id; the
##'   deployments of one id must not overlap.
##' @param grid The model grid (see [create_grid()]).
##' @param names Named character vector mapping the columns,
##'   `c(id = "...", x = "...", y = "...", t_on = "...", t_off = "...")`.
##'   Defaults to these names. `t_off` may be `NA` or `Inf` for a detector that
##'   stays deployed.
##' @param p0 Detection kernel at distance zero.
##' @param d50 Distance at which the kernel is half of `p0`, in the units of the
##'   grid.
##' @param slope Width of the drop of the kernel around `d50`. Default
##'   `d50 / 5`.
##' @param effort_type Name of the effort type, used in the `effort_type`
##'   column of the tags.
##' @param subcell Number of quadrature points per cell side over which the
##'   kernel is averaged (`subcell^2` points per cell). `1` evaluates it at the
##'   cell centre only. Default `NULL`:
##'   chosen so that the points are at most `min(d50, slope) / 2` apart, between
##'   5 and 25 per side.
##' @param ping_rate Optional rate at which a tag transmits (pings, cues) per
##'   model time unit, e.g. `720` for a mean delay of 120 s with time in days.
##'   Given, the detection rate is the ping rate thinned by the probability
##'   that a ping is detected, \eqn{\gamma\, p\, k(d)}, with the kernel scaled
##'   to 1 at distance zero (`p0` is then only the starting value of \eqn{p}),
##'   and \eqn{p} is estimated (`logitDetP`) instead of \eqn{q} (see Details).
##' @param tref Optional time reference (see [prep_effort()]).
##' @param verbose Logical; print informative messages.
##'
##' @details
##' The detection rate of detector \eqn{r} is \eqn{q \, k_r(x)} with the
##' capture efficiency \eqn{q} of the effort type (`logQ`), so `conf$effort_link`
##' must be `"linear"` for this type: then the rate of all detectors is the rate
##' of the summed field. A tag row detected by a detector names it in a
##' `detector` column (matching `id`); the likelihood then weights the
##' position by that detector's kernel, not by the summed field. Rows without a
##' detector are weighted by the summed field and their position.
##'
##' \strong{Ping rate.} With `ping_rate` = \eqn{\gamma} the rate is
##' \eqn{\lambda_r(x) = \gamma\, p\, k_r(x)} with \eqn{k_r(0) = 1}: \eqn{q =
##' \gamma p} is bounded by the ping rate, and \eqn{p}, the probability that a
##' ping from right next to a detector is recorded, is estimated on the logit
##' scale (parameter `logitDetP`; `logQ` of the type is then fixed and not
##' used). This follows van Dam-Bates et al. (2026), who fix the cue rate
##' of the transmitters and estimate the detection probability. It separates
##' what is known (the transmitter's nominal rate) from what is not, and keeps
##' \eqn{q} from running off to infinity with binned detections, where a tag
##' heard in every bin only says that \eqn{q} is large. High ping rates make
##' the CTMC matrix exponential expensive (the uniformization terms grow with
##' the largest rate times the step), as van Dam-Bates et al. also note.
##'
##' \strong{Kernel over the cell.} The CTMC places an animal in a cell, not at a
##' point, so the rate it needs is the kernel averaged over the cell: the mean
##' rate of an animal anywhere in the cell. With receiver ranges of the order
##' of the cell size or smaller (acoustic receivers on a km grid), the kernel at
##' the cell centre can be far from that mean -- close to zero, or close to
##' `p0`, depending on where the receiver sits in its cell. The average is taken
##' over `subcell^2` points on a regular sub-grid of every cell. For a kernel
##' much narrower than a cell it approaches the fraction of the cell within
##' range, which is the cell-based detection function of van Dam-Bates et al.
##' (2026, their eq. 10: a detector detects only animals in its own cell)
##' with the range made explicit. The averaging does not account for land
##' within a cell or for land between a receiver and the animal.
##'
##' Times are model times (numeric), as in the tags. The simulator
##' ([sim_data()]) uses the rate of the likelihood: with `sim_engine = "ctmc"`
##' the animal is in a cell and is detected at the cell average; with
##' `sim_engine = "kf"` it has a continuous position and is detected at the
##' exact kernel there.
##'
##' @return An `admove_effort` object with one detection effort type; the
##'   detectors and the kernel are stored in `attr(, "detectors")`.
##'
##' @references
##' van Dam-Bates, P., Freshwater, C., Anderson, S. C. and Thorson, J. T.
##' (2026). Modelling animal movement using passive detections. arXiv
##' preprint arXiv:2611.38134. \doi{10.48550/arXiv.2611.38134}
##'
##' @seealso [prep_effort()], [setup_data()], [tag_occupancy()]
##'
##' @examples
##' grid <- create_grid(xrange = c(0, 10), yrange = c(0, 10), cellsize = 1)
##' rec <- data.frame(id = c("r1", "r2"), x = c(2.5, 7.5), y = c(5.5, 5.5),
##'                   t_on = c(0, 1), t_off = c(5, NA))
##' det <- prep_detectors(rec, grid, d50 = 1.5)
##'
##' @keywords internal
##' @noRd
prep_detectors <- function(x,
                           grid,
                           names = NULL,
                           p0 = 1,
                           d50,
                           slope = NULL,
                           effort_type = "detectors",
                           subcell = NULL,
                           ping_rate = NULL,
                           tref = NULL,
                           verbose = TRUE) {

  .check_experimental()
  if (!inherits(grid, "admove_grid")) stop("'grid' must be an admove_grid (see create_grid()).", call. = FALSE)
  if (missing(d50) || !is.numeric(d50) || length(d50) != 1L || !(d50 > 0)) {
    stop("'d50' must be a single positive distance.", call. = FALSE)
  }
  if (is.null(slope)) slope <- d50 / 5
  if (!is.numeric(slope) || length(slope) != 1L || !(slope > 0)) {
    stop("'slope' must be a single positive number.", call. = FALSE)
  }
  if (!is.numeric(p0) || length(p0) != 1L || !(p0 > 0)) {
    stop("'p0' must be a single positive number.", call. = FALSE)
  }

  x <- as.data.frame(x)
  nm <- c(id = "id", x = "x", y = "y", t_on = "t_on", t_off = "t_off")
  if (!is.null(names)) nm[base::names(names)] <- names
  miss <- setdiff(nm, colnames(x))
  if (length(miss) > 0) {
    stop("Column(s) not found in the detector data: ", paste(miss, collapse = ", "),
         ". Map them via 'names'.", call. = FALSE)
  }
  tab <- data.frame(id = as.character(x[[nm[["id"]]]]),
                    x = as.numeric(x[[nm[["x"]]]]),
                    y = as.numeric(x[[nm[["y"]]]]),
                    t_on = as.numeric(x[[nm[["t_on"]]]]),
                    t_off = as.numeric(x[[nm[["t_off"]]]]),
                    stringsAsFactors = FALSE)
  tab$t_off[is.na(tab$t_off)] <- Inf
  if (anyNA(tab[, c("x", "y", "t_on")])) {
    stop("Detector positions and 't_on' must not be missing.", call. = FALSE)
  }
  if (any(tab$t_off <= tab$t_on)) {
    stop("Every deployment must end after it starts (t_off > t_on).", call. = FALSE)
  }
  for (id in unique(tab$id)) {
    d <- tab[tab$id == id, , drop = FALSE]
    d <- d[order(d$t_on), , drop = FALSE]
    if (nrow(d) > 1 && any(d$t_on[-1] < d$t_off[-nrow(d)])) {
      stop("The deployments of detector '", id, "' overlap.", call. = FALSE)
    }
  }

  ## ping rate: the kernel is the shape (1 at the detector), p0 the start of
  ## the estimated per-ping detection probability
  p_start <- NULL
  if (!is.null(ping_rate)) {
    if (!is.numeric(ping_rate) || length(ping_rate) != 1L || !is.finite(ping_rate) ||
          ping_rate <= 0) {
      stop("'ping_rate' must be NULL or a single positive number (pings per model ",
           "time unit).", call. = FALSE)
    }
    p_start <- if (p0 < 1) p0 else 0.5
    p0 <- 1
  }

  cs <- grid$cellsize
  if (is.null(subcell)) {
    subcell <- as.integer(min(25, max(5, ceiling(max(cs) / (min(d50, slope) / 2)))))
  }
  if (!is.numeric(subcell) || length(subcell) != 1L || !is.finite(subcell) ||
        subcell < 1 || subcell != round(subcell)) {
    stop("'subcell' must be NULL or a single positive integer.", call. = FALSE)
  }
  kern <- list(p0 = p0, d50 = d50, slope = slope,
               subcell = as.integer(subcell), cellsize = cs)

  ## slices start at every switch; the last one (after all detectors are
  ## retrieved) has no effort, so that the field ends there
  times <- sort(unique(c(tab$t_on, tab$t_off[is.finite(tab$t_off)])))
  xc <- x_centers(grid)
  yc <- y_centers(grid)
  xy <- as.matrix(expand.grid(x = xc, y = yc))
  arr <- array(0, c(length(xc), length(yc), length(times)),
               dimnames = list(xc, yc, times))
  for (j in seq_along(times)) {
    on <- which(tab$t_on <= times[j] & times[j] < tab$t_off)
    if (length(on) == 0) next
    k <- .det_kernel_cells(xy, tab[on, , drop = FALSE], kern)
    arr[, , j] <- matrix(rowSums(k), length(xc), length(yc))
  }

  eff <- prep_effort(stats::setNames(list(arr), effort_type), kind = "detection",
                     sref = sref(grid), tref = tref, verbose = verbose)
  info <- list(table = tab, kernel = kern)
  if (!is.null(ping_rate)) {
    info$ping_rate <- ping_rate
    info$p_start <- p_start
  }
  attr(eff, "detectors") <- stats::setNames(list(info), effort_type)
  eff
}


## Detection kernel of detectors `tab` (rows) at positions xy (rows): matrix
## positions x detectors. Exact at the points (the simulator); the CTMC cells
## use .det_kernel_cells().
.det_kernel_at <- function(xy, tab, kern) {
  dx <- outer(xy[, 1], tab$x, "-")
  dy <- outer(xy[, 2], tab$y, "-")
  d <- sqrt(dx^2 + dy^2)
  kern$p0 / (1 + exp((d - kern$d50) / kern$slope))
}


## The kernel averaged over the cells centred at xy (rows), on a regular
## subcell x subcell sub-grid of each cell (midpoint rule). The summed field of
## prep_detectors() and the per-deployment kernels det_K of .nll_data_effort()
## must both come from here: a detection row is weighted by det_K, the
## non-detection by the field, and the two must agree at the cells. A kernel
## without `subcell` is evaluated at the centre.
.det_kernel_cells <- function(xy, tab, kern) {
  n <- kern$subcell
  if (is.null(n) || n <= 1L) return(.det_kernel_at(xy, tab, kern))
  cs <- kern$cellsize
  off <- ((seq_len(n) - 0.5) / n - 0.5)
  out <- 0
  for (ox in off) {
    for (oy in off) {
      out <- out + .det_kernel_at(cbind(xy[, 1] + ox * cs[1], xy[, 2] + oy * cs[2]),
                                  tab, kern)
    }
  }
  out / n^2
}


##' Set known tag loss, tagging mortality and reporting rates
##'
##' @description
##' The effort module assumes that tagging mortality, tag loss and reporting
##' rates are known, e.g. from double-tagging or reward experiments analysed
##' separately. `set_tag_rates()` writes these values into the parameter list,
##' where they are fixed by [default_map()].
##'
##' @param par A parameter list, as returned by [default_par()].
##' @param tagging_mortality Probability that a tagged animal dies from tagging
##'   (applied once at release).
##' @param tag_loss_init Probability that the tag is lost immediately after
##'   release (applied once at release).
##' @param tag_loss_rate Continuous tag loss rate per model time unit.
##' @param reporting Probability that a captured tag is reported, one value for
##'   all effort types or one per effort type.
##' @param verbose Logical; print a note that the rates are assumed known.
##'
##' @details
##' Probabilities of exactly 0 or 1 are stored as \eqn{\pm 20} on the logit
##' scale (and a rate of 0 as \eqn{-20} on the log scale), which is numerically
##' indistinguishable from the limits but keeps all derivatives finite.
##'
##' The rates stay fixed as long as the map entries for `logitTagMort`,
##' `logitTagLossInit`, `logTagLossRate` and `logitReport` are `NA`, which is the
##' default. Any of them can be estimated by giving the map entry a factor
##' level, if the data carry information about it.
##'
##' @return The parameter list with updated tag rate parameters.
##'
##' @examples
##' \dontrun{
##' par <- set_tag_rates(par, tagging_mortality = 0.05, reporting = c(0.8, 0.6))
##' }
##'
##' @keywords internal
##' @noRd
set_tag_rates <- function(par,
                          tagging_mortality = 0,
                          tag_loss_init = 0,
                          tag_loss_rate = 0,
                          reporting = 1,
                          verbose = TRUE) {

  chk_prob <- function(p, nm) {
    if (any(!is.finite(p)) || any(p < 0) || any(p > 1)) {
      stop("'", nm, "' must be probabilities between 0 and 1.", call. = FALSE)
    }
  }
  chk_prob(tagging_mortality, "tagging_mortality")
  chk_prob(tag_loss_init, "tag_loss_init")
  chk_prob(reporting, "reporting")
  if (!is.finite(tag_loss_rate) || tag_loss_rate < 0) {
    stop("'tag_loss_rate' must be a non-negative rate.", call. = FALSE)
  }

  ne <- length(par$logitReport)
  if (ne == 0) stop("'par' has no effort module parameters (logitReport).", call. = FALSE)
  if (length(reporting) == 1) reporting <- rep(reporting, ne)
  if (length(reporting) != ne) {
    stop("'reporting' needs one value or one value per effort type (", ne, ").",
         call. = FALSE)
  }

  par$logitTagMort <- .safe_logit(tagging_mortality)
  par$logitTagLossInit <- .safe_logit(tag_loss_init)
  par$logTagLossRate <- if (tag_loss_rate > 0) max(log(tag_loss_rate), -20) else -20
  par$logitReport[] <- .safe_logit(reporting)

  if (verbose) {
    message("Tag rates assumed known: tagging mortality ", signif(tagging_mortality, 3),
            ", initial tag loss ", signif(tag_loss_init, 3),
            ", tag loss rate ", signif(tag_loss_rate, 3),
            ", reporting ", paste(signif(reporting, 3), collapse = "/"), ".")
  }

  par
}


##' Replace effort by uniform effort
##'
##' @description
##' Sets every capture effort field of a data object to a constant of one.
##' Fitting such a model corresponds to the common assumption that capture
##' effort is distributed uniformly in space and time; comparing it with a fit
##' to the real effort shows how much that assumption matters. Detection effort
##' (see [prep_effort()]) is left unchanged.
##'
##' @param dat An `admove_data` object with effort (see [setup_data()]), or an
##'   `admove_sim` object.
##'
##' @return The object with uniform effort fields.
##'
##' @keywords internal
##' @noRd
set_effort_uniform <- function(dat) {

  if (inherits(dat, "admove_sim")) {
    dat$dat <- set_effort_uniform(dat$dat)
    return(dat)
  }
  if (is.null(dat$effort)) stop("'dat' has no effort fields.", call. = FALSE)

  ## capture effort only: detection effort describes where the observers are
  for (i in .eff_types_of(dat, "capture")) {
    dat$effort[[i]][] <- 1
  }
  dat$effort_scale <- .effort_scale(dat$effort)
  dat
}


##' Replace effort by effort classes
##'
##' @description
##' Coarsens every effort field of a data object into a few classes, e.g. low
##' and high effort. Each cell is set to the mean effort of its class. This is
##' a compromise between the real effort and uniform effort (see
##' [set_effort_uniform()]) when the effort data are only roughly trusted: the
##' model keeps where effort is high or low, but not by how much.
##'
##' @param dat An `admove_data` object with effort (see [setup_data()]), or an
##'   `admove_sim` object.
##' @param n_classes Number of classes. Default: `2` (low and high effort).
##' @param probs Optional quantile probabilities of the inner class breaks
##'   (`n_classes - 1` values in (0, 1)). By default the classes hold equal
##'   numbers of cells.
##'
##' @details
##' The classes are formed per effort type, from the positive effort values
##' pooled over all cells and time slices. Cells without effort stay at zero,
##' so recoveries are never placed in a cell that the coarsening emptied, and
##' the class means keep the total effort, so the capture efficiency stays on
##' the scale of the real effort. With `n_classes = 1` all cells with effort
##' get the mean effort.
##'
##' @return The object with classified effort fields.
##'
##' @seealso [set_effort_uniform()]
##'
##' @keywords internal
##' @noRd
set_effort_classes <- function(dat, n_classes = 2, probs = NULL) {

  if (inherits(dat, "admove_sim")) {
    dat$dat <- set_effort_classes(dat$dat, n_classes, probs)
    return(dat)
  }
  if (is.null(dat$effort)) stop("'dat' has no effort fields.", call. = FALSE)

  if (is.null(probs)) {
    n_classes <- as.integer(n_classes)
    if (length(n_classes) != 1L || is.na(n_classes) || n_classes < 1L) {
      stop("'n_classes' must be a single whole number of at least 1.", call. = FALSE)
    }
    probs <- seq_len(n_classes - 1L) / n_classes
  }
  if (any(!is.finite(probs)) || any(probs <= 0) || any(probs >= 1)) {
    stop("'probs' must lie strictly between 0 and 1.", call. = FALSE)
  }
  probs <- sort(probs)

  for (i in .eff_types_of(dat, "capture")) {
    v <- as.numeric(dat$effort[[i]])
    pos <- is.finite(v) & v > 0
    if (!any(pos)) next
    br <- unique(stats::quantile(v[pos], probs, names = FALSE))
    cl <- findInterval(v[pos], br, left.open = TRUE) + 1L
    v[pos] <- stats::ave(v[pos], cl)
    dat$effort[[i]][] <- v
  }
  dat$effort_scale <- .effort_scale(dat$effort)
  dat
}


##' Plot effort fields
##'
##' @description
##' Plots the effort fields of one effort type, one panel per time slice.
##'
##' @param x An `admove_effort` object, or an object containing one
##'   (`admove_data`, `admove_sim`, `admove`).
##' @param i Index or name of the effort type. Default: `1`.
##' @param main Plot title. Defaults to the effort type name.
##' @param col Colour palette. Default: reversed magma (pale = low effort),
##'   distinct from the covariate palette of [plot_cov()].
##' @param ... Further arguments passed to [plot_cov()].
##'
##' @return Invisibly `NULL`.
##'
##' @keywords internal
##' @noRd
plot_effort <- function(x, i = 1, main = NULL, col = .effort_col(), ...) {

  eff <- .get_effort(x)
  if (is.null(eff)) stop("No effort fields found.", call. = FALSE)
  if (is.character(i)) i <- match(i, base::names(eff))
  if (is.na(i) || i < 1 || i > length(eff)) stop("Unknown effort type.", call. = FALSE)
  if (is.null(main)) main <- paste0("Effort: ", base::names(eff)[i])

  plot_cov(eff[[i]], main = main, plot_contour = FALSE, col = col, ...)
  invisible(NULL)
}


##' @method print admove_effort
##' @export
print.admove_effort <- function(x, ...) {
  cat("admove_effort with", length(x), "effort type(s):\n")
  kinds <- unname(.get_effort_kind(x))
  for (i in seq_along(x)) {
    d <- dim(x[[i]])
    tt <- as.numeric(dimnames(x[[i]])[[3]])
    cat("  ", base::names(x)[i], ": ", d[1], " x ", d[2], " cells, ", d[3],
        " time slice(s)",
        if (length(tt) > 1) paste0(" [", signif(min(tt), 6), ", ", signif(max(tt), 6), "]"),
        ", total effort ", signif(sum(x[[i]]), 4),
        if (identical(kinds[i], "detection")) " (detection)", "\n", sep = "")
  }
  invisible(x)
}


##' @method summary admove_effort
##' @export
summary.admove_effort <- function(object, ...) {
  print(object, ...)
}


##' @method plot admove_effort
##' @export
plot.admove_effort <- function(x, ...) {
  plot_effort(x, ...)
}


## Internal functions -----------------------------------------------------------------

## effort object of any admove container
.get_effort <- function(x) {
  if (inherits(x, "admove_effort")) return(x)
  if (inherits(x, "admove_data")) return(x$effort)
  if (inherits(x, "admove_sim") || inherits(x, "admove")) return(x$dat$effort)
  NULL
}


.safe_logit <- function(p) {
  pmin(pmax(stats::qlogis(p), -20), 20)
}


## Duration of each time slice given the slice start times. The last slice
## lasts as long as the one before it.
.slice_durations <- function(tt) {
  tt <- as.numeric(tt)
  if (length(tt) < 2) return(Inf)
  d <- diff(tt)
  c(d, d[length(d)])
}


## Smallest time spacing of all fields with more than one time slice, or NA.
.min_field_spacing <- function(...) {
  fields <- do.call(c, lapply(list(...), unclass))
  sp <- unlist(lapply(fields, function(f) {
    tt <- sort(unique(as.numeric(dimnames(f)[[3]])))
    if (length(tt) < 2) return(NULL)
    min(diff(tt))
  }))
  if (length(sp) == 0) return(NA_real_)
  min(sp)
}


## Effort in long data frame format -> named list of x-y-time arrays
.effort_df_2_arrays <- function(x, names) {

  if (is.null(names) || is.null(base::names(names))) {
    stop("For a data frame, provide 'names', e.g. names = c(x = 'lon', y = 'lat', ",
         "t = 'month', effort = 'hours', effort_type = 'fleet').", call. = FALSE)
  }
  names <- as.list(names)
  req <- c("x", "y", "t", "effort")
  if (!all(req %in% base::names(names))) {
    stop("'names' must map at least x, y, t and effort.", call. = FALSE)
  }
  miss <- setdiff(unlist(names), colnames(x))
  if (length(miss)) stop("Column(s) not found: ", paste(miss, collapse = ", "), call. = FALSE)

  xx <- as.numeric(x[[names$x]])
  yy <- as.numeric(x[[names$y]])
  tt <- x[[names$t]]
  ee <- as.numeric(x[[names$effort]])
  ty <- if (!is.null(names$effort_type)) as.character(x[[names$effort_type]]) else rep("type1", nrow(x))

  xu <- sort(unique(xx))
  yu <- sort(unique(yy))
  tu <- sort(unique(tt))
  ix <- match(xx, xu)
  iy <- match(yy, yu)
  it <- match(tt, tu)

  types <- unique(ty)
  res <- lapply(types, function(k) {
    a <- array(0, dim = c(length(xu), length(yu), length(tu)),
               dimnames = list(as.character(xu), as.character(yu), as.character(tu)))
    sel <- which(ty == k)
    for (r in sel) {
      a[ix[r], iy[r], it[r]] <- a[ix[r], iy[r], it[r]] + ee[r]
    }
    a
  })
  base::names(res) <- types
  res
}


## Start and end of the time domain of each effort type. A single slice is
## valid for all times.
.effort_time_limits <- function(effort) {
  det <- attr(effort, "detectors")
  res <- lapply(effort, function(f) {
    tt <- as.numeric(dimnames(f)[[3]])
    if (length(tt) < 2) return(c(-Inf, Inf))
    c(min(tt), max(tt) + .slice_durations(tt)[length(tt)])
  })
  ## detector fields change only at the deployments, the last slice holds
  ## until the next one (none)
  for (nm in base::names(det)) {
    if (!is.null(det[[nm]]) && !is.null(res[[nm]])) res[[nm]][2] <- Inf
  }
  res
}


##' Reduce detections to one per detector and time bin
##'
##' @description
##' Keeps the first detection of each tag by each detector within each time
##' bin, as many acoustic telemetry data sets are reduced (e.g. one detection
##' per receiver, fish and day). Fit such data with `conf$detection_bin` set to
##' the same width and origin (see [default_conf()]); with the default timed
##' detections, the gaps that the reduction creates would count as
##' non-detections.
##'
##' @param x Tags (`admove_tags` or a data frame) with columns `id`, `t` and
##'   `detector`; rows with `detector = NA` (releases, captures) are kept.
##' @param width Width of the bins, in the time unit of the tags.
##' @param origin Start of bin 0; bins are `[origin + j * width, origin + (j +
##'   1) * width)`.
##' @param detectors Optional: the detectors, as returned by [prep_detectors()]
##'   (or combined with other effort by [prep_effort()]), or a data frame with
##'   columns `id`, `t_on` and `t_off`. Given, detections are kept per
##'   deployment, as the likelihood counts them: a receiver redeployed within a
##'   bin keeps one detection per deployment. Without it, per detector `id`.
##'
##' @return `x` without the later detections of each tag, detector (or
##'   deployment) and bin.
##'
##' @examples
##' tg <- data.frame(id = "A", t = c(0, 0.2, 0.7, 1.1), x = 1, y = 1,
##'                  detector = c(NA, "r1", "r1", "r1"))
##' bin_detections(tg)
##'
##' @keywords internal
##' @noRd
bin_detections <- function(x, width = 1, origin = 0, detectors = NULL) {
  if (!is.numeric(width) || length(width) != 1L || !is.finite(width) || width <= 0) {
    stop("'width' must be a single positive number.", call. = FALSE)
  }
  if (is.null(x$detector)) stop("'x' has no 'detector' column.", call. = FALSE)
  is_det <- !is.na(x$detector)
  b <- .det_bin_index(as.numeric(x$t), width, origin)
  et <- if (is.null(x$effort_type)) "" else as.character(x$effort_type)
  dep <- if (is.null(detectors)) 0L else .det_deployment(x, detectors, is_det)
  key <- paste(x$id, b, et, x$detector, dep, sep = "\r")
  ## the first in time
  o <- order(x$id, as.numeric(x$t))
  first <- !duplicated(key[o])
  keep <- rep(TRUE, nrow(x))
  keep[o] <- first | !is_det[o]
  x[keep, , drop = FALSE]
}


## Deployment of each detection row (index into its detector table, as in
## .prep_effort_model(); 0 = none or not deployed then)
.det_deployment <- function(x, detectors, is_det) {
  tabs <- if (inherits(detectors, "admove_effort")) {
    Filter(Negate(is.null), lapply(attr(detectors, "detectors"), function(d) d$table))
  } else {
    if (!is.data.frame(detectors) || !all(c("id", "t_on", "t_off") %in% names(detectors))) {
      stop("'detectors' must come from prep_detectors() or be a data frame with ",
           "columns id, t_on and t_off.", call. = FALSE)
    }
    tb <- detectors
    tb$t_off[is.na(tb$t_off)] <- Inf
    list(tb)
  }
  if (length(tabs) == 0) stop("'detectors' has no detectors.", call. = FALSE)
  et <- if (is.null(x$effort_type)) NULL else as.character(x$effort_type)
  tt <- as.numeric(x$t)
  dep <- integer(nrow(x))
  for (r in which(is_det)) {
    tb <- if (!is.null(et) && et[r] %in% names(tabs)) tabs[[et[r]]] else tabs[[1]]
    k <- which(tb$id == x$detector[r] & tb$t_on <= tt[r] & tt[r] < tb$t_off)
    if (length(k) > 0) dep[r] <- k[1]
  }
  dep
}


## Bin of time t for binned detections (conf$detection_bin): bin j covers
## [origin + j w, origin + (j + 1) w)
.det_bin_index <- function(t, w, origin) {
  floor((t - origin) / w + 1e-9)
}

## Cost of binned detections: a bin with detections by |S| detectors takes
## 2^|S| propagations, and every distinct non-empty subset of a bin's set is a
## generator of its own on the tape (.ctmc_det_ctx()$sub()). Warns above
## .det_bin_warn (detectors per bin, subset generators). 'sets' is a list of
## character vectors (units "e:k"), named by tag id.
.det_bin_warn <- c(n_det = 8, n_gen = 100)
.det_bin_cost <- function(sets, verbose = TRUE) {
  n <- lengths(sets)
  m <- max(n)
  ## the subsets, enumerated only while that stays cheap
  gens <- if (m <= 12) {
    unique(unlist(lapply(sets, function(u) {
      k <- length(u)
      vapply(seq_len(2^k - 1), function(z) {
        paste(u[bitwAnd(z, 2^(seq_len(k) - 1)) > 0], collapse = ",")
      }, character(1))
    })))
  } else NULL
  n_gen <- if (is.null(gens)) NA_integer_ else length(gens)
  if (verbose) {
    message("Binned detections: ", length(sets), " bins with detections, up to ", m,
            " detector", if (m == 1) "" else "s", " per bin (", 2^m,
            " propagations), ", if (is.na(n_gen)) "many" else n_gen,
            " detector subset generator", if (isTRUE(n_gen == 1)) "" else "s", ".")
  }
  if (m > .det_bin_warn[["n_det"]] || is.na(n_gen) || n_gen > .det_bin_warn[["n_gen"]]) {
    big <- unique(names(sets)[n > .det_bin_warn[["n_det"]]])
    warning("Binned detections are expensive here: up to ", m, " detectors in one bin ",
            "(2^", m, " propagations per such bin) and ",
            if (is.na(n_gen)) "too many" else n_gen, " detector subset generators ",
            "on the tape. Narrower bins or fewer, merged receivers reduce both",
            if (length(big) > 0) paste0("; tags with more than ", .det_bin_warn[["n_det"]],
                                        " detectors in a bin: ", .format_ids(big)) else "",
            ".", call. = FALSE)
  }
  invisible(list(max_det = m, n_gen = n_gen))
}


## Default upper bound of logQ of each detection type with binned detections:
## q max(K) w <= .det_bin_rate_cap at the strongest kernel cell. Without it a
## tag detected in every bin sends q to infinity, and the CTMC cost (rate x dt)
## with it.
.det_bin_rate_cap <- 20
.det_bin_upper_logQ <- function(upper, tmb_all) {
  w <- tmb_all[["det_bin"]]
  K <- tmb_all$det_K
  if (is.null(w) || is.null(upper$logQ) || is.null(K)) return(upper)
  for (e in seq_along(K)) {
    if (is.null(K[[e]]) || !any(K[[e]] > 0)) next
    upper$logQ[e] <- min(upper$logQ[e], log(.det_bin_rate_cap / (w * max(K[[e]]))))
  }
  upper
}


## Index of the effort slice containing time t: slice j covers [t_j, t_{j+1}),
## the last slice ends one spacing after its start. Returns 0 outside the effort
## time range (no capture). A single slice is used for all times.
.effort_index <- function(t, time_eff, tlim) {
  n <- length(time_eff)
  if (n < 2) return(rep(1L, length(t)))
  eps <- 1e-9 * max(1, abs(time_eff[n]))
  it <- findInterval(t + eps, time_eff, left.open = FALSE)
  it[t + eps < tlim[1] | t >= tlim[2] - eps] <- 0L
  as.integer(it)
}


## A typical positive effort value, used to keep (E + eps)^b differentiable at
## zero effort
.effort_scale <- function(effort) {
  vapply(effort, function(f) {
    v <- as.numeric(f)
    v <- v[is.finite(v) & v > 0]
    if (length(v) == 0) 1 else stats::median(v)
  }, numeric(1))
}


## Pad the effort fields with zero effort so that they cover the model grid.
## Interpolation outside a field returns NaN, which would otherwise poison the
## likelihood for any cell or mean position beyond the effort extent.
.pad_effort <- function(effort, grid, verbose = TRUE) {

  if (is.null(grid)) return(effort)

  xr <- grid$xrange
  yr <- grid$yrange
  padded <- FALSE

  for (i in seq_along(effort)) {
    f <- effort[[i]]
    xc <- as.numeric(dimnames(f)[[1]])
    yc <- as.numeric(dimnames(f)[[2]])
    tc <- dimnames(f)[[3]]
    dx <- if (length(xc) > 1) stats::median(diff(xc)) else grid$cellsize[1]
    dy <- if (length(yc) > 1) stats::median(diff(yc)) else grid$cellsize[2]

    nxl <- max(0, ceiling((min(xc) - (xr[1] - grid$cellsize[1])) / dx))
    nxr <- max(0, ceiling(((xr[2] + grid$cellsize[1]) - max(xc)) / dx))
    nyl <- max(0, ceiling((min(yc) - (yr[1] - grid$cellsize[2])) / dy))
    nyr <- max(0, ceiling(((yr[2] + grid$cellsize[2]) - max(yc)) / dy))

    ## a single row or column cannot be interpolated either
    if (length(xc) == 1) nxr <- max(nxr, 1)
    if (length(yc) == 1) nyr <- max(nyr, 1)

    if (nxl + nxr + nyl + nyr == 0) next()
    padded <- TRUE

    xn <- c(min(xc) - rev(seq_len(nxl)) * dx, xc, max(xc) + seq_len(nxr) * dx)
    yn <- c(min(yc) - rev(seq_len(nyl)) * dy, yc, max(yc) + seq_len(nyr) * dy)

    a <- array(0, dim = c(length(xn), length(yn), dim(f)[3]),
               dimnames = list(as.character(xn), as.character(yn), tc))
    a[nxl + seq_along(xc), nyl + seq_along(yc), ] <- unclass(f)

    at <- attributes(f)
    keep <- setdiff(base::names(at), c("dim", "dimnames"))
    for (nm in keep) attr(a, nm) <- at[[nm]]
    effort[[i]] <- a
  }

  if (padded && verbose) {
    message("Effort fields extended with zero effort to cover the model grid.")
  }

  effort
}


## Effort link functions. Each entry gives the number of link parameters and a
## function of the effort values E, the (log-scale) link parameter and a small
## offset keeping the link differentiable at zero effort.
.effort_links <- list(
  linear = list(npar = 0L,
                fn = function(E, logB, eps) E),
  power = list(npar = 1L,
               fn = function(E, logB, eps) (E + eps)^exp(logB))
)


## Capture rate per model time unit for effort values E of effort type e at
## time t. Works for numeric and AD effort values, at cells or at any position.
.capture_rate <- function(E, e, t, par, dat) {
  link <- .effort_links[[dat$effort_link[e]]]
  .eff_q(e, t, par, dat) * link$fn(E, par$logB[e], 1e-6 * dat$effort_scale[e])
}


## Efficiency q_e(t) of effort type e. Detectors with a ping rate (see
## prep_detectors(ping_rate = )): q = ping rate x per-ping detection
## probability (logitDetP), following van Dam-Bates et al. (2026); otherwise
## exp(logQ). Every rate of the effort module goes through here (likelihood,
## simulator, reports), so the two parametrisations cannot drift apart. A par
## without logitDetP falls back to logQ, and so does default_map().
.eff_q <- function(e, t, par, dat) {
  tr <- par$trendQ[e] * (t - dat$t_ref_eff)
  g <- dat$effort_ping
  if (!is.null(par$logitDetP) && length(g) >= e && is.finite(g[e])) {
    return(g[e] / (1 + exp(-par$logitDetP[e])) * exp(tr))
  }
  exp(par$logQ[e] + tr)
}


## The ping rate of each effort type (NA: none), from the detectors of
## prep_detectors()
.effort_ping_rates <- function(effort_det) {
  vapply(effort_det, function(d) {
    if (is.null(d) || is.null(d$ping_rate)) NA_real_ else as.numeric(d$ping_rate)
  }, numeric(1))
}


## Model preparation -------------------------------------------------------------------

## Effort values at points, outside AD, for data checks: bilinear interpolation
## for continuous positions (KF) or the cell centre value (CTMC).
.effort_at_points <- function(dat, x, y, t, e, engine) {

  ## e = 0 (unknown effort type): total effort of the capture types, the
  ## types a recovery of unknown type is summed over (.eff_F_pick()); with
  ## detection types counted, a recovery where only detectors are has zero
  ## likelihood but passes the zero-effort check
  if (e == 0) {
    cap <- .eff_types_of(dat, "capture")
    if (length(cap) == 0) return(rep(0, length(x)))
    return(Reduce(`+`, lapply(cap, function(k) {
      .effort_at_points(dat, x, y, t, k, engine)
    })))
  }
  f <- dat$effort[[e]]
  it <- .effort_index(t, dat$time_eff[[e]], dat$tlim_eff[[e]])
  out <- rep(0, length(x))
  if (engine == 2 && !is.null(dat$grid)) {
    ic <- dat$grid$celltable[cbind(as.integer(cut(x, dat$grid$xgr, include.lowest = TRUE)),
                                   as.integer(cut(y, dat$grid$ygr, include.lowest = TRUE)))]
    ok <- !is.na(ic)
    x[ok] <- dat$grid$xygrid[ic[ok], 1]
    y[ok] <- dat$grid$xygrid[ic[ok], 2]
  }
  for (j in unique(it[it > 0])) {
    rows <- which(it == j)
    liv <- RTMB::interpol2Dfun(f[, , j],
                               xlim = dat$xrange_eff[e, ],
                               ylim = dat$yrange_eff[e, ],
                               R = 1)
    out[rows] <- liv(x[rows], y[rows])
  }
  out[is.na(out)] <- 0
  out
}


## Prepare the tags for the effort module.
##
## Classifies every tag by how its data arrived (`retrieval`) and how it ended,
## and drops tags (or zero-effort recovery candidates) that the effort
## likelihood cannot use, with a note. Returns the kept rows of `dat$tags` in
## their original order (`keep`) with the internal columns `.e` (effort type of
## the row, 0 = unknown: a capture by any of the types), `.retrieval` (1 = capture, 2 = remote), `.end_cause`
## (0 = scheduled, 1 = detached, 2 = mortality, 3 = capture) and `t_end`, and
## the ids of the tags that go into release groups:
##   * release groups: mark-recapture tags with a single recovery (never
##     updated between release and recovery) and all tags that were never
##     recovered. Tags released at the same place and time share one
##     propagation (.make_release_groups()).
##   * all other tags (data-storage, mark-resight, remote tags, several
##     recoveries) run through the per-tag passes of nll().
.prep_effort_model <- function(dat, conf, verbose = TRUE) {

  tags <- as.data.frame(dat$tags)
  tags$.row <- seq_len(nrow(tags))
  engine <- .get_engine_integer(.get_engine_name(conf$engine))
  release_cond <- !identical(conf$conditioning, "recapture")

  kinds <- dat$effort_kind
  if (is.null(kinds)) kinds <- rep("capture", length(dat$effort_types))
  is_det <- kinds == "detection"
  any_det <- any(is_det)

  ## time range of the capture effort (recoveries, never-recovered tags) and
  ## the end of monitoring by detection effort
  tl_cap <- if (all(is_det)) dat$tlim_eff else dat$tlim_eff[!is_det]
  eff_start <- min(vapply(tl_cap, function(z) z[1], numeric(1)))
  eff_end <- max(vapply(tl_cap, function(z) z[2], numeric(1)))
  if (!is.finite(eff_start)) eff_start <- dat$trange[1]
  if (!is.finite(eff_end)) eff_end <- dat$trange[2]
  det_end <- if (any_det) {
    min(dat$trange[2], max(vapply(dat$tlim_eff[is_det], function(z) z[2], numeric(1))))
  } else NA_real_

  notes <- character(0)
  note <- function(ids, txt) {
    if (length(ids) > 0) {
      notes <<- c(notes, paste0(length(ids), " tag", if (length(ids) == 1) "" else "s",
                                " removed because ", txt, " (id",
                                if (length(ids) == 1) "" else "s", ": ",
                                .format_ids(ids), ")."))
    }
  }

  if (is.null(tags$event)) tags$event <- stats::ave(seq_len(nrow(tags)), tags$id, FUN = seq_along)
  if (is.null(tags$prob)) tags$prob <- 1
  for (nm in c("retrieval", "end_cause", "effort_type", "detector")) {
    if (is.null(tags[[nm]])) tags[[nm]] <- NA_character_
    tags[[nm]] <- as.character(tags[[nm]])
  }
  if (is.null(tags$t_end)) tags$t_end <- NA_real_

  tag_list <- split(tags, factor(tags$id, levels = unique(tags$id)))
  ids <- names(tag_list)

  drop <- list(outside = NULL,
               zero = NULL, remote_single = NULL, nonrec_recapture = NULL,
               t_end = NULL, end_cause = NULL)
  ## detection rows removed (not whole tags)
  drop_rows <- list(det_off = NULL, det_zero = NULL, det_bin = NULL)
  bin_sets <- list()
  ## binned detections (conf$detection_bin, CTMC): detected yes/no per detector
  ## and bin
  bin_w <- if (engine == 2L) conf[["detection_bin"]] else NULL
  bin_o <- if (is.null(conf$detection_bin_origin)) 0 else conf$detection_bin_origin

  kept <- list()
  grouped <- character(0)

  for (i in seq_along(tag_list)) {

    tg <- tag_list[[i]]
    id <- ids[i]
    ty <- as.character(tg$tag_type[1])
    ev <- match(tg$event, unique(tg$event))
    n_ev <- max(ev)
    last <- ev == n_ev

    ## retrieval
    ret <- tg$retrieval[!is.na(tg$retrieval)][1]
    if (is.na(ret)) ret <- if (ty %in% c("c", "d")) "capture" else "remote"
    if (!ret %in% c("capture", "remote")) {
      stop("Unknown 'retrieval' value '", ret, "' (tag id ", id,
           "). Use \"capture\" or \"remote\".", call. = FALSE)
    }
    if (ty == "c" && ret != "capture") {
      stop("Mark-recapture tags are always recovered by capture, but tag id ", id,
           " has retrieval = \"", ret, "\".", call. = FALSE)
    }

    ## effort type per row (0 = unknown)
    et <- tg$effort_type
    e_idx <- match(et, dat$effort_types)
    if (any(!is.na(et) & is.na(e_idx))) {
      stop("Unknown effort type(s) ", paste(unique(et[!is.na(et) & is.na(e_idx)]), collapse = ", "),
           " (tag id ", id, "). Effort types in the data: ",
           paste(dat$effort_types, collapse = ", "), ".", call. = FALSE)
    }
    e_idx[is.na(e_idx)] <- 0L
    tg$.e <- e_idx

    ## detection effort (kind "detection"): rows of mark-resight tags only,
    ## never the capture that ends a record
    det_row <- e_idx > 0 & is_det[pmax(e_idx, 1L)]
    det_row[1] <- FALSE
    if (any(det_row) && ty != "s") {
      stop("Tag id ", id, " (tag type \"", ty, "\") has rows of the detection effort ",
           "type(s) ", paste(unique(et[det_row]), collapse = ", "), ". Detection ",
           "effort applies to mark-resight tags (tag_type = \"s\") only.", call. = FALSE)
    }
    if (ret == "capture" && any(det_row[last])) {
      stop("The recovery of tag id ", id, " has a detection effort type; a recovery ",
           "by capture needs a capture effort type.", call. = FALSE)
    }
    ## the detector of each detection row (index into the deployments of its
    ## effort type, 0 = none: weighted by the summed field)
    tg$.det <- 0L
    if (any(det_row)) {
      keep_row <- rep(TRUE, nrow(tg))
      for (r in which(det_row)) {
        e <- e_idx[r]
        info <- dat$effort_det[[e]]
        dr <- tg$detector[r]
        if (is.na(dr) && !is.null(bin_w)) {
          stop("Tag id ", id, " has a detection without a detector. With ",
               "conf$detection_bin, every detection must name its detector ",
               "(column 'detector', see prep_detectors()).", call. = FALSE)
        }
        if (!is.na(dr)) {
          if (is.null(info)) {
            stop("Tag id ", id, " names detector '", dr, "', but effort type '",
                 dat$effort_types[e], "' has no detectors (see prep_detectors()).",
                 call. = FALSE)
          }
          tb <- info$table
          if (!dr %in% tb$id) {
            stop("Unknown detector '", dr, "' (tag id ", id, ") of effort type '",
                 dat$effort_types[e], "'.", call. = FALSE)
          }
          k <- which(tb$id == dr & tb$t_on <= tg$t[r] & tg$t[r] < tb$t_off)
          if (length(k) == 0) {
            keep_row[r] <- FALSE
            drop_rows$det_off <- c(drop_rows$det_off, id)
            next()
          }
          tg$.det[r] <- k[1]
        } else {
          it <- .effort_index(tg$t[r], dat$time_eff[[e]], dat$tlim_eff[[e]])
          if (it == 0L || !any(dat$effort[[e]][, , it] > 0)) {
            keep_row[r] <- FALSE
            drop_rows$det_zero <- c(drop_rows$det_zero, id)
          }
        }
      }
      ## binned: one row per detector and bin is all the data say
      if (!is.null(bin_w)) {
        cand <- which(det_row & keep_row)
        b <- .det_bin_index(tg$t[cand], bin_w, bin_o)
        dup <- cand[duplicated(paste(b, e_idx[cand], tg$.det[cand]))]
        if (length(dup) > 0) {
          keep_row[dup] <- FALSE
          drop_rows$det_bin <- c(drop_rows$det_bin, rep(id, length(dup)))
        }
        ## the detector set of each bin (cost: 2^|S| propagations, one
        ## generator per distinct non-empty subset)
        ok <- setdiff(cand, dup)
        if (length(ok) > 0) {
          sets <- split(paste0(e_idx[ok], ":", tg$.det[ok]), b[match(ok, cand)])
          bin_sets <- c(bin_sets, stats::setNames(lapply(sets, sort),
                                                  rep(id, length(sets))))
        }
      }
      if (!all(keep_row)) {
        tg <- tg[keep_row, , drop = FALSE]
        ev <- match(tg$event, unique(tg$event))
        n_ev <- max(ev)
        last <- ev == n_ev
      }
    }
    ## monitored by the detection effort: every mark-resight tag
    tg$.mon <- as.integer(any_det && ty == "s")

    ## end cause of remote tags
    ec <- if (ret == "remote") tg$end_cause[last][!is.na(tg$end_cause[last])][1] else NA
    if (is.na(ec)) ec <- "scheduled"
    if (ret == "remote" && !ec %in% c("scheduled", "detached", "mortality", "capture")) {
      stop("Unknown 'end_cause' value '", ec, "' (tag id ", id, "). Use \"scheduled\", ",
           "\"detached\", \"mortality\" or \"capture\".", call. = FALSE)
    }
    tg$.retrieval <- if (ret == "capture") 1L else 2L
    tg$.end_cause <- match(ec, c("scheduled", "detached", "mortality", "capture")) - 1L

    if (ret == "remote") {
      ## a monitored tag whose record ended without an observed cause: not
      ## detected from its last row until the end of monitoring (CTMC only;
      ## t_end NA = no such term)
      te <- NA_real_
      if (tg$.mon[1] == 1L && tg$.end_cause[1] == 0L && engine == 2L) {
        te <- tg$t_end[!is.na(tg$t_end)][1]
        if (is.na(te)) te <- Inf
        te <- min(te, tg$t[1] + conf$max_time_tagged, det_end)
        ## kept even before the last row: a binned last bin ends there
        if (!(te > tg$t[1])) te <- NA_real_
      }
      tg$t_end <- te
      if (n_ev < 2 && is.na(te)) {
        drop$remote_single <- c(drop$remote_single, id)
        next()
      }
      kept[[length(kept) + 1]] <- tg
      next()
    }

    ## capture retrieval ----------------------------------------------
    if (n_ev >= 2) {

      ## recoveries must lie within the effort time range
      if (any(tg$t[last] < eff_start | tg$t[last] >= eff_end)) {
        drop$outside <- c(drop$outside, id)
        next()
      }

      ## candidates with zero effort cannot be the recovery
      rows <- which(last)
      E <- vapply(rows, function(r) {
        .effort_at_points(dat, tg$x[r], tg$y[r], tg$t[r], tg$.e[r], engine)
      }, numeric(1))
      zero <- rows[E <= 0]
      if (length(zero) > 0) {
        if (length(zero) == length(rows)) {
          drop$zero <- c(drop$zero, id)
          next()
        }
        tg <- tg[-zero, , drop = FALSE]
        last <- last[-zero]
        tg$prob[last] <- tg$prob[last] / sum(tg$prob[last])
      }

      kept[[length(kept) + 1]] <- tg
      if (ty == "c" && n_ev == 2) grouped <- c(grouped, id)

    } else {

      ## never recovered
      if (!release_cond) {
        drop$nonrec_recapture <- c(drop$nonrec_recapture, id)
        next()
      }
      te <- tg$t_end[!is.na(tg$t_end)][1]
      if (is.na(te)) te <- Inf
      te <- min(te, tg$t[1] + conf$max_time_tagged, eff_end)
      if (!(te > tg$t[1])) {
        drop$t_end <- c(drop$t_end, id)
        next()
      }
      tg$t_end <- te
      kept[[length(kept) + 1]] <- tg
      grouped <- c(grouped, id)
    }
  }

  note(drop$outside, "the recovery lies outside the time range of the effort data")
  note(drop$zero, "there is no capture effort at the recovery position and time")
  note(drop$remote_single, "remote tags without any transmitted observation carry no information")
  note(drop$nonrec_recapture, "tags that were never recovered do not enter the recapture-conditioned likelihood")
  note(drop$t_end, "the tag was released after the end of the effort data")
  note_rows <- function(ids, txt) {
    if (length(ids) > 0) {
      notes <<- c(notes, paste0(length(ids), " detection row", if (length(ids) == 1) "" else "s",
                                " removed because ", txt, " (tag id",
                                if (length(unique(ids)) == 1) "" else "s", ": ",
                                .format_ids(unique(ids)), ")."))
    }
  }
  note_rows(drop_rows$det_off, "the detector was not deployed at the time of the detection")
  note_rows(drop_rows$det_zero, "the detection effort is zero everywhere at the time of the detection")
  if (length(drop_rows$det_bin) > 0) {
    notes <- c(notes, paste0(length(drop_rows$det_bin), " detection rows merged into ",
                             "the first detection of their detector and bin ",
                             "(conf$detection_bin)."))
  }
  if (length(bin_sets) > 0) .det_bin_cost(bin_sets, verbose)
  if (verbose) for (nt in notes) message(nt)

  if (length(kept) == 0) stop("No tags left for the effort module.", call. = FALSE)

  aug <- do.call(rbind, kept)
  aug <- aug[order(aug$.row), , drop = FALSE]

  list(tags = aug, keep = seq_len(nrow(tags)) %in% aug$.row, grouped = grouped)
}


## Add the effort module to the data list nll() is taped with. The tags are
## replaced by the kept rows (see .prep_effort_model()), with the internal
## columns, split exactly as .nll_data() splits dat$tags, so that tag i here is
## tag i of the fit and every per-tag report lines up. `eff_single` marks the
## tags run through the per-tag passes; the others are in the release groups.
.nll_data_effort <- function(tmb_all, prep, conf) {

  tags <- prep$tags
  tags$.row <- NULL
  tl <- split(tags, tags$id)
  grouped <- names(tl) %in% prep$grouped

  tmb_all$tags <- tl
  tmb_all$eff_single <- !grouped
  tmb_all$t_ref_eff <- tmb_all$trange[1]
  ## binned detections (CTMC only; see .ctmc_tag_pass_binned())
  tmb_all$det_bin <- if (isTRUE(tmb_all$engine == 2)) conf[["detection_bin"]] else NULL
  tmb_all$det_bin_origin <- if (is.null(conf$detection_bin_origin)) 0 else
    conf$detection_bin_origin

  ## detection effort with detectors: each deployment's kernel at the grid
  ## cells (data), the weight of a detection by it (eff$det_w())
  ne <- length(tmb_all$effort_types)
  tmb_all$det_K <- vector("list", ne)
  xyg <- tmb_all$grid$xygrid
  if (!is.null(xyg) && !is.null(tmb_all$effort_det)) {
    for (e in seq_len(ne)) {
      info <- tmb_all$effort_det[[e]]
      if (!is.null(info)) tmb_all$det_K[[e]] <- .det_kernel_cells(xyg, info$table, info$kernel)
    }
  }

  ## the groups step on the per-tag passes' breaks: the CTMC lattice, so that
  ## the generator is constant within every step, and the KF grid of nll()
  ## (kf_breaks, which holds the effort slices)
  breaks <- if (isTRUE(tmb_all$engine == 2)) {
    .ctmc_lattice(tmb_all)$breaks
  } else {
    .ctmc_breaks(tmb_all)
  }
  tmb_all$groups <- .make_release_groups(tl[grouped], which(grouped),
                                         tmb_all, breaks)
  tmb_all
}


## Release groups for the effort module. Tags released at the same position
## (KF) or cell (CTMC) and time share one propagation, on a time grid that
## contains the release, every recovery candidate time, every end of
## observation and the lattice breaks, split into steps of at most min_dt.
## `idx` are the positions of the tags in the tag list nll() sees; recoveries
## refer to their tag and row there (`ti`, `row`).
.make_release_groups <- function(tag_list, idx, dat, breaks) {

  if (length(tag_list) == 0) return(list())

  rel <- do.call(rbind, lapply(tag_list, function(tg) tg[1, c("t", "x", "y", "ic")]))
  key <- if (isTRUE(dat$engine == 2)) {
    paste(rel$ic, format(rel$t, digits = 15))
  } else {
    paste(format(rel$x, digits = 15), format(rel$y, digits = 15), format(rel$t, digits = 15))
  }
  grp <- split(seq_along(tag_list), factor(key, levels = unique(key)))

  dt_min <- dat$min_dt

  unname(lapply(grp, function(ii) {

    tgs <- tag_list[ii]
    t0 <- rel$t[ii[1]]

    rec <- list()
    nonrec_t <- numeric(0)
    for (j in seq_along(tgs)) {
      tg <- tgs[[j]]
      if (nrow(tg) == 1) {
        nonrec_t <- c(nonrec_t, tg$t_end[1])
      } else {
        rows <- which(match(tg$event, unique(tg$event)) == 2)
        rec[[length(rec) + 1]] <- data.frame(
          ti = idx[ii[j]], row = rows, t = tg$t[rows],
          e = tg$.e[rows], prob = tg$prob[rows],
          tt = as.integer(tg$tag_type[rows]))
      }
    }
    rec <- if (length(rec) > 0) do.call(rbind, rec) else NULL

    targets <- sort(unique(c(rec$t, nonrec_t)))
    ## the time grid of the per-tag passes (.time_grid(), dat$min_dt resolved
    ## by .resolve_min_dt(); Inf = no sub-steps)
    out <- .time_grid(c(t0, targets), dt_min, breaks)
    ts <- out$ts
    near <- function(tt) vapply(tt, function(z) which.min(abs(ts - z)), integer(1))

    if (!is.null(rec)) rec$k <- near(rec$t)
    nonrec_k <- if (length(nonrec_t) > 0) {
      as.integer(table(factor(near(nonrec_t), levels = seq_along(ts))))
    } else {
      integer(length(ts))
    }

    list(t0 = t0,
         x0 = rel$x[ii[1]],
         y0 = rel$y[ii[1]],
         ic0 = rel$ic[ii[1]],
         members = idx[ii],
         ts = ts,
         dts = diff(ts),
         nts = length(ts),
         rec = rec,
         nonrec_n = nonrec_k)
  }))
}


## All effort slice boundaries (starts and ends) as integration grid points
.effort_breaks <- function(dat) {
  if (is.null(dat$effort)) return(numeric(0))
  br <- c(unlist(dat$time_eff), unlist(dat$tlim_eff))
  sort(unique(br[is.finite(br)]))
}


## Likelihood pieces --------------------------------------------------------------------

## The effort module inside nll(): rates and capture-rate closures shared by
## the KF and the CTMC passes. Built once per nll() call, so the effort cache
## below lives for one taping only (it holds data, but keep it that way; see
## .ctmc_gen_cache()).
.effort_ctx <- function(par, dat, xygrid) {

  "c" <- RTMB::ADoverload("c")
  "[<-" <- RTMB::ADoverload("[<-")

  ne <- length(dat$effort_types)
  nc <- if (is.null(xygrid)) 0L else nrow(xygrid)
  liv <- .get_liv(dat$effort, deriv = FALSE)$liv
  ## capture types remove the animal (hazards, absorbing states); detection
  ## types only record it (see prep_effort())
  cap <- .eff_types_of(dat, "capture")
  det <- .eff_types_of(dat, "detection")

  ## effort at (possibly AD) positions; zero outside the effort time range
  eff_xy <- function(xy, tt, e) {
    it <- .effort_index(tt, dat$time_eff[[e]], dat$tlim_eff[[e]])
    if (it == 0L) return(rep(0, nrow(xy)))
    liv[[e]][[it]](xy[, 1], xy[, 2])
  }

  ## effort at the grid cells: data, so evaluated once per effort slice
  cache <- new.env(parent = emptyenv())
  eff_cells <- function(tt, e) {
    it <- .effort_index(tt, dat$time_eff[[e]], dat$tlim_eff[[e]])
    if (it == 0L) return(rep(0, nc))
    key <- paste0(e, "_", it)
    if (is.null(cache[[key]])) {
      v <- liv[[e]][[it]](xygrid[, 1], xygrid[, 2])
      v[is.na(v)] <- 0
      cache[[key]] <- v
    }
    cache[[key]]
  }

  list(ne = ne,
       cap = cap,
       det = det,
       ## FALSE: the detection columns of the generator stay empty. The
       ## generator of the monitored tags (.eff_monitored()) sets it TRUE.
       monitor = FALSE,
       n_abs = ne + 3L,
       release_cond = !identical(dat$conditioning, "recapture"),
       rate_M = exp(par$logM),
       rate_loss = exp(par$logTagLossRate),
       rho = 1 / (1 + exp(-par$logitReport)),
       ## log[(1 - tagging mortality) * (1 - initial tag loss)]
       log_init = -RTMB::logspace_add(0, par$logitTagMort) -
         RTMB::logspace_add(0, par$logitTagLossInit),
       ## capture rates of all effort types
       F_xy = function(xy, tt) {
         lapply(seq_len(ne), function(e) .capture_rate(eff_xy(xy, tt, e), e, tt, par, dat))
       },
       F_cells = function(tt) {
         lapply(seq_len(ne), function(e) .capture_rate(eff_cells(tt, e), e, tt, par, dat))
       },
       ## weights over the cells of a detection by type e at time tt: the
       ## rate of deployment r (q times its kernel) or, without a detector, the
       ## rate of the summed field
       det_w = function(e, r, tt) {
         if (r > 0L) return(.eff_q(e, tt, par, dat) * dat$det_K[[e]][, r])
         .capture_rate(eff_cells(tt, e), e, tt, par, dat)
       },
       ## detection rate over the cells of type e at time tt from the kernels of
       ## its deployed detectors, leaving out deployments `excl` (binned
       ## detections: the generators with a subset of the detectors as
       ## killers). Types without detectors: the rate of the field.
       det_sub = function(e, tt, excl) {
         K <- dat$det_K[[e]]
         if (is.null(K)) return(.capture_rate(eff_cells(tt, e), e, tt, par, dat))
         tab <- dat$effort_det[[e]]$table
         eps <- 1e-9 * max(1, abs(tt))
         on <- which(tab$t_on <= tt + eps & tt + eps < tab$t_off)
         on <- setdiff(on, excl)
         if (length(on) == 0) return(rep(0, nc))
         .eff_q(e, tt, par, dat) * rowSums(K[, on, drop = FALSE])
       },
       ## The part of the CTMC generator cache key the hazards add: the effort
       ## slices, and the time itself when a trend makes the capture rate vary
       ## within a slice. Without it a generator from the wrong effort slice is
       ## silently reused.
       key = function(tt) {
         k <- paste(vapply(seq_len(ne), function(e) {
           .effort_index(tt, dat$time_eff[[e]], dat$tlim_eff[[e]])
         }, integer(1)), collapse = ",")
         if (any(dat$use_trend)) k <- paste0(k, "|", format(tt, digits = 15))
         k
       })
}


## total hazard
.eff_Z <- function(eff, Fl) {
  Z <- eff$rate_M + eff$rate_loss
  for (e in eff$cap) Z <- Z + Fl[[e]]
  Z
}


## capture rate of one effort type, or of all capture types if the type is
## unknown (0), optionally weighted by the reporting rate
.eff_F_pick <- function(eff, Fl, e, reported) {
  if (e > 0) return(if (reported) eff$rho[e] * Fl[[e]] else Fl[[e]])
  out <- 0
  for (k in eff$cap) out <- out + (if (reported) eff$rho[k] * Fl[[k]] else Fl[[k]])
  out
}


## The effort context of the tags monitored by detection effort: the same
## rates, with the detection columns of the generator filled. A separate
## generator cache (its key differs), since the unmonitored tags must not leak
## mass into the detection states.
.eff_monitored <- function(eff) {
  if (length(eff$det) == 0) return(NULL)
  out <- eff
  out$monitor <- TRUE
  key0 <- eff$key
  out$key <- function(tt) paste0("det|", key0(tt))
  out
}


## Is row j of tag a detection by detection effort?
.eff_is_det_row <- function(eff, tag, j) {
  e <- tag$.e[j]
  !is.null(e) && e > 0L && e %in% eff$det
}


## Is tag (a data frame with the effort columns) monitored by detection effort?
.eff_is_monitored <- function(tag) {
  isTRUE(tag$.mon[1] == 1L)
}


## Absorbing states of the CTMC generator (at dt = 1, like the movement part):
## reported capture per capture effort type, mortality, tag loss, unreported
## capture, and (monitored tags only) a detection state per detection type.
## The diagonal is set by the caller, over the cells only.
.eff_hazards <- function(Mstar, eff, tt, nc) {

  "c" <- RTMB::ADoverload("c")
  "[<-" <- RTMB::ADoverload("[<-")

  ne <- eff$ne
  Fl <- eff$F_cells(tt)
  idx <- 1:nc
  unrep <- rep(0, nc)
  for (e in eff$cap) {
    Mstar[cbind(idx, rep(nc + e, nc))] <- eff$rho[e] * Fl[[e]]
    unrep <- unrep + (1 - eff$rho[e]) * Fl[[e]]
  }
  ## detection types: a detection state each, filled only in the generator of
  ## the monitored tags; its mass is the probability of a detection in the step
  ## (eff$excl: binned detections, see .ctmc_det_ctx())
  if (isTRUE(eff$monitor)) {
    for (e in eff$det) {
      rate <- if (is.null(eff$excl)) Fl[[e]] else
        eff$det_sub(e, tt, eff$excl[[as.character(e)]])
      Mstar[cbind(idx, rep(nc + e, nc))] <- rate
    }
  }
  Mstar[cbind(idx, rep(nc + ne + 1L, nc))] <- rep(1, nc) * eff$rate_M
  Mstar[cbind(idx, rep(nc + ne + 2L, nc))] <- rep(1, nc) * eff$rate_loss
  Mstar[cbind(idx, rep(nc + ne + 3L, nc))] <- unrep
  Mstar
}


## Terminal log-likelihood term of an individual track (KF), added to the
## location density of its final observation
.eff_terminal_kf <- function(eff, tag, j, pred_xy, tt) {
  e <- tag$.e[j]
  xy_obs <- matrix(c(tag$x[j], tag$y[j]), 1, 2)
  if (tag$.retrieval[1] == 1L) {
    Fl <- eff$F_xy(xy_obs, tt)
    if (eff$release_cond) return(log(.eff_F_pick(eff, Fl, e, TRUE)))
    return(log(.eff_F_pick(eff, Fl, e, FALSE)) -
             log(.eff_F_pick(eff, eff$F_xy(pred_xy, tt), e, FALSE)))
  }
  if (!eff$release_cond) return(0)
  ec <- tag$.end_cause[1]
  if (ec == 1L) return(log(eff$rate_loss))
  if (ec == 2L) return(log(eff$rate_M))
  if (ec == 3L) return(log(.eff_F_pick(eff, eff$F_xy(xy_obs, tt), e, FALSE)))
  0
}


## Weights over the grid cells by which the predicted distribution of row j is
## multiplied to give the distribution of the observed position, as the
## likelihood scores it (.eff_terminal_ctmc(), .ctmc_effort_group_pass()): the
## capture rate at the recovery of a tag retrieved by capture (reported under
## release conditioning, so an unknown effort type is weighted by reporting),
## at a capture that ends a remote record, and the detection rate at a
## detection by detection effort. NULL for every other row, whose
## position does not depend on capture. Used by tag_predictions().
.eff_pred_weights <- function(eff, tag, j, tt) {
  ## a detection by detection effort (any row of a monitored tag): its rate
  if (.eff_is_monitored(tag) && .eff_is_det_row(eff, tag, j)) {
    return(as.numeric(eff$det_w(tag$.e[j], tag$.det[j], tt)))
  }
  ev <- .tag_events(tag)
  if (ev[j] != max(ev)) return(NULL)
  e <- tag$.e[j]
  if (tag$.retrieval[1] == 1L) {
    return(as.numeric(.eff_F_pick(eff, eff$F_cells(tt), e, eff$release_cond)))
  }
  if (eff$release_cond && tag$.end_cause[1] == 3L) {
    return(as.numeric(.eff_F_pick(eff, eff$F_cells(tt), e, FALSE)))
  }
  NULL
}


## Terminal log-likelihood term of an individual track (CTMC): replaces the
## location term log(sum(pred_dist * this_dist)) of its final observation
.eff_terminal_ctmc <- function(eff, tag, j, pred_dist, this_dist, tt) {
  e <- tag$.e[j]
  if (tag$.retrieval[1] == 1L) {
    Fl <- eff$F_cells(tt)
    if (eff$release_cond) {
      return(log(sum(pred_dist * this_dist * .eff_F_pick(eff, Fl, e, TRUE))))
    }
    Fe <- .eff_F_pick(eff, Fl, e, FALSE)
    return(log(sum(pred_dist * this_dist * Fe)) - log(sum(pred_dist * Fe)))
  }
  base <- log(sum(pred_dist * this_dist))
  if (!eff$release_cond) return(base)
  ec <- tag$.end_cause[1]
  if (ec == 1L) return(base + log(eff$rate_loss))
  if (ec == 2L) return(base + log(eff$rate_M))
  if (ec == 3L) {
    return(log(sum(pred_dist * this_dist * .eff_F_pick(eff, eff$F_cells(tt), e, FALSE))))
  }
  base
}

## Simulation ---------------------------------------------------------------------------

##' Simulate capture effort fields
##'
##' @description
##' Simulates effort fields on a grid for simulation studies with the effort
##' module, e.g. to show how patchy or habitat-linked effort biases movement
##' estimates when it is ignored.
##'
##' @param grid A grid (see [create_grid()]).
##' @param n_types Number of effort types (fleets, gears, methods).
##' @param times Start times of the effort time slices.
##' @param method How effort is distributed in space:
##'   \itemize{
##'     \item `"field"` -- a log-Gaussian random field (patchy effort),
##'     \item `"blobs"` -- a few Gaussian hotspots,
##'     \item `"uniform"` -- the same effort everywhere,
##'     \item `"covariate"` -- a function `fun` of a covariate, e.g. effort
##'       that follows a temperature front; this confounds effort with habitat.
##'   }
##' @param cov Covariate fields for `method = "covariate"` (the first one is
##'   used).
##' @param fun Function mapping covariate values to effort for
##'   `method = "covariate"`. Default: `exp(scale(z))`.
##' @param n_blobs Number of hotspots for `method = "blobs"`.
##' @param blob_sd Spatial spread of the hotspots; defaults to 15% of the grid
##'   extent.
##' @param field_sd Standard deviation of the log-effort random field.
##' @param rho_t Correlation of the random field between successive slices.
##' @param seasonal Optional `c(amplitude, period)`: effort is multiplied by
##'   `1 + amplitude * sin(2 * pi * t / period)`.
##' @param trend Log-linear trend of effort over time.
##' @param prop_zero Proportion of cells without any effort in each slice (the
##'   cells with the lowest effort).
##' @param mean_effort Mean effort over all cells and slices.
##' @param type_names Names of the effort types. Default `type1`, `type2`, ...
##' @param kind `"capture"` or `"detection"`, one value or one per effort type
##'   (see [prep_effort()]).
##' @param tref Optional time reference.
##'
##' @return An `admove_effort` object.
##'
##' @examples
##' grid <- create_grid()
##' eff <- sim_effort(grid, n_types = 2, times = seq(0, 0.9, by = 0.1))
##'
##' @keywords internal
##' @noRd
sim_effort <- function(grid = NULL,
                       n_types = 1,
                       times = 0,
                       method = c("field", "blobs", "uniform", "covariate"),
                       cov = NULL,
                       fun = NULL,
                       n_blobs = 3,
                       blob_sd = NULL,
                       field_sd = 1,
                       rho_t = 0.8,
                       seasonal = NULL,
                       trend = 0,
                       prop_zero = 0,
                       mean_effort = 1,
                       type_names = NULL,
                       kind = "capture",
                       tref = NULL) {

  .check_experimental()
  method <- match.arg(method)
  grid <- create_grid(grid)
  xcen <- x_centers(grid)
  ycen <- y_centers(grid)
  nx <- length(xcen)
  ny <- length(ycen)
  nt <- length(times)
  if (is.null(type_names)) type_names <- paste0("type", seq_len(n_types))
  if (length(type_names) != n_types) stop("'type_names' needs one name per effort type.", call. = FALSE)

  if (method == "covariate") {
    if (is.null(cov)) stop("method = \"covariate\" needs 'cov'.", call. = FALSE)
    cov <- .make_cov_list(cov)
    if (is.null(fun)) {
      zz <- as.numeric(cov[[1]])
      mu <- mean(zz, na.rm = TRUE)
      sdv <- stats::sd(zz, na.rm = TRUE)
      if (!is.finite(sdv) || sdv == 0) sdv <- 1
      fun <- function(z) exp((z - mu) / sdv)
    }
    liv_cov <- .get_liv(cov[1], deriv = FALSE)$liv[[1]]
    time_cov <- as.numeric(dimnames(cov[[1]])[[3]])
  }

  one_type <- function() {

    a <- array(0, dim = c(nx, ny, nt))

    if (method == "field") {
      rho_s <- mean(grid$cellsize) / 0.125
      prev <- NULL
      for (j in seq_len(nt)) {
        f <- .get_cov_one(grid, sd = 1, nu = 2, rho = rho_s, delta = 0.1,
                          matern = TRUE, simple = FALSE)
        f <- (f - mean(f, na.rm = TRUE)) / stats::sd(as.numeric(f), na.rm = TRUE)
        if (!is.null(prev)) f <- rho_t * prev + sqrt(1 - rho_t^2) * f
        prev <- f
        a[, , j] <- exp(field_sd * f)
      }
    } else if (method == "blobs") {
      if (is.null(blob_sd)) blob_sd <- 0.15 * mean(c(diff(grid$xrange), diff(grid$yrange)))
      bx <- stats::runif(n_blobs, grid$xrange[1], grid$xrange[2])
      by <- stats::runif(n_blobs, grid$yrange[1], grid$yrange[2])
      bw <- stats::runif(n_blobs, 0.5, 1)
      m <- matrix(0, nx, ny)
      for (k in seq_len(n_blobs)) {
        m <- m + bw[k] * exp(-(outer((xcen - bx[k])^2, rep(1, ny)) +
                                 outer(rep(1, nx), (ycen - by[k])^2)) / (2 * blob_sd^2))
      }
      for (j in seq_len(nt)) a[, , j] <- m
    } else if (method == "uniform") {
      a[] <- 1
    } else {
      xy <- expand.grid(x = xcen, y = ycen)
      for (j in seq_len(nt)) {
        it <- max(1L, t2index(times[j], time_cov))
        z <- liv_cov[[it]](xy$x, xy$y)
        a[, , j] <- matrix(fun(z), nx, ny)
      }
    }

    for (j in seq_len(nt)) {
      mult <- exp(trend * (times[j] - times[1]))
      if (!is.null(seasonal)) {
        mult <- mult * max(0, 1 + seasonal[1] * sin(2 * pi * times[j] / seasonal[2]))
      }
      a[, , j] <- a[, , j] * mult
      if (prop_zero > 0) {
        v <- a[, , j]
        thr <- stats::quantile(v, prop_zero, na.rm = TRUE)
        v[v <= thr] <- 0
        a[, , j] <- v
      }
    }

    a[!is.finite(a)] <- 0
    a[is.na(grid$celltable)] <- 0
    if (mean(a) > 0) a <- a / mean(a) * mean_effort
    dimnames(a) <- list(as.character(xcen), as.character(ycen), as.character(times))
    a
  }

  lst <- lapply(seq_len(n_types), function(i) one_type())
  names(lst) <- type_names

  prep_effort(lst, kind = kind, sref = sref(grid), tref = tref, verbose = FALSE)
}


## Hazard description for the fate simulation (see .sim_one_tag())
## cells = TRUE (sim_engine "ctmc", xy a cell centre): detectors use the rate
## of the likelihood, the kernel averaged over the cell; the exact kernel at a
## centre differs by up to a factor 4 next to a receiver and biases the
## estimates of a simulation study.
.sim_hazard <- function(dat, conf, par, cells = FALSE) {

  liv <- .get_liv(dat$effort, deriv = FALSE)$liv
  ne <- length(dat$effort_types)
  link <- conf$effort_link
  if (length(link) != ne) link <- rep("linear", ne)
  dd <- list(effort_link = link,
             t_ref_eff = dat$trange[1],
             effort_scale = dat$effort_scale,
             effort_ping = dat$effort_ping)

  F_fun <- function(xy, t) {
    vapply(seq_len(ne), function(e) {
      it <- .effort_index(t, dat$time_eff[[e]], dat$tlim_eff[[e]])
      if (it == 0L) return(0)
      E <- liv[[e]][[it]](xy[, 1], xy[, 2])
      if (!is.finite(E) || E < 0) E <- 0
      as.numeric(.capture_rate(E, e, t, par, dd))
    }, numeric(1))
  }

  ## detection effort: the detection rate of every deployment of a detector
  ## type at xy (exact kernel, or with cells its cell average), or of the field
  kern_fun <- if (cells) .det_kernel_cells else .det_kernel_at
  kinds <- dat$effort_kind
  if (length(kinds) != ne) kinds <- rep("capture", ne)
  det <- which(kinds == "detection")
  D_fun <- function(xy, t) {
    lapply(det, function(e) {
      info <- dat$effort_det[[e]]
      if (is.null(info)) {
        it <- .effort_index(t, dat$time_eff[[e]], dat$tlim_eff[[e]])
        if (it == 0L) return(c(field = 0))
        E <- liv[[e]][[it]](xy[, 1], xy[, 2])
        if (!is.finite(E) || E < 0) E <- 0
        return(c(field = as.numeric(.capture_rate(E, e, t, par, dd))))
      }
      tb <- info$table
      on <- tb$t_on <= t & t < tb$t_off
      q <- .eff_q(e, t, par, dd)
      r <- numeric(nrow(tb))
      if (any(on)) r[on] <- q * kern_fun(xy, tb[on, , drop = FALSE], info$kernel)[1, ]
      r
    })
  }

  list(F_fun = F_fun,
       cap = which(kinds == "capture"),
       det = det,
       D_fun = D_fun,
       det_tab = lapply(det, function(e) dat$effort_det[[e]]$table),
       M = exp(par$logM),
       lam = exp(par$logTagLossRate),
       rho = stats::plogis(par$logitReport),
       tau = stats::plogis(par$logitTagMort),
       h = stats::plogis(par$logitTagLossInit))
}


## Observed part of a simulated track under the effort module
.sim_effort_observations <- function(tmp, tag_type, remote, effort_types,
                                     dt_obs, n_resightings, n_candidates,
                                     candidate_sd, grid) {

  fate <- attr(tmp, "fate")
  attr(tmp, "fate") <- NULL
  n <- nrow(tmp)
  tmp$effort_type <- NA_character_
  tmp$retrieval <- if (remote) "remote" else "capture"
  tmp$end_cause <- NA_character_

  captured <- fate$cause == "capture"
  if (captured) tmp$effort_type[n] <- effort_types[fate$effort_type]

  ## monitored by detection effort: the detections are the record, followed
  ## by the capture if it ends it
  dets <- attr(tmp, "detections")
  attr(tmp, "detections") <- NULL
  if (!is.null(dets)) {
    tmp$detector <- NA_character_
    rel <- tmp[1, , drop = FALSE]
    if (nrow(dets) == 0) return(rel)
    rows <- rel[rep(1, nrow(dets)), , drop = FALSE]
    rows$t <- dets$t
    rows$x <- dets$x
    rows$y <- dets$y
    rows$effort_type <- effort_types[dets$e]
    rows$detector <- dets$detector
    out <- rbind(rel, rows)
    if (captured) {
      end <- tmp[n, , drop = FALSE]
      end$end_cause <- "capture"
      out <- rbind(out, end)
    }
    rownames(out) <- NULL
    return(out)
  }

  ## thin a track to roughly dt_obs, keeping release and last position
  thin <- function(d) {
    if (nrow(d) <= 2 || is.null(dt_obs) || !is.finite(dt_obs)) return(d)
    k <- floor((d$t - d$t[1]) / dt_obs + 1e-8)
    keep <- !duplicated(k)
    keep[nrow(d)] <- TRUE
    d[keep, , drop = FALSE]
  }

  if (!remote) {
    ## data only through a reported capture
    if (!(captured && fate$reported) || n < 2) return(tmp[1, , drop = FALSE])
    if (tag_type == "c") {
      rec <- tmp[c(1, n), , drop = FALSE]
      if (n_candidates > 1) rec <- .add_sim_candidates(rec, n_candidates, candidate_sd, grid)
      return(rec)
    }
    return(thin(tmp))
  }

  ## remote: the record ends with the fate or the programmed end
  cause <- switch(fate$cause,
                  none = "scheduled",
                  capture = "capture",
                  mortality = "mortality",
                  tagging_mortality = "mortality",
                  tag_loss = "detached",
                  tag_loss_init = "detached")
  if (tag_type == "s") {
    if (n < 2) return(tmp[1, , drop = FALSE])
    k <- max(1, round(stats::runif(1, n_resightings[1], n_resightings[2])))
    ind <- sort(sample(2:n, min(k, n - 1)))
    out <- tmp[c(1, ind), , drop = FALSE]
    ## only a transmitted or observed end carries the end cause
    if (ind[length(ind)] == n) out$end_cause[nrow(out)] <- cause else out$effort_type[] <- NA
    return(out)
  }
  out <- thin(tmp)
  out$end_cause[nrow(out)] <- cause
  out
}


## Copy the (known) tag rates of the simulation into a parameter list for fitting
.copy_tag_rates <- function(par, par_sim) {
  for (nm in c("logitTagMort", "logitTagLossInit", "logTagLossRate", "logitReport")) {
    if (!is.null(par_sim[[nm]]) && length(par_sim[[nm]]) == length(par[[nm]])) {
      par[[nm]] <- par_sim[[nm]]
    }
  }
  par
}


## Post-processing --------------------------------------------------------------------

## Capture rates at the prediction grid and times (cells x times x effort types)
.predict_capture_rate <- function(dat, conf, par) {

  xy <- dat$pred$grid$xygrid
  tt <- dat$pred$time
  ne <- length(dat$effort_types)
  dd <- list(effort_link = conf$effort_link,
             t_ref_eff = dat$trange[1],
             effort_scale = dat$effort_scale,
             effort_ping = dat$effort_ping)

  out <- array(NA_real_, dim = c(nrow(xy), length(tt), ne),
               dimnames = list(NULL, as.character(tt), dat$effort_types))
  for (e in seq_len(ne)) {
    for (j in seq_along(tt)) {
      E <- .effort_at_points(dat, xy[, 1], xy[, 2], rep(tt[j], nrow(xy)), e, engine = 1)
      out[, j, e] <- as.numeric(.capture_rate(E, e, tt[j], par, dd))
    }
  }
  out
}


## Effort module part of summarise_fit()
.summarise_effort <- function(x, labw, ndigits) {

  pl <- x$pl
  map <- x$map
  types <- x$dat$effort_types
  fixed <- function(nm) !is.null(map[[nm]]) && all(is.na(map[[nm]]))
  ## rates stored at the +-20 limits of their link scale are shown as 0 and 1
  lab <- function(v, nm) paste0(paste(signif(ifelse(v < 1e-8, 0, ifelse(v > 1 - 1e-8 & v <= 1, 1, v)), 4),
                                      collapse = ", "),
                                if (fixed(nm)) " (fixed)" else "")

  cat(" Effort module (", x$conf$conditioning, "-conditioned; effort types: ",
      paste(types, collapse = ", "), ")\n", sep = "")
  cat(sprintf(paste0("  %-", labw, "s %s\n"), "mortality M:", lab(exp(pl$logM), "logM")))
  ping <- x$dat$effort_ping
  ping_on <- !is.null(pl$logitDetP) && length(ping) == length(types) && is.finite(ping)
  if (any(ping_on)) {
    qv <- exp(pl$logQ)
    qv[ping_on] <- ping[ping_on] * stats::plogis(pl$logitDetP[ping_on])
    cat(sprintf(paste0("  %-", labw, "s %s\n"), "capture efficiency q:",
                paste(signif(qv, 4), collapse = ", ")))
    cat(sprintf(paste0("  %-", labw, "s %s\n"), "detection prob. per ping:",
                paste(ifelse(ping_on, signif(stats::plogis(pl$logitDetP), 4), "-"),
                      collapse = ", ")))
  } else {
    cat(sprintf(paste0("  %-", labw, "s %s\n"), "capture efficiency q:", lab(exp(pl$logQ), "logQ")))
  }
  if (any(x$conf$effort_link == "power")) {
    cat(sprintf(paste0("  %-", labw, "s %s\n"), "effort exponent b:", lab(exp(pl$logB), "logB")))
  }
  if (any(x$conf$use_trend)) {
    cat(sprintf(paste0("  %-", labw, "s %s\n"), "efficiency trend:", lab(pl$trendQ, "trendQ")))
  }
  cat(sprintf(paste0("  %-", labw, "s %s\n"), "tagging mortality:",
              lab(stats::plogis(pl$logitTagMort), "logitTagMort")))
  cat(sprintf(paste0("  %-", labw, "s %s\n"), "initial tag loss:",
              lab(stats::plogis(pl$logitTagLossInit), "logitTagLossInit")))
  cat(sprintf(paste0("  %-", labw, "s %s\n"), "tag loss rate:",
              lab(exp(pl$logTagLossRate), "logTagLossRate")))
  cat(sprintf(paste0("  %-", labw, "s %s\n"), "reporting rate:",
              lab(stats::plogis(pl$logitReport), "logitReport")))
  cat("\n")
  invisible(NULL)
}


##' Plot capture rates
##'
##' @description
##' Maps the estimated capture rate \eqn{F_e(x, t)} of one effort type at the
##' prediction times of a fitted model with effort.
##'
##' @param x A fitted `admove` object with effort and predictions.
##' @param i Index or name of the effort type. Default: `1`.
##' @param select Indices of the prediction times to show. Default: all.
##' @param plot_land Logical; add land. Default: `FALSE`.
##' @param auto_layout Logical; arrange the panels automatically. Default:
##'   `TRUE`.
##' @param col Colour palette. Default: the palette of the other estimate plots
##'   (pale to mid teal), distinct from the effort input palette of
##'   [plot_effort()].
##' @param ... Further arguments passed to [graphics::image()].
##'
##' @return Invisibly `NULL`.
##'
##' @keywords internal
##' @noRd
plot_capture_rate <- function(x, i = 1, select = NULL, plot_land = FALSE,
                              auto_layout = TRUE, col = .est_col(), ...) {

  .check_class(x, "admove")
  cr <- x$pred$capture_rate
  if (is.null(cr)) stop("No capture rates in the fit. Fit a model with effort and predictions.",
                        call. = FALSE)
  if (is.character(i)) i <- match(i, dimnames(cr)[[3]])
  if (is.na(i)) stop("Unknown effort type.", call. = FALSE)
  if (is.null(select)) select <- seq_len(dim(cr)[2])

  if (auto_layout) {
    opar <- graphics::par(no.readonly = TRUE)
    on.exit(suppressWarnings(graphics::par(opar)))
    graphics::par(mfrow = grDevices::n2mfrow(length(select)), mar = c(3, 3, 2, 1))
  }

  g <- x$dat$pred$grid
  zlim <- range(cr[, select, i], na.rm = TRUE)
  for (j in select) {
    z <- matrix(NA_real_, length(g$xgr) - 1L, length(g$ygr) - 1L)
    z[cbind(g$igrid$idx, g$igrid$idy)] <- cr[, j, i]
    ## empty panel first, so land can be filled under the values and only the
    ## coastline drawn over them; see dev/code_notes.org, "Land in spatial
    ## plots"
    graphics::image(g$xgr, g$ygr, z, zlim = zlim, col = NA,
                    main = paste0(dimnames(cr)[[3]][i], ", t = ",
                                  signif(as.numeric(dimnames(cr)[[2]][j]), 4)),
                    xlab = "x", ylab = "y", asp = 1, ...)
    lg <- if (isTRUE(plot_land)) .land_under(sref(g))
    graphics::image(g$xgr, g$ygr, z, zlim = zlim, col = col, add = TRUE)
    if (isTRUE(plot_land)) .land_coast(lg)
  }
  invisible(NULL)
}


##' Plot the estimated link between effort and capture rate
##'
##' @description
##' Draws the estimated capture rate as a function of effort for each effort
##' type, \eqn{F = q g(E)}, at the reference time, with an approximate
##' confidence band.
##'
##' @param x A fitted `admove` object with effort.
##' @param n Number of effort values. Default: `100`.
##' @param CI Confidence level of the band. Default: `0.95`.
##' @param n_sim Number of parameter draws for the band. Default: `500`.
##' @param ... Further arguments passed to [graphics::plot()].
##'
##' @details
##' The band is obtained by drawing the estimated effort module parameters from
##' their approximate normal distribution (using the covariance of the fixed
##' effects from [add_sdreport()]); it is omitted if no covariance is available.
##'
##' @return Invisibly, a list with the effort values and the curves.
##'
##' @keywords internal
##' @noRd
plot_effort_link <- function(x, n = 100, CI = 0.95, n_sim = 500, ...) {

  .check_class(x, "admove")
  if (!isTRUE(x$conf$use_effort)) stop("The model has no effort module.", call. = FALSE)

  pl <- x$pl
  types <- x$dat$effort_types
  ne <- length(types)
  cols <- .admove_cols(max(ne, 2))
  dd <- list(effort_link = x$conf$effort_link, t_ref_eff = x$dat$trange[1],
             effort_scale = x$dat$effort_scale, effort_ping = x$dat$effort_ping)

  emax <- max(vapply(x$dat$effort, function(f) max(f, na.rm = TRUE), numeric(1)))
  E <- seq(0, emax, length.out = n)

  ## parameter draws
  draws <- NULL
  cf <- x$sdrep$cov.fixed
  if (!is.null(cf) && all(is.finite(cf))) {
    est <- x$opt$par
    L <- tryCatch(t(chol(cf)), error = function(e) NULL)
    if (!is.null(L)) draws <- est + L %*% matrix(stats::rnorm(length(est) * n_sim), length(est))
  }

  curves <- lapply(seq_len(ne), function(e) {
    fit_curve <- as.numeric(.capture_rate(E, e, x$dat$trange[1], pl, dd))
    band <- NULL
    if (!is.null(draws)) {
      sims <- apply(draws, 2, function(p) {
        pp <- .get_pl_from_opt(x$par, x$map, list(par = stats::setNames(p, names(x$opt$par))))
        as.numeric(.capture_rate(E, e, x$dat$trange[1], pp, dd))
      })
      band <- apply(sims, 1, stats::quantile, probs = c((1 - CI) / 2, 1 - (1 - CI) / 2))
    }
    list(fit = fit_curve, band = band)
  })

  ylim <- range(0, unlist(lapply(curves, function(z) c(z$fit, z$band))), na.rm = TRUE)
  plot(NA, xlim = range(E), ylim = ylim, xlab = "Effort", ylab = "Capture rate",
       main = "Effort link", ...)
  for (e in seq_len(ne)) {
    if (!is.null(curves[[e]]$band)) {
      graphics::polygon(c(E, rev(E)), c(curves[[e]]$band[1, ], rev(curves[[e]]$band[2, ])),
                        col = grDevices::adjustcolor(cols[e], 0.25), border = NA)
    }
    graphics::lines(E, curves[[e]]$fit, col = cols[e], lwd = 2)
  }
  graphics::legend("topleft", legend = types, col = cols[seq_len(ne)], lwd = 2, bty = "n")

  invisible(list(effort = E, curves = curves))
}
