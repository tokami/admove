#' Skipjack tuna in the Eastern Pacific Ocean
#'
#' A simulated data set of data-storage and mark-recapture tags for skipjack
#' tuna in the Eastern Pacific Ocean
#'
#' @format
#' A list with:
#' \describe{
#'   \item{sim}{The complete simulated data set of class `admove_sim`}
#'   \item{grid}{The simulation grid of class `admove_grid`}
#'   \item{cov}{The covariate fields of class `admove_cov`}
#'   \item{ctags}{Simulated mark-recapture tags}
#'   \item{dtags}{Simulated data-storage tags}
#' }
#' @source simulated with admove
"skjepo"



#' Montagu's harrier
#'
#' A simulated data set of mark-resight tags for Montagu's harrier
#'
#' @format
#' The complete simulated data set of class `admove_sim` containing:
#' \describe{
#'   \item{grid}{The simulation grid of class `admove_grid`}
#'   \item{cov}{The covariate fields of class `admove_cov`}
#'   \item{par_true}{The true parameters used for simulation}
#'   \item{tags}{Simulated tags (here: mark-resight tags)}
#'   \item{dat}{The `admove` input data of class `admove_data`}
#'   \item{conf}{A list with configuration settings}
#'   \item{par}{A list with initial parameters}
#'   \item{map}{A list with the mapping of parameters}
#' }
#'
#' @source simulated with admove
"montagus_harrier"



#' North Sea: simulated tags on real bottom temperature and currents
#'
#' Mark-recapture and data-storage tags simulated for a cod- or plaice-like
#' demersal fish in the North Sea, on real monthly bottom temperature and
#' depth-mean currents. The true movement parameters are known, so estimates
#' can be checked against them. Used as Example 1 of the admove manuscript.
#'
#' Coordinates are km in an azimuthal equidistant projection centred on 56N,
#' 3E; time is in months since 2023-01-01.
#'
#' The true model: a hump-shaped preference for bottom temperature with knots
#' at 5, 9 and 13 degC and values 0, 0.8, -1 (optimum near 8.5 degC; the fish
#' avoid the warm southern North Sea in summer), kappa = 1600 km^2 /
#' month (fixed), constant diffusion D = 600 km^2 / month, entrainment in the
#' currents gamma = 0.25, and a geolocation error of 15 km for the data-storage
#' tags. 1009 mark-recapture tags were released at six tagging sites in 2023,
#' with an exponential time at liberty (median 3 months, truncated at two
#' years, as for North Sea cod); 60 data-storage tags (ten per site) record
#' weekly positions.
#'
#' The Kalman filter moves in continuous space and does not see the
#' coastline: fit it to data set up with `setup_data(fill_na = Inf)`, which
#' fills the covariates on land, so that predicted positions near the coast
#' do not reach missing values. The CTMC moves on the sea cells of the grid.
#'
#' @format
#' A list with:
#' \describe{
#'   \item{sim}{The simulated data set of class `admove_sim`, with the true
#'     parameters in `par_true`; the model grid has 35 km cells.}
#'   \item{temp}{Monthly bottom temperature (degC) on 40 km cells, January
#'     2023 to January 2025, class `admove_cov`.}
#'   \item{cur}{Monthly depth-mean currents (m/s) on the same cells and
#'     months, class `admove_flow`.}
#'   \item{sites}{The release sites: name, nominal lon and lat, the release
#'     position `x`, `y` (model coordinates; the centre of the grid cell
#'     containing the site) and release time `t0`.}
#' }
#' @source Tags simulated with admove (`data-raw/make_northsea.R`). Fields
#'   generated using E.U. Copernicus Marine Service Information: Global Ocean
#'   Physics Reanalysis (GLOBAL_MULTIYEAR_PHY_001_030,
#'   \doi{10.48670/moi-00021}) for temperature and Global Ocean Physics
#'   Analysis and Forecast (GLOBAL_ANALYSISFORECAST_PHY_001_024,
#'   \doi{10.48670/moi-00016}) for currents, averaged to 40 km.
"northsea"
