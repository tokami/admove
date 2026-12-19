## Prepare North Sea covariates for the admove manuscript (Example 1)
## Adapted from the IOTC script (prepare_cov_data_iotc_orig.R), 2026-11-15
##
## Run from the package root (admove/); moved here from the manuscript folder
## ~/Documents/pubs/admove/examples/ (prepare_cov_data.R) on 2026-12-07.
##
## Input: monthly Copernicus Marine files from download_copernicus.R (in the
## manuscript folder, not versioned)
##   download_Temp_YYYY-MM-01.nc  thetao [lon, lat, depth, 1]  (GLO reanalysis)
##   download_U_YYYY-MM-01.nc     uo     [lon, lat, depth, 1]  (GLO analysis)
##   download_V_YYYY-MM-01.nc     vo     [lon, lat, depth, 1]
## Output: data-raw/northsea_cov.RData, the input of make_northsea.R, with
##   bott_prep  bottom temperature (admove_cov), the covariate of Example 1
##   sst_prep   surface temperature (admove_cov), for reference
##   cur        depth-mean currents (admove_flow), for setup_data(fields = )
##   sref_ns    spatial reference (aeqd centred on the North Sea, km stored)
##
## The script does not depend on the domain: it takes the extent from the
## files. NOTE: the first download used xrange = c(4, 10) instead of c(-4, 10)
## and only covers the eastern North Sea; rerun download_copernicus.R first.
##
## Generated using E.U. Copernicus Marine Service Information:
## GLOBAL_MULTIYEAR_PHY_001_030 (doi:10.48670/moi-00021) and
## GLOBAL_ANALYSISFORECAST_PHY_001_024 (doi:10.48670/moi-00016).


## dirs --------------------------------------------------------
dat_dir <- "/media/tobm/tobm_ext/outsourcing/admove/copernicus/"
res_dir <- "data-raw"
fig_dir <- tempdir()  ## check plot; not kept in the repository


## packages ----------------------------------------------------
library(admove)
library(sf)
library(ncdf4)


## settings ----------------------------------------------------
## target CRS: azimuthal equidistant centred on the North Sea, metre axes;
## admove stores the coordinates in km (crs_scale = 0.001). The centre is fixed
## (not taken from the data extent) so the simulated tags, the grid and the
## covariates of the example keep the same CRS after a new download.
crs_ns <- "+proj=aeqd +lat_0=56 +lon_0=3 +datum=WGS84 +units=m +no_defs"
sref_ns <- create_sref(crs = crs_ns, units = "km")

## covariate cell size (km). The native grid is 1/12 deg (~9 km N-S, ~5 km E-W
## at 56N). Covariates much finer than the distance a tag moves in one step
## make the KF likelihood jagged (?aggregate_cov), and the model grid of the
## example will be ~25-50 km, so 20 km is plenty.
res_cov_km <- 20

## months shown in the check plots
check_dates <- c("2023-02", "2023-08")


## helpers -----------------------------------------------------

## month label "YYYY-MM" of a file's single time step
nc_month <- function(nc) {
  tm <- ncvar_get(nc, "time")
  un <- ncatt_get(nc, "time", "units")$value
  stopifnot(length(tm) == 1L, grepl("^hours since 1950-01-01", un))
  format(as.POSIXct(tm * 3600, origin = "1950-01-01", tz = "UTC"), "%Y-%m")
}

## layer bounds from the level depths (midpoints between levels)
layer_bounds <- function(depth) {
  nz <- length(depth)
  c(0, (depth[-1] + depth[-nz]) / 2,
    depth[nz] + (depth[nz] - depth[nz - 1]) / 2)
}

## surface value, bottom value (deepest non-NA level) and the mean over the
## water column weighted by layer thickness, for one [lon, lat, depth] array
reduce_depth <- function(x, depth) {
  nz <- length(depth)
  stopifnot(dim(x)[3] == nz)
  thick <- diff(layer_bounds(depth))
  ok <- !is.na(x)
  ## index of the deepest level with a value (0 = land)
  kbot <- apply(ok, c(1, 2), function(z) if (any(z)) max(which(z)) else 0L)
  bott <- matrix(NA_real_, dim(x)[1], dim(x)[2])
  sea <- which(kbot > 0)
  idx <- cbind(row(bott)[sea], col(bott)[sea], kbot[sea])
  bott[sea] <- x[idx]
  num <- den <- matrix(0, dim(x)[1], dim(x)[2])
  for (k in seq_len(nz)) {
    xk <- x[, , k]
    okk <- ok[, , k]
    num[okk] <- num[okk] + thick[k] * xk[okk]
    den[okk] <- den[okk] + thick[k]
  }
  colmean <- num / den
  colmean[den == 0] <- NA_real_
  list(surf = x[, , 1], bott = bott, colmean = colmean,
       bottom_depth = ifelse(kbot > 0, layer_bounds(depth)[kbot + 1], NA))
}

## read all monthly files of one type into [lon, lat, month] arrays
read_type <- function(type, var) {
  files <- sort(list.files(dat_dir, pattern = paste0("^download_", type,
                                                     "_.*\\.nc$")))
  if (length(files) == 0L) stop("No files for '", type, "' in ", dat_dir)
  out <- NULL
  for (fi in seq_along(files)) {
    nc <- nc_open(file.path(dat_dir, files[fi]))
    lon <- as.numeric(ncvar_get(nc, "longitude"))
    lat <- as.numeric(ncvar_get(nc, "latitude"))
    depth <- as.numeric(ncvar_get(nc, "depth"))
    x <- ncvar_get(nc, var, collapse_degen = FALSE)[, , , 1]
    ym <- nc_month(nc)
    nc_close(nc)
    stopifnot(!is.unsorted(lon), !is.unsorted(lat))
    r <- reduce_depth(x, depth)
    if (is.null(out)) {
      out <- list(lon = lon, lat = lat, month = character(0),
                  surf = list(), bott = list(), colmean = list(),
                  bottom_depth = r$bottom_depth)
    } else {
      ## all files of a type on one grid
      stopifnot(max(abs(lon - out$lon)) < 1e-3,
                max(abs(lat - out$lat)) < 1e-3)
    }
    out$month <- c(out$month, ym)
    out$surf[[fi]] <- r$surf
    out$bott[[fi]] <- r$bott
    out$colmean[[fi]] <- r$colmean
  }
  to_arr <- function(l) {
    a <- simplify2array(l)
    dimnames(a) <- list(out$lon, out$lat, out$month)
    a
  }
  out$surf <- to_arr(out$surf)
  out$bott <- to_arr(out$bott)
  out$colmean <- to_arr(out$colmean)
  cat(type, ":", length(files), "months,", out$month[1], "to",
      tail(out$month, 1), "| lon", range(lon), "| lat", range(lat), "\n")
  out
}

## Reproject a lon/lat array [lon, lat, time] onto a regular km grid in crs_ns
## (from project_cov() of the IOTC scripts). method = "average" is the
## area-weighted mean of the non-NA source cells, so a value cannot leave the
## range of the source field and a coastal cell gets the mean of its sea part.
## Lengths in km; the CRS axes are metres.
project_cov <- function(x, crs_to, res_km, method = "average") {
  lon <- as.numeric(dimnames(x)[[1]])
  lat <- as.numeric(dimnames(x)[[2]])
  fac <- 1000
  ## the file coordinates are float32 and not exactly regular, which
  ## terra's xyz import rejects: build the source raster from its extent
  dx <- (max(lon) - min(lon)) / (length(lon) - 1)
  dy <- (max(lat) - min(lat)) / (length(lat) - 1)
  stopifnot(max(abs(diff(lon) - dx)) < 1e-3 * dx,
            max(abs(diff(lat) - dy)) < 1e-3 * dy)
  r_src <- terra::rast(xmin = min(lon) - dx / 2, xmax = max(lon) + dx / 2,
                       ymin = min(lat) - dy / 2, ymax = max(lat) + dy / 2,
                       ncols = length(lon), nrows = length(lat),
                       nlyrs = dim(x)[3], crs = "EPSG:4326")
  ## terra cell order: rows from north to south, west to east within a row
  terra::values(r_src) <- sapply(seq_len(dim(x)[3]), function(k)
    as.vector(x[, rev(seq_along(lat)), k]))
  ## target extent: the projected lon/lat box, densified edges
  edge <- rbind(expand.grid(lon = range(lon),
                            lat = seq(min(lat), max(lat), length.out = 50)),
                expand.grid(lon = seq(min(lon), max(lon), length.out = 50),
                            lat = range(lat)))
  gxy <- st_coordinates(st_transform(st_as_sf(edge, coords = c("lon", "lat"),
                                              crs = 4326), crs_to))
  res <- res_km * fac
  xmin <- floor(min(gxy[, 1]) / res) * res
  ymin <- floor(min(gxy[, 2]) / res) * res
  nx <- ceiling((max(gxy[, 1]) - xmin) / res)
  ny <- ceiling((max(gxy[, 2]) - ymin) / res)
  tmpl <- terra::rast(xmin = xmin, xmax = xmin + nx * res,
                      ymin = ymin, ymax = ymin + ny * res,
                      ncols = nx, nrows = ny, crs = st_crs(crs_to)$wkt)
  r_dst <- terra::project(r_src, tmpl, method = method)
  ## terra::as.array is [row = y (descending), col = x, layer]
  a <- aperm(terra::as.array(r_dst), c(2, 1, 3))
  a <- a[, rev(seq_len(dim(a)[2])), , drop = FALSE]
  xc <- terra::xFromCol(r_dst, seq_len(nx)) / fac
  yc <- rev(terra::yFromRow(r_dst, seq_len(ny))) / fac
  dimnames(a) <- list(as.character(xc), as.character(yc), dimnames(x)[[3]])
  a
}


## read --------------------------------------------------------
temp <- read_type("Temp", "thetao")
cur_u <- read_type("U", "uo")
cur_v <- read_type("V", "vo")

## Temp is the reanalysis, U/V the analysis product: check that they share the
## grid and the months (land masks may differ slightly, see below)
## (coordinates differ by float32 rounding, ~1e-5 deg, between the products)
same_axis <- function(a, b) length(a) == length(b) && max(abs(a - b)) < 1e-3
stopifnot(same_axis(temp$lon, cur_u$lon), same_axis(temp$lat, cur_u$lat),
          same_axis(temp$lon, cur_v$lon), same_axis(temp$lat, cur_v$lat),
          identical(cur_u$month, cur_v$month))
months <- intersect(temp$month, cur_u$month)
if (!identical(months, temp$month) || !identical(months, cur_u$month)) {
  warning("Temp and U/V cover different months; keeping the ",
          length(months), " common months.")
}
## monthly series without gaps (covariate slices are labelled by their start)
mseq <- format(seq(as.Date(paste0(months[1], "-01")),
                   as.Date(paste0(tail(months, 1), "-01")), by = "month"),
               "%Y-%m")
if (!identical(months, mseq)) {
  stop("Missing months: ", paste(setdiff(mseq, months), collapse = ", "))
}

## land mask agreement (sea cells in temp vs currents, first month)
lm_t <- !is.na(temp$surf[, , 1])
lm_u <- !is.na(cur_u$surf[, , 1])
cat("Sea cells: temp", sum(lm_t), "| currents", sum(lm_u),
    "| differ", sum(lm_t != lm_u), "\n")

## ranges
rbind(sst = range(temp$surf, na.rm = TRUE),
      bottomT = range(temp$bott, na.rm = TRUE),
      u_colmean = range(cur_u$colmean, na.rm = TRUE),
      v_colmean = range(cur_v$colmean, na.rm = TRUE),
      bottom_depth = range(temp$bottom_depth, na.rm = TRUE))


## project -----------------------------------------------------
## The currents stay geographic east/north components after the resampling
## (only the cell positions change); prep_flow() / setup_data() rotate them
## onto the grid axes and convert m/s to km per model time unit.
sel <- function(a) a[, , months, drop = FALSE]
sst_p <- project_cov(sel(temp$surf), crs_ns, res_cov_km)
bott_p <- project_cov(sel(temp$bott), crs_ns, res_cov_km)
cur_u_p <- project_cov(sel(cur_u$colmean), crs_ns, res_cov_km)
cur_v_p <- project_cov(sel(cur_v$colmean), crs_ns, res_cov_km)

## averaging cannot leave the range of the source fields
rbind(src = c(range(temp$bott, na.rm = TRUE), range(cur_u$colmean, na.rm = TRUE)),
      proj = c(range(bott_p, na.rm = TRUE), range(cur_u_p, na.rm = TRUE)))


## admove objects ----------------------------------------------
## monthly slices labelled by the first of the month (slice start)
prep_ns <- function(x) {
  prep_cov(x,
           times = as.Date(paste0(dimnames(x)[[3]], "-01")),
           date_format = "%Y-%m-%d",
           sref = sref_ns)
}
bott_prep <- prep_ns(bott_p)
sst_prep <- prep_ns(sst_p)
cur <- prep_flow(prep_ns(cur_u_p), prep_ns(cur_v_p), units = "m/s")

tref(bott_prep)
sref(bott_prep)
cur


## checks ------------------------------------------------------
## by eye: the fields must line up with the coastline after the projection
idx <- match(check_dates, months)
pdf(file.path(fig_dir, "northsea_cov_check.pdf"), 10, 8)
plot_cov(bott_prep, select = idx, plot_land = TRUE)
plot_cov(sst_prep, select = idx, plot_land = TRUE)
plot_flow(cur, select = idx, plot_land = TRUE)
dev.off()


## save --------------------------------------------------------
save(bott_prep, sst_prep, cur, sref_ns,
     file = file.path(res_dir, "northsea_cov.RData"))
