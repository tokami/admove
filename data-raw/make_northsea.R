## North Sea example data set: simulated cod/plaice-like tags on real
## bottom temperature and currents (Example 1 of the admove manuscript).
##
## Input: data-raw/northsea_cov.RData, written by data-raw/prepare_northsea_cov.R
## (run both from the package root). It holds monthly fields from
## Copernicus Marine, reprojected to an azimuthal equidistant CRS centred on
## the North Sea (56N, 3E; km) at 20 km:
##   bott_prep  bottom temperature (degC), GLOBAL_MULTIYEAR_PHY_001_030
##              (cmems_mod_glo_phy_my_0.083deg_P1M-m)
##   cur        depth-mean currents (m/s), GLOBAL_ANALYSISFORECAST_PHY_001_024
##              (cmems_mod_glo_phy-cur_anfc_0.083deg_P1M-m)
## Both from January 2023, monthly, time origin 2023-01-01, unit month.
##
## Output: data/northsea.rda, a list with
##   sim    admove_sim: tags simulated with the true parameters (par_true)
##   temp   bottom temperature, admove_cov, 40 km, Jan 2023 - Jan 2025
##   cur    depth-mean currents, admove_flow (m/s), same cells and months
##   sites  the six release sites (name, lon, lat, x, y, release time t0)
##
## Design (loosely after the North Sea cod and plaice tags of the FISHMAP
## project, ~/Documents/projects/fishmap/tagging/data): cod tags in the North
## Sea have a median liberty of ~3 months (90% < 13 months), a median
## displacement of ~110 km and a pooled diffusion (displacement^2 / 4t,
## including drift) of 800-1300 km^2/month. Here: ~900 mark-recapture tags
## released in six batches at known tagging sites in 2023, with an
## exponential time at liberty (median 3 months, truncated at 2 years), plus
## 60 data-storage tags (ten per site) with weekly positions and 15 km
## geolocation error. The data-storage tags let the example show both engines
## in their regime: the KF needs frequent positions when the drift varies in
## space (here currents and a hump-shaped preference), the CTMC also handles
## the mark-recapture tags with months between release and recapture.
## True movement: a hump-shaped preference for bottom temperature (optimum
## ~8.5 degC, avoids > 11 degC, i.e. cod-like:
## the fish leave the warm southern North Sea in summer), constant D = 600
## km^2/month, and partial entrainment in the currents, gamma = 0.25.
##
## The model grid has 35 km cells (~680 sea cells). The tracks move in
## continuous space, and the CTMC overestimates D on coarse grids that do not
## resolve the currents (true D 600: 804 on 50 km, 663 on 35 km, 628 on 25
## km). 35 km fits on a laptop in a few minutes (~4 GB without the AD
## Hessian; 25 km needs ~8 GB).

library(admove)
library(sf)

set.seed(1)

cov_file <- "data-raw/northsea_cov.RData"
load(cov_file)  ## bott_prep, sst_prep, cur, sref_ns


## covariates: 40 km, 25 months ----------------------------------
## Jan 2023 - Jan 2025 covers the releases (2023) and the recaptures (until
## month 24). Values rounded (0.01 degC, 0.1 mm/s) to keep the file small.
n_month <- 25
first_months <- function(a) {
  r <- unclass(a)[, , seq_len(n_month), drop = FALSE]
  attributes(r)[c("class", "sref", "tref")] <- attributes(a)[c("class", "sref", "tref")]
  r
}
round_cov <- function(a, digits) {
  a[] <- round(unclass(a), digits)
  a
}
temp <- round_cov(aggregate_cov(first_months(bott_prep), cellsize = 40), 2)
cur_u <- round_cov(aggregate_cov(first_months(cur$u), cellsize = 40), 4)
cur_v <- round_cov(aggregate_cov(first_months(cur$v), cellsize = 40), 4)
cur <- prep_flow(cur_u, cur_v, units = "m/s")


## model grid: 35 km, connected sea cells --------------------------
## Isolated patches (Irish Sea, sea lochs) cannot be reached from the North
## Sea on the grid; drop them.
grid <- create_grid(temp, cellsize = 35)
nb <- get_neighbours(grid)
comp <- rep(0L, nrow(nb))
k <- 0L
for (s in seq_len(nrow(nb))) {
  if (comp[s] > 0L) next
  k <- k + 1L
  comp[s] <- k
  queue <- s
  while (length(queue) > 0) {
    nn <- nb[queue[1], -1]
    queue <- queue[-1]
    nn <- nn[!is.na(nn) & comp[nn] == 0L]
    comp[nn] <- k
    queue <- c(queue, nn)
  }
}
drop <- nb[comp != which.max(tabulate(comp)), 1]
grid <- create_grid(grid, select = -which(grid$celltable %in% drop))
nrow(grid$xygrid)
plot(grid, plot_land = TRUE)


## release sites -------------------------------------------------
## Known tagging grounds of North Sea cod and plaice, one batch every two
## months in 2023 (model time in months since 2023-01-01).
sites <- data.frame(name = c("Horns Rev", "German Bight", "Dogger Bank",
                             "Skagerrak", "Fladen Ground", "Southern Bight"),
                    lon = c(7.4, 7.8, 2.0, 8.5, 0.5, 3.0),
                    lat = c(55.5, 54.3, 54.8, 57.9, 58.3, 52.8),
                    t0 = c(1.5, 3.5, 5.5, 7.5, 9.5, 11.5))
xy <- st_coordinates(st_transform(st_as_sf(sites, coords = c("lon", "lat"),
                                           crs = 4326), crs(grid)))
sites$x <- xy[, 1] * sref(grid)$crs_scale
sites$y <- xy[, 2] * sref(grid)$crs_scale
## every site on a sea cell of the grid
ix <- findInterval(sites$x, grid$xgr)
iy <- findInterval(sites$y, grid$ygr)
stopifnot(!is.na(grid$celltable[cbind(ix, iy)]))
## Releases at the centre of the site's grid cell: the CTMC starts a tag at
## its release cell, and a release point up to half a cell off-centre
## inflates D for tags recaptured within weeks (720 instead of 643 km^2 /
## month on 35 km cells). lon and lat stay the nominal site.
sites$x <- (grid$xgr[ix] + grid$xgr[ix + 1]) / 2
sites$y <- (grid$ygr[iy] + grid$ygr[iy + 1]) / 2
release_events <- cbind(x0 = sites$x, y0 = sites$y, t0 = sites$t0)


## true parameters -----------------------------------------------
## Three taxis knots: the fewest that give a hump (optimum ~8.5 degC)
knots_tax <- c(5, 9, 13) ## degC, within the 5-95% range of the field
knots_dif <- 8
dat0 <- setup_data(grid = grid, fields = list(temp = temp, cur = cur),
                   knots_tax = knots_tax, knots_dif = knots_dif,
                   knots_from = "fields")
par <- default_par(dat0, default_conf(dat0))
par$logKappa <- log(1600) ## fixed; (cellsize 40 km)^2 / month
par$alpha[] <- c(0, 0.8, -1) ## preference at 5, 9, 13 degC
par$beta[] <- log(600) ## D = 600 km^2 / month
par$gamma[] <- 0.25 ## a quarter of the current speed
par$logSdO[] <- log(15) ## 15 km (data-storage tags only)


## simulate --------------------------------------------------------
## sim_data() draws recapture times uniformly between release and the end
## of the study. Real cod are mostly recaptured within months, so the
## mark-recapture tags are thinned to an exponential time at liberty with a
## median of 3 months (truncated at the end of the study): a tag with
## liberty L is kept with probability exp(-lambda (L - dt)). Valid because
## in the simulation the recapture time does not depend on the track. About
## a quarter of the tags are kept, so 600 are simulated per site.
sim <- sim_data(grid = grid, fields = list(temp = temp, cur = cur), par = par,
                knots_tax = knots_tax, knots_dif = knots_dif,
                release_events = release_events,
                n_ctags = 3600, n_dtags = 60,
                trange = c(0, 24), trange_rec = c(0, 24),
                dt = 0.25)
lambda <- log(2) / 3
tg <- sim$dat$tags
liberty <- tapply(tg$t, tg$id, function(t) diff(range(t)))
is_ctag <- tapply(tg$tag_type, tg$id, function(z) z[1] == "c")
keep_prob <- ifelse(is_ctag, exp(-lambda * (liberty - 0.25)), 1)
keep <- names(liberty)[stats::runif(length(liberty)) < keep_prob]
keep_tags <- function(x) {
  y <- x[x$id %in% keep, ]
  for (a in setdiff(names(attributes(x)), c("names", "row.names", "class"))) {
    attr(y, a) <- attr(x, a)
  }
  y
}
sim$dat$tags <- keep_tags(sim$dat$tags)
sim$tags <- keep_tags(sim$tags)
table(sim$dat$tags$tag_type[!duplicated(sim$dat$tags$id)])
summary(liberty[intersect(keep, names(liberty)[is_ctag])])
plot(sim)


## save ------------------------------------------------------------
northsea <- list(sim = sim, temp = temp, cur = cur, sites = sites)
usethis::use_data(northsea, overwrite = TRUE, compress = "xz")
