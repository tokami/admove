# admove (development version)

## Breaking changes

* **Advection is the whole drift.** In line with the advection--diffusion
  equation, *advection* now means all directed movement (the drift): taxis,
  *transport* by flow fields (vector fields such as currents or wind) and the
  constant drift. The vector fields and their settings are named after that:
  * `prep_adv()` is `prep_flow()` (class `admove_flow`) and `plot_adv_field()`
    is `plot_flow()`; the data keep them in `dat$flow`.
  * `conf$advection` is `conf$transport`, `conf$adv_gamma` is
    `conf$transport_gamma`, `conf$n_seasons_adv` is `conf$n_seasons_transport`,
    and `conf$adv_const` / `par$adv_const` / `map$adv_const` are
    `drift_const`. The old names stop with a pointer to the new ones, as do
    data objects with `dat$adv`. The likelihood is unchanged.
  * `plot_advection()` draws the advection (taxis, transport and constant drift
    added up, or `separate = TRUE` for one panel each), `plot_transport()` the
    transport with the constant drift (what `plot_advection()` drew before),
    and `plot_taxis()` the taxis. In `plot_fit()`, `plot_compare()` and
    `plot_compare_one()`, `quantity = "transport"` replaces the former
    `"advection"`, which now means the total (not drawn by default); `cor_adv`
    became `cor_transport`, and `cor_adv` scales the total.
  * `fit$pred` stores the transport (`hFx`, `hFy`) and the constant drift
    (`hC`) apart instead of their sum (`hAx`, `hAy`).
  * The package data sets were updated.

* **Fields and their roles.** `setup_data()` takes all environmental fields in
  one named list, `fields`: scalar fields (`prep_cov()`) and vector fields
  (`prep_flow()`). What a field does is set in the configuration, by name:
  `conf$taxis` and `conf$diffusion` (scalar fields) and `conf$transport`
  (vector fields). By default every scalar field enters taxis and diffusion and
  every vector field the transport, which is the model the former `cov` / `adv`
  arguments gave (identical likelihood). A field can now be in the taxis only,
  the diffusion only, or neither; `conf$diffusion = character(0)` is a constant
  diffusion. The same data object can be fitted with different roles.
  * `setup_data(cov = , adv = , seasonal_cov = , seasonal_adv = )` are replaced
    by `fields` and `seasonal_fields` (one value, one per field, or a named
    vector); likewise in `sim_data()` and `sim_tags()`.
  * `conf$use_taxis` and `conf$use_advection` are removed and rejected:
    use `conf$taxis <- character(0)` and `conf$transport <- character(0)`.
    `conf$drift_const = TRUE` works with or without flow fields.
  * `default_par(cov_taxis = )` is removed; `kappa` is scaled by the fields of
    `conf$taxis`.
  * `par$alpha` has one column per field of `conf$taxis` and is absent without
    taxis; `par$beta` one column per field of `conf$diffusion` (one for a
    constant diffusion); `par$gamma` one per field of `conf$transport`. Build
    `par` and `map` after setting the roles; `admove()` stops with a clear
    message when they do not match.
  * `set_seasons(cov = )` is now `set_seasons(fields = )`, and
    `setup_data(knots_from = "cov")` is `knots_from = "fields"`.
  * Data objects from earlier versions (unnamed `dat$cov`) are rejected with a
    pointer to `setup_data(fields = )`. The package data sets were updated.

* `sim_data()` with only vector fields no longer adds a simulated scalar
  field: it simulates without taxis and with a constant diffusion
  (`simulate_cov = TRUE` still adds one, now with the time reference of the
  vector fields). The default advection coefficients of `default_sim_par()`
  are 1 (passive drift with the field) instead of 0, so a current passed to
  the simulator moves the tags.

## New features

* **Smooth seasons.** `conf$season_basis` sets how seasonal coefficients
  change over the cycle. `"block"` (the default, as before) uses one set per
  season and jumps at the season starts. `"linear"` interpolates linearly
  between the season mids. `"cubic"` uses cyclic cubic B-splines on the same
  centres, so it is smooth in time. The smooth bases are a tensor product of
  the covariate spline and a cyclic time spline, with the same parameters as
  the blocks (the coefficients of a season are the preference at its mid).
  They apply to the taxis and to a seasonal constant diffusion. They need
  equal seasons from `conf$n_seasons` (at least 2 for `"linear"` and 4 for
  `"cubic"`) and the KF engine. `check_conf()`, `admove()` and the CTMC
  simulator stop otherwise. The fit's `print()` shows the season basis.
* `plot_pref_season()` draws the seasonal preference (or, with
  `what = "slope"`, kappa times its slope) of a fit or simulation as a surface
  over covariate and time of year, with the covariate values at the tags on
  top. With `type = "diffusion"` it draws the diffusion; a constant seasonal
  diffusion is drawn as a curve over the year. With a smooth basis,
  `plot_pref_func()` labels the seasonal curves by their centres.
* `plot_release_pred()` gains `panel_fun`, a function called in each panel
  after the prediction is drawn (with the release and time indices), to add
  boundaries such as management areas, labels or points.
* `get_advection()` returns the advection of a fit or simulation and its
  components (taxis, transport, constant drift) on the prediction grid; with
  `"diffusion_gradient"` also the drift of the population down the gradient
  of the diffusion (−∇D), which `plot_advection()` can draw too.

* `summary()` of a data object lists the fields: kind, time slices, whether
  they repeat every period, and their roles (of `conf`, the model's
  configuration, or `default_conf()`). `summarise_data()` gains `conf`.
* `plot_compare()` keeps the objects in the order they are given when only
  some are named.

## Bug fixes

* CTMC: the generator cache now keys on the taxis slices as well as the
  diffusion slices. With taxis and diffusion on different fields, a key on the
  diffusion slices alone reused generators across taxis slices.
* `sim_data()` / `sim_tags()` take the grid, time range and time reference
  from vector fields when there are no scalar fields. A time reference
  mismatch lists a vector field once instead of once per component.

# admove 0.1.7

## Breaking changes

* `seasonal_cov` moved from the configuration to the data:
  `setup_data(seasonal_cov = TRUE)` (stored as `dat$seasonal_cov`) marks
  covariate fields that repeat every period, such as monthly climatologies.
  `check_conf()` now rejects `conf$seasonal_cov`. Previously `setup_data()`
  could not know about it, so the default knots, the removal of tags on
  missing covariate values and the starting values read every tag time beyond
  the last layer from that layer (e.g. all tags from December).

* **CTMC likelihood values change.** Two independent causes. The generator is
  now built once per covariate slice and scaled by the step, which is exact but
  re-associates the arithmetic (~3.6e-15 per entry). And with `"align"`/`"auto"`
  the lattice carries the covariate and spline slice boundaries, so no step
  spans two slices — a finer discretisation, converging to the old result as
  `min_dt` shrinks (measured 1.4e-2, 8.4e-6, 4.9e-9, 1.8e-15 at `min_dt` 0.8,
  0.4, 0.2, 0.1). Set `conf$ctmc_groups = "off"` to reproduce the old lattice.
  A `conf` saved before this setting existed defaults to `"auto"`.

* `use_release_events()` is removed. It regrouped tags at the data level, one
  pseudo-tag per release event, which pooled the per-tag likelihoods and moved
  releases to cell centres. The engine now groups internally without altering
  the data, keeping `loglik_tags` per tag. Use `set_release_events()`.

## Behaviour changes

* `default_par()` starts the observation standard deviations `logSdO` at half
  the smallest grid cell side instead of 0 (sd 1 in data units). On a domain
  of size ~1 the old start was the whole domain: nlminb overshot to an sd far
  below the cell size, where the CTMC ran out of memory (`std::bad_alloc`);
  in km or m it was far too small. Fits that estimate observation error start
  elsewhere; a fixed `logSdO` never enters the likelihood.

* `admove(lower, upper)` take one value per parameter as well as a full
  array, e.g. `upper = list(beta = log(0.5))`; a single value used to stop with
  "Length mismatch".

* **CTMC: `default_conf()` now uses `drift_scheme = "sg"`** (Scharfetter-Gummel)
  instead of `"upwind"`. Upwind kinks the likelihood where the drift changes
  sign, which stopped fits with false convergence at the optimum of
  hump-shaped preferences, and adds numerical diffusion of about |v| h / 2,
  so upwind fits on coarse grids understate D. CTMC estimates (diffusion in
  particular) and likelihood values change. Set `conf$drift_scheme =
  "upwind"` to reproduce earlier fits; a `conf` saved without the setting is
  still fitted with upwind. The shipped datasets (`skjepo`,
  `montagus_harrier`) were regenerated (2026-11-16) with `"sg"` and the new
  time grid below.

* **New time grid for both engines (likelihood values change).** Every tag
  is stepped on a grid whose cut points are its observation times and the
  slice boundaries of the time-varying fields (covariates, advection fields,
  seasons), so no step spans two slices; each segment is split into equal
  steps of at most `conf$min_dt`. The KF moves the predicted mean with a Heun
  (trapezoid) step of drift and diffusion instead of an Euler step, which
  converges at second order: on `skjepo$sim` the old default (Euler, 0.1,
  steps across the 3-month slices) was 11.6 nll units from the limit, the
  new default 0.07, at a quarter of the build time. The CTMC takes no
  sub-steps by default (its exponential is exact within a slice): same
  likelihood to ~1e-11, about 3x fewer steps. Simulated tracks use the same
  grid (Heun drift, Euler-Maruyama noise; `dt_tags` now only sets when
  positions are recorded).
* `conf$min_dt` (default `NULL`): KF 1/8 of the shortest field slice (static
  fields h^2 / (8 D0)), CTMC no sub-steps; a number fixes it (`Inf`: none).
  `setup_data()` no longer sets `dat$min_dt`; a number there still overrides
  the default. `dat$dt` (fixed equal steps) is no longer supported.
* `admove()` checks the KF step at the estimates: the Euler-Heun gap of the
  mean, accumulated between observations, relative to the predicted SD at
  each observation (`fit$kf_step`); it warns above 0.5 and suggests a smaller
  `min_dt`.
* `conf$ctmc_groups = "off"` keeps the earlier per-tag CTMC lattice.

* `setup_data()` places default spline knots at quantiles of the covariate
  values **at the tag observations** instead of the whole covariate field
  (new argument `knots_from = c("tags", "cov")`). Each tag counts equally,
  however many observations it has. Field knots often lie in parts of the
  covariate range no tag visits (e.g. the cold half of the SST range in the
  Indian Ocean), where the preference function is not informed by the data.
  Use `knots_from = "cov"` to reproduce the knots of earlier analyses. Without
  tags, and in `sim_data()`/`sim_tags()`, knots still come from the field.
  The new `cov_at_tags()` returns the covariate values at the tag
  observations, and `summarise_data()` reports where the knots came from.

* `units_space(x) <- `, `crs(x) <- ` and `crs_scale(x) <- ` now **error** on
  objects that carry coordinates (`admove_grid`, `admove_cov`, `admove_tags`,
  `admove_data`). They used to overwrite a single field of the spatial
  reference, leaving the other two fields *and the coordinates themselves*
  stale, e.g. `units_space(grid) <- "km"` relabelled a metre grid as km while
  `crs_scale` stayed 1, and nothing downstream noticed. The error names the
  function that moves everything together: `scale_sref()`, `add_sref()` or
  `transform_sref()`.

  On a bare `admove_sref`, which has no coordinates, the same replacement
  functions now recompute the dependent fields instead of desynchronising:
  `units_space(sp) <- "km"` on a metre CRS sets `crs_scale` to 0.001.

* `create_sref()` no longer overrides an explicitly supplied `crs_scale`. Its
  default is now `NULL`, meaning "derive from the CRS unit and `units`";
  `units` and `crs_scale` are two views of the same thing, so supplying either
  one is enough and the other follows. Supplying both keeps both, with a
  warning when they disagree. Previously `create_sref(32631, units = "m",
  crs_scale = 0.001)` silently returned `crs_scale = 1`, which also discarded
  the value `add_sref()` and `transform_sref()` had just derived.

  Supplying a `crs_scale` without `units` now labels the units with the
  composite form `"metre_x_1e-06"` that `.in_m()` already understood, rather
  than taking the CRS's own unit.

* `create_grid()` without `x`: `xrange`, `yrange` and `cellsize` are now always
  given in the stored units declared by `units` (or `crs_scale`), and the form
  of `crs` no longer matters. Previously an `sf::crs` object made the grid be
  built in the CRS unit and then rescaled, so `create_grid(xrange = c(-400,
  4700), cellsize = 500, crs = sf::st_crs(aeqd_m), units = "km")` gave a grid
  spanning -0.4 to 5.1 km (1000 times too small, with no land in view), while
  the same CRS as a PROJ string gave the intended -400 to 5100 km. Scripts that
  passed metre ranges with `units = "km"` and an `sf::crs` must now pass km
  ranges, as in the updated spatial-grids vignette.

* `create_grid()` with `x`: an explicit `xrange` / `yrange` now takes precedence
  over the extent of `x` for tags, `sf` and raster inputs too, as it already
  did for grids, covariates and data objects. Tags used to override the
  supplied range with their bounding box. With tags, a message reports how many
  tag positions fall outside the supplied range.

* **New convergence check: AD gradient against finite differences**
  (`admove(fd_check = TRUE)`, `fit$fd_gradient`, check `smooth` in
  `summary()`). It catches jagged objectives that pass every other check
  (e.g. a KF mean recursion through a strongly sheared current), at the cost
  of two objective evaluations per estimated parameter. Fits saved before it
  existed, or run with `fd_check = FALSE`, are "partially checked".

* `ctmc_nmax` caps the uniformization terms per step, and a CTMC step is now
  a whole segment between observations and slice boundaries, so a cap chosen
  for the former fixed steps can bind; the documentation says so.

## New features

* **KF release groups** (`conf$kf_groups = "auto"`, default): tags released
  together (same position and time, or one event of `set_release_events()`)
  that are never updated, i.e. mark-recapture tags by default, share one
  forecast path in the Kalman filter, as they already did in the CTMC. On a North
  Sea simulation (600 tags in 6 batches) the model is built 15 times faster
  and each likelihood evaluation is 20 times faster. The path is cut at the
  union of the members' times, so the likelihood can differ from one pass per
  tag (`"off"`) by the time-step error.

* New data set `northsea`: 1009 mark-recapture and 60 data-storage tags
  simulated for a cod-like demersal fish on real monthly bottom temperature
  and depth-mean currents of the North Sea (Copernicus Marine, 40 km, Jan
  2023 - Jan 2025), with known true preference, diffusion and current
  entrainment. Example 1 of the admove manuscript; made by
  `data-raw/make_northsea.R`.

* Experimental effort and detection module (capture and detection effort,
  mortality, tag loss and reporting). It is not exported or documented yet
  and is switched off unless `options(admove.experimental = TRUE)` is set.

* `tag_occupancy()` and `plot_tag_occupancy()`: the distribution of a tag
  over the grid at every time between its release and the end of its record
  given all its data (forward-backward smoothing), the expected time it spent
  in each cell and its expected path. CTMC fits only.

* `conf$drift_scheme = "sg"`: Scharfetter-Gummel (exponential fitting) drift
  for the CTMC. Drift (taxis and advection) and diffusion of each link go into
  one rate, D/h^2 B(-Pe) with B(x) = x / (exp(x) - 1): always non-negative and
  smooth in the drift, equal to the central difference at small grid-Peclet
  numbers and to upwind at large ones. It removes the upwind kink where the
  drift changes sign (false convergence at the turning point of a preference
  curve) without the negative rates of `"central"` on coarse grids. Its
  numerical diffusion is second order in the grid-Peclet number (jump variance
  2D (Pe/2) coth(Pe/2) ~ 2D (1 + Pe^2/12)) instead of upwind's first order,
  so diffusion estimates differ from upwind fits.
  It is the default (see Behaviour changes). The rate against a strong drift
  is now computed without cancellation; the first version returned rounding
  noise for grid-Peclet numbers above ~30, which made the likelihood jagged
  and too high (too-low nll) for tags moving against such a drift.

* `aggregate_cov()` averages covariate fields over blocks of cells
  (`cellsize` or `factor`) and consecutive time slices (`time_factor`),
  ignoring missing cells (`min_frac` sets how many a block needs). Covariates
  much finer than a tag's step make the Kalman filter likelihood jagged in the
  taxis parameters; averaging them to about the step length smooths it.

* The CTMC engine now caches the generator and groups tags into **release
  events**. Tags that are never updated (mark-recapture, by default) are a pure
  forecast from their release cell, so tags released together share one forward
  pass instead of repeating an identical one each. On 300 Indian Ocean
  yellowfin tags this halves the integration steps (2826 to 1415), takes tape
  building from 30.1 s to 20.3 s and tape memory from 0.64 GB to 0.42 GB.
  Archival and mark-resight tags are updated at each observation and diverge
  immediately, so they keep the per-tag pass; the split is per tag, and a model
  may mix both.

* `set_release_events()` configures that grouping. It is optional: the default
  `conf$ctmc_groups = "auto"` already groups exactly, on the release cell and
  release time. Use it to widen the grouping with `t_tol`/`dist_tol`, or to
  restrict `tag_types`. Non-zero tolerances are an approximation and warn,
  naming the number of merges and the largest displacement applied.

* `conf$ctmc_groups` selects the CTMC time lattice and grouping: `"auto"`
  (default), `"align"` (aligned lattice, one pass per tag, for isolating a
  discrepancy) and `"off"` (the previous per-tag lattice).

* `fill_cov()` fills missing covariate cells (land, cloud or ice holes) ring
  by ring from the neighbouring data, with Gaussian weights. By default only
  the first ring is filled -- the cells touching data, e.g. the coastline --
  which keeps coastal grid cells that `setup_data()` would otherwise drop
  (important for the CTMC) and makes the covariate finite at the coast for
  the Kalman filter, without inventing values deep inside land.
  `n_rings = Inf` fills everything reachable. The filled cells are marked in
  `attr(x, "filled")`. `setup_data(fill_na = )` applies it to all covariates
  (default `0`, no filling); `fill_na = "grid"` fills as many rings as it
  takes to keep every grid cell, which matters when grid cells are larger than
  covariate cells (e.g. 500 km grid on 110 km temperature in IOTC needs two).
  When tag entries are dropped because their grid cell was removed for a
  missing covariate, `setup_data()` now says so and points to `fill_na`.


* `print()` method for `admove_sref`, and `summary()` of an `admove_grid` now
  shows the full spatial reference. Both make explicit that the CRS unit and
  the stored-coordinate unit are allowed to differ:

  ```
  crs:           Azimuthal Equidistant [custom]
  datum:         World Geodetic System 1984
  crs units:     metre
  stored units:  km
  crs scale:     1 metre = 0.001 km
  ```

  `crs()` continues to return the CRS of the *unscaled* coordinates and
  deliberately does not reflect `units_space()`, stored coordinates are CRS
  coordinates times `crs_scale`, and everything that hands a coordinate to sf
  divides by `crs_scale` first. See `?crs`.

## Bug fixes

* Bounds given to `admove(lower, upper)` were misaligned with the estimated
  parameters whenever the map shares elements (`logSdO` x and y, a shared
  `gamma`): every shared element contributed its own bound, `nlminb()`
  recycled the too-long vector, and the bounds of all later parameters fell
  on the wrong ones. There is now one bound per estimated parameter (the
  tightest of the shared elements), and the `bounds` convergence check, which
  was "not checked" with any such map, works.

* `default_par()` started the diffusion at D ~ 1e-32 (beta ~ -74) when most
  displacements are zero (tags recaptured at the release position, positions
  on a lattice): the median of d^2 / dt is then 0 or round-off, and the fit
  stopped with "NA/NaN gradient evaluation". It now falls back to the
  pure-diffusion estimate sum(d^2) / (4 sum(dt)), and to h^2 / (4 dt) when no
  tag moved. The KF default time step, derived from the same start, follows.

* `prep_cov(verbose = FALSE)` still printed "Consider providing time 'units'"
  when the time reference had no units: `verbose` is now passed on.

* `sim_data()` simulated the tags without drift when `setup_data()` dropped
  grid cells (a covariate missing on part of the grid): `sim_tags()` rebuilt
  the data object without the advection field, while `conf$use_advection`
  and `par$gamma` stayed as given, so the true model had no currents. The
  tags are now simulated on the grid `setup_data()` returns, and a rebuilt
  data object keeps the advection fields.

* `plot_compare(quantity = "par")` placed the estimates of the second and
  later objects at the wrong parameters when parameters are coupled (e.g.
  gamma in x and y): every parameter after the coupled one was shifted by one
  and the last was dropped. Objects are now matched to the first by name.
  Parameter labels are no longer dropped when they come close.

* `default_map()` estimated `alpha` with `conf$use_taxis = FALSE`, where it
  does not enter the likelihood: a singular Hessian, NaN standard errors and
  three degrees of freedom too many in `AIC()` against a model with taxis.
  `alpha` is now fixed without taxis.

* `create_grid(x, select = <indices>)` brought back every cell that is
  missing in `x` (land in a grid or covariate) and kept only the selected
  ones out. Cells missing in `x` now stay missing. The indices are positions
  in the full rectangle of cells, as documented now.

* `setup_data(knots_tax = c(...))` with one covariate read a plain vector as
  one knot for each of several covariates (a single `alpha`). A vector is now
  the covariate's column of knots.

* CTMC (and `sim_tags()`, `calc_mstar()`, CTMC tag predictions): the up/down
  links used the x cell size and the left/right links the y cell size. Wrong
  rates on grids with non-square cells; square grids, which `create_grid()`
  builds, are unchanged.

* `check_tags()` never dropped rows with `use = 0`: it tested the whole
  column with `isFALSE()`. They are now removed. It no longer writes the
  `update` column (never read; updating is set by `conf$do_update`), and
  rejects acoustic tags (`tag_type = "a"`) with a clear error, as the
  per-type settings have three entries.

* `prep_cov()` stored the cell centres of `data.frame`, `Raster*` and
  `SpatRaster` inputs rounded to two decimals. The likelihood interpolates on
  these centres, so fine fields were shifted and unevenly spaced (1/12 degree
  cells at steps of 0.08 and 0.09). The same rounding in `sim_cov()` moved the
  start of time slices, e.g. to 0.33 instead of 1/3. Both now keep full
  precision.

* `prep_cov()` failed on a `data.frame` with a single covariate column: the
  column name was read as the time of one slice. It now returns a one-element
  named `admove_cov_list`, as with several columns.

* `conf$adv_const = TRUE` was silently ignored by `admove()` without an
  advection field: the drift is only estimated with `conf$use_advection = TRUE`,
  which `default_conf()` sets to `FALSE` when the data have no field, and only
  `check_conf()` (not called by `admove()`) caught the conflict. `adv_const`
  now switches advection on when the data have no field. With a field,
  `use_advection = FALSE` is kept and the conflict is an error in `admove()`,
  `default_par()`, `default_map()` and `check_conf()` alike.


# admove 0.1.5

## New features

* Tags may now carry an **ambiguous final position**: a set of candidate
  locations, exactly one of which is the true one, with known probabilities.
  The usual case is a mark-recapture tag whose recapturing vessel is known but
  whose individual set is not, so that any of that vessel's fishing sets could
  be the recapture location, weighted by effort. Two optional columns express
  this — `event` (rows sharing an event are mutually exclusive alternatives)
  and `prob` (their probabilities, which must sum to 1 within an event).
  Candidates may differ in time as well as position.

  The likelihood contribution becomes the finite mixture
  `log sum_k prob_k * f(x_k, t_k | release)`, which is **exact in both
  engines**: because only the final observation may be ambiguous, no Kalman or
  CTMC update has to be propagated through the mixture, so there is no
  Gaussian-mixture posterior to approximate. The sum is accumulated with
  `RTMB::logspace_add()` so that a distant candidate cannot underflow the
  objective or its gradient.

  Omitting the columns means "no ambiguity" and reproduces the previous
  behaviour exactly.

* `prep_tags()` / `prep_ctags()` gain a `candidates` argument and accept `names`
  as a list, for reading the repeated-column layout that recapture-uncertainty
  tables come in (`date1`, `lat1`, `lon1`, `per1`, `date2`, ...):

  ```r
  prep_ctags(unc,
             names = c(id = "fish_id", t0 = "release_date",
                       x0 = "release_lon", y0 = "release_lat",
                       t1 = "date", x1 = "lon", y1 = "lat", p1 = "per"),
             candidates = 1:9, date_origin = "1899-12-30")
  ```

* New `add_candidates()` attaches candidate positions that arrive as a separate
  long table (one row per fishing set, keyed by tag) to tags that already have a
  single recapture.

* `sim_tags()` and `sim_data()` gain `n_candidates` and `candidate_sd` for
  simulating ambiguous recaptures.

* `summarise_tags()` reports how many tags have an ambiguous final position and
  the average number of candidates.

* `plot_tags()` draws the alternative recapture positions as a fan from the
  release, shaded and weighted by probability.

## Bug fixes

* `plot_tags()` indexed the start positions of the release→recovery segments
  without the mark-recapture subset, which drew the wrong segments whenever a
  panel mixed tag types (masked by the `by_tag_type = TRUE` default).

* `build_time()` could leave a zero-length time step in the integration grid
  when two observations shared a time.

* `plot_tag_dist()` failed with an opaque `invalid value specified for graphical
  parameter "mfrow"` when `fit$tag_dist` was an empty list rather than `NULL` —
  which is what `add_tag_dist()` leaves behind when it skips every tag it was
  given (for example when a tag is recaptured within the first time step). It
  now says so and suggests a finer `dt`. Selecting no tags via `select` /
  `n_tags` is reported too.

## Behaviour changes

* `conf$obs_var_type = 1` ("all but the last observation") and the duplicated-id
  warning for mark-recapture tags now count observation **events** rather than
  rows, so candidate positions of one ambiguous observation are treated as the
  single observation they represent.

* Starting values derived from tag displacements (`logKappa`, diffusion) skip
  the alternatives within an event, which would otherwise contribute
  zero-length time steps and displacements between candidates.


# admove 0.1.3

## New features

* The habitat preference functions (taxis, diffusion) are now built as **natural
  cubic splines** by default (`conf$smooth_method = "natural"`), replacing the
  previous global interpolating polynomial. The spline has local support, is
  twice continuously differentiable, and extrapolates linearly beyond the outer
  knots — far more robust in the covariate tails than the polynomial. The
  parameters are still the function values at the knots, so parameterisation and
  interpretation are unchanged. Set `conf$smooth_method = "poly"` to recover the
  legacy polynomial behaviour.

* `add_predictions()` gains `grid` and `time` arguments, allowing a fitted
  model to be predicted onto a new spatial grid or set of times without
  refitting. The supplied grid/time is validated (matching spatial reference,
  pruned to the fitted covariate coverage) and stored in the returned object.

* `admove()` gains a `do_tag_dist` argument. When `TRUE`, predicted location
  distributions are precomputed for all tags via `add_tag_dist()` and stored
  in `fit$tag_dist` for use by `plot_tag_dist()`.

* `summary()` now reports the model's seasonality configuration (seasonal
  period, number of seasons, and seasonal covariate/spline settings).

## Improvements and fixes

* Improved multi-panel layout of `plot_tag_dist()`, with a new `asp` argument
  controlling the target panel aspect ratio.

* Plotting fixes.

* R CMD check fixes.


# admove 0.1.2

Initial release.

## Key features

* Fits advection–diffusion movement models to tagging data using
  [RTMB](https://github.com/kaskr/RTMB)-based automatic differentiation;
  no compiled C++ code is required.

* Supports three tag types: archival/data-logging tags (`prep_dtags()`),
  mark–recapture tags (`prep_ctags()`), and mark–resight tags (`prep_stags()`).
  Multiple tag types can be fitted jointly.

* Two estimation engines selectable via `conf$engine`:
  - **Kalman filter** (engine 1): continuous space, discrete time.
  - **Continuous-time Markov chain** (engine 2): discrete space, continuous
    time, using matrix exponentiation of the transition-rate matrix.

* Habitat preference functions for taxis (directed movement), diffusion
  (random movement intensity), and advection are represented by flexible
  polynomial splines fitted to covariate fields.

* `setup_data()` assembles covariate grids, tag observations, and prediction
  grids into a single data list for model fitting.

* `default_conf()`, `default_par()`, and `default_map()` provide sensible
  starting configurations; all can be modified before calling `admove()`.

* Post-processing helpers `add_sdreport()`, `add_report()`, and
  `add_predictions()` attach uncertainty estimates, RTMB-reported quantities,
  and grid-level predictions to the fitted object.

* Simulation framework (`sim_data()`, `sim_tags()`, `sim_cov()`) for
  generating synthetic datasets under specified movement parameters.

* Spatial and temporal reference system attached to all major objects via
  `sref` / `tref` attributes and corresponding S3 generics.

* Visualisation: `plot_fit()`, `plot_compare()`, `plot_pref_func()`,
  `plot_pref_grid()`, `plot_taxis()`, `plot_diffusion()`, `plot_tags()`,
  `plot_taxis()`, `plot_cov()`, and `plot_land()`.

* Introductory vignette and full function documentation.
