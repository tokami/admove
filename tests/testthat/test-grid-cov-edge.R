## require(admove); require(testthat)


## A 4 x 3 covariate on nodes 0..3 x 0..2 with dimnames as prep_cov() stores
## them (character), and a fake grid carrying only xygrid.
make_edge_cov <- function(z = outer(0:3, 0:2, "+")) {
  array(z, dim = c(4, 3, 1), dimnames = list(0:3, 0:2, 0))
}
edge_grid <- function(x, y) list(xygrid = cbind(x = x, y = y))


test_that(".dxfield() gives zero at a node without neighbours, NA on NA nodes", {

  f <- matrix(c(1, NA, 3,
                NA, 5, NA,
                7, NA, 9), 3, 3, byrow = TRUE)
  ## row i is x: node [2, 2] has NA on both sides in x, [1, 1] has its only
  ## x-neighbour [2, 1] NA
  dx <- admove:::.dxfield(f, c(0, 2))
  expect_equal(dx[2, 2], 0)
  expect_equal(dx[1, 1], 0)
  expect_true(all(is.na(dx[is.na(f)])))

  ## interior and one-sided differences unchanged
  g <- outer(c(0, 1, 3), 1:2)
  expect_equal(admove:::.dxfield(g, c(0, 2)),
               rbind(c(1, 2), c(1.5, 3), c(2, 4)))
})


test_that("a one-node-wide strip has a finite gradient where its value is", {

  z <- outer(0:3, 0:2, "+")
  z[c(1, 3), ] <- NA   ## x node 2 (index 2) is water between land in x
  z[4, ] <- NA
  xr <- c(0, 3)
  yr <- c(0, 2)
  val <- RTMB::interpol2Dfun(z, xlim = xr, ylim = yr, R = 1)
  dx <- RTMB::interpol2Dfun(admove:::.dxfield(z, xr), xlim = xr, ylim = yr,
                            R = 1)
  expect_true(is.finite(val(1, 0.5)))
  expect_equal(dx(1, 0.5), 0)
})


test_that("grid centres a round-off outside the covariate range are snapped", {

  cov <- list(a = make_edge_cov())
  xr <- matrix(c(0, 3), 1)
  yr <- matrix(c(0, 2), 1)
  grid <- edge_grid(x = c(-3.4e-13, 1.5, 3 + 3e-13, -0.5),
                    y = c(1, 1, 2 + 1e-13, 1))

  ## unrounded, as in the likelihood: the round-off cells are NaN
  expect_equal(admove:::.cov_na_cells(cov, grid, xr, yr), c(1L, 3L, 4L))

  snapped <- admove:::.snap_grid_to_cov(grid, cov, xr, yr)
  expect_equal(snapped$xygrid[, "x"], c(0, 1.5, 3, -0.5))
  expect_equal(snapped$xygrid[, "y"], c(1, 1, 2, 1))
  ## only the cell that is really outside is left
  expect_equal(admove:::.cov_na_cells(cov, snapped, xr, yr), 4L)
})


test_that("of two edges within the tolerance, a centre snaps to the inner one", {

  cov <- list(a = make_edge_cov(), b = make_edge_cov())
  xr <- rbind(c(0, 3), c(1e-12, 3))
  yr <- rbind(c(0, 2), c(0, 2))
  snapped <- admove:::.snap_grid_to_cov(edge_grid(-1e-13, 1), cov, xr, yr)
  expect_equal(unname(snapped$xygrid[1, "x"]), 1e-12)
  expect_length(admove:::.cov_na_cells(cov, snapped, xr, yr), 0)
})
