# Extracted from test-sref.R:130

# prequel ----------------------------------------------------------------------
crs_aeqd_m <- paste("+proj=aeqd +lat_0=40 +lon_0=-6 +x_0=0 +y_0=0",
                    "+datum=WGS84 +units=m +no_defs")
crs_aeqd_km <- sub("units=m ", "units=km ", crs_aeqd_m)

# test -------------------------------------------------------------------------
skip_if_not_installed("sf")
sp <- create_sref(crs = 32631)
units_space(sp) <- "km"
expect_equal(crs_scale(sp), 0.001)
crs(sp) <- 3035
expect_equal(units_space(sp), "km")
expect_equal(crs_scale(sp), 0.001)
crs(sp) <- 4326
expect_equal(units_space(sp), "degree")
expect_equal(crs_scale(sp), 1)
sp <- create_sref(crs = 32631)
crs_scale(sp) <- 0.001
expect_equal(units_space(sp), "km")
sp <- create_sref()
crs(sp) <- 32631
expect_equal(crs(sp), sf::st_crs(32631)$wkt)
