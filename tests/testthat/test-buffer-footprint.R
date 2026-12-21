# kernel_scale.raster(match_buffer = TRUE) smooths over the cells that
# kernel_prep() extracts around a point: every cell of a grid centered on the
# point that shares area with the sf::st_buffer() polygon of radius max_D
# (.surface_kernel_weight_matrix()). The grid engine of kernel_prep() finds
# these cells without exactextractr. These tests pin the footprint to
# exactextractr::exact_extract() on the same polygon.

# The grid of .surface_kernel_weight_matrix(): square cells of side `res`,
# one of them centered on the origin, wide enough to hold the buffer.
footprint_template <- function(res, radius, crs) {
  offsets <- seq.int(-ceiling(radius / res), ceiling(radius / res)) * res
  half <- res / 2
  terra::rast(nrows = length(offsets), ncols = length(offsets),
              xmin = min(offsets) - half, xmax = max(offsets) + half,
              ymin = min(offsets) - half, ymax = max(offsets) + half,
              crs = crs)
}

# The buffer center, with the CRS of the template (none for "").
footprint_center <- function(crs) {
  sf::st_sf(geometry = sf::st_sfc(sf::st_point(c(0, 0)),
    crs = if (nzchar(crs)) sf::st_crs(crs) else sf::NA_crs_))
}

# The cells exact_extract() returns for the buffer polygon.
footprint_extracted <- function(template, radius) {
  terra::values(template) <- 0
  polygon <- sf::st_buffer(footprint_center(terra::crs(template)), dist = radius)
  as.integer(exactextractr::exact_extract(template, polygon,
    include_cell = TRUE, progress = FALSE)[[1L]]$cell)
}

# The footprint from the grid engine, or NULL where exact_extract() decides.
footprint_engine <- function(res, radius, crs = "EPSG:32617") {
  template <- footprint_template(res, radius, crs)
  multiScaleR:::.surface_buffer_engine_cells(template, footprint_center(crs),
                                             radius)
}

expect_footprint <- function(res, radius, crs) {
  template <- footprint_template(res, radius, crs)
  expect_identical(
    multiScaleR:::.surface_buffer_cells(template, radius),
    footprint_extracted(template, radius),
    info = sprintf("CRS '%s', cell size %.17g, radius %.17g", crs, res, radius)
  )
}

test_that("the match_buffer footprint holds the exact_extract() cells", {
  skip_if_not_installed("exactextractr")
  # One footprint from the engine and one at a half-multiple of a cell size
  # that is not exact in binary, where exact_extract() decides.
  expect_footprint(20, 7.4 * 20, crs = "EPSG:32617")
  expect_footprint(0.1, 1.5 * 0.1, crs = "")
  skip_on_cran()
  # Radii in cells: exact multiples and half-multiples of the cell size, a
  # radius just off a half-multiple, and others. The cell sizes include
  # some that are not exact in binary (0.1, 1/3, 30.48), where rounding
  # decides which of the cells touching a half-multiple radius is returned.
  in_cells <- c(0.3, 0.5, 1, 1.5, 2, 2.5, 3.7, 7.5, 12, 12.5,
                12.5 * (1 + 1e-12), 20.3)
  for (res in c(1, 20, 30, 0.1, 1 / 3, 30.48)) {
    for (k in in_cells) expect_footprint(res, k * res, crs = "")
  }
  # A projected CRS changes neither the engine nor exact_extract().
  for (res in c(20, 30.48)) {
    for (k in c(2.5, 12, 12.5, 20.3)) {
      expect_footprint(res, k * res, crs = "EPSG:32617")
    }
  }
})

test_that("exact_extract() decides only footprints with touching cells", {
  # The help-page examples (max_D = 1700 and 1200 m on 20 m cells, 250 m on
  # 10 m cells) and other radii away from half-multiples use the engine.
  for (case in list(c(20, 1700), c(20, 1200), c(10, 250), c(30, 1000),
                    c(30.48, 500))) {
    expect_type(footprint_engine(case[1], case[2]), "integer")
  }
  expect_type(footprint_engine(20, 1700, crs = ""), "integer")
  # At a half-multiple, the polygon's four outermost vertices touch cells.
  # With a cell size and radius exact in binary, GEOS puts them exactly on
  # the cell sides and both paths drop those cells, so the engine decides;
  # otherwise rounding decides, and so does exact_extract().
  expect_type(footprint_engine(20, 250), "integer")
  expect_null(footprint_engine(0.1, 0.15))
  expect_null(footprint_engine(30.48, 2.5 * 30.48))
  # options(multiScaleR.fast_bins = FALSE) forces exact_extract().
  old <- options(multiScaleR.fast_bins = FALSE)
  on.exit(options(old), add = TRUE)
  expect_null(footprint_engine(20, 1700))
})

# The margin of the engine, from a few cells per row, and the smallest
# |separation| over every cell of the template, by brute force: the largest
# gap between a cell and the 120-sided polygon along the x and y axes and
# the polygon's edge normals. When the template and radius are exact in
# binary (on a grid of 2^-20), cells on or beyond x = +-radius or
# y = +-radius cannot tie, and the engine leaves them out.
footprint_margins <- function(res, radius) {
  template <- footprint_template(res, radius, "")
  e <- as.vector(terra::ext(template))
  cell <- terra::res(template)
  grid <- c(e[["xmin"]], e[["ymax"]], cell, terra::nrow(template),
            terra::ncol(template))
  xy <- expand.grid(
    x = e[["xmin"]] + (seq_len(terra::ncol(template)) - 0.5) * cell[1],
    y = e[["ymax"]] - (seq_len(terra::nrow(template)) - 0.5) * cell[2])
  beyond_x <- abs(xy$x) - cell[1] / 2 - radius
  beyond_y <- abs(xy$y) - cell[2] / 2 - radius
  gap <- pmax(beyond_x, beyond_y)
  for (angle in (0:119 + 0.5) * 2 * pi / 120) {
    gap <- pmax(gap, xy$x * cos(angle) + xy$y * sin(angle) -
      (cell[1] * abs(cos(angle)) + cell[2] * abs(sin(angle))) / 2 -
      radius * cos(pi / 120))
  }
  values <- c(e, cell, radius)
  exact <- all(values * 2^20 == round(values * 2^20))
  keep <- !exact | (beyond_x < 0 & beyond_y < 0)
  c(engine = multiScaleR:::msr_fast_bins_margin_cpp(0, 0, grid, radius),
    brute = min(abs(gap[keep])))
}

test_that("the margin is the closest any cell comes to touching the buffer", {
  # At a half-multiple of the cell size, the outermost vertices touch cells.
  # With 30.48 m cells rounding decides those cells, so the margin is zero.
  # With 20 m cells GEOS puts the vertices exactly on the cell sides, so
  # those cells cannot tie and the margin comes from other cells.
  expect_lt(footprint_margins(30.48, 2.5 * 30.48)[["engine"]], 1e-9)
  expect_gt(footprint_margins(20, 250)[["engine"]], 1)
  for (radius in c(250, 255, 37.3, 413.77, 1200)) {
    m <- footprint_margins(20, radius)
    expect_equal(m[["engine"]], m[["brute"]], tolerance = 1e-9, info = radius)
    # At 255 m the closest cell is about 1 cm from touching, far above the
    # 1e-11 m that counts as a tie here.
    if (radius == 255) expect_gt(m[["engine"]], 0.01)
  }
})

test_that("matched kernel weights and maps equal those from exact_extract()", {
  skip_if_not_installed("exactextractr")
  set.seed(31)
  r <- terra::rast(nrows = 30, ncols = 32, xmin = 0, xmax = 640, ymin = 0,
                   ymax = 600, crs = "EPSG:32617")
  values <- rnorm(terra::ncell(r))
  values[c(5, 200, 431)] <- NA
  terra::values(r) <- values
  forced <- function(expr) {
    old <- options(multiScaleR.fast_bins = FALSE)
    on.exit(options(old))
    expr
  }
  # 173 m is not a half-multiple of the 20 m cells. 150 m is, but 20 m and
  # 150 m are exact in binary, so the cells that touch the polygon are dropped
  # without rounding. The engine finds both footprints.
  expect_type(footprint_engine(20, 173), "integer")
  expect_type(footprint_engine(20, 150), "integer")
  for (radius in c(173, 150)) {
    for (kernel in c("gaussian", "exp")) {
      info <- paste(kernel, radius)
      expect_identical(
        multiScaleR:::.surface_kernel_weight_matrix(r, 40, NULL, kernel, 0.975,
                                                    buffer_radius = radius),
        forced(multiScaleR:::.surface_kernel_weight_matrix(
          r, 40, NULL, kernel, 0.975, buffer_radius = radius)),
        info = info
      )
      expect_identical(
        terra::values(multiScaleR:::.msr_kernel_raster_one(
          r, 40, NULL, kernel, 0.975, fft = TRUE, na.rm = TRUE,
          buffer_radius = radius)),
        terra::values(forced(multiScaleR:::.msr_kernel_raster_one(
          r, 40, NULL, kernel, 0.975, fft = TRUE, na.rm = TRUE,
          buffer_radius = radius))),
        info = info
      )
    }
  }
})
