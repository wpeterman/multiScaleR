# Lean preparation (bin = TRUE, store_cell_data = FALSE, kernel means only)
# bins each point's cells as they are read (R/kernel_bins_fast.R). These tests
# pin that engine to the cell-level path, which extracts every buffer with
# exactextractr and builds the bins from the stored cells.

# Three aligned maps that differ in missing cells, with a continuous layer, a
# zero-heavy binary layer (stored as a sparse matrix by the cell-level path),
# and a categorical layer. Cells are 30 x 36 m, and max_D = 100 m is not a
# multiple of either side.
fkb_maps <- function() {
  set.seed(42)
  r <- terra::rast(nrows = 40, ncols = 50, xmin = 1000, xmax = 2500,
                   ymin = 5000, ymax = 6440, crs = "EPSG:32617")
  base <- c(terra::setValues(r, runif(terra::ncell(r))),
            terra::setValues(r, as.numeric(runif(terra::ncell(r)) < 0.08)),
            terra::setValues(r, sample(1:4, terra::ncell(r), replace = TRUE)))
  names(base) <- c("cont", "rare", "cat")
  maps <- list(y1 = base, y2 = base, y3 = base)
  for (k in 2:3) {
    v <- terra::values(base)
    v[sample(nrow(v), 120), ] <- NA            # whole cells missing
    v[sample(nrow(v), 60), sample(1:3, 1)] <- NA  # one layer missing
    maps[[k]] <- terra::setValues(base, v)
  }
  maps
}

# Points anywhere within their cells, near and beyond the raster edge, at a
# cell center, and at a cell corner.
fkb_points <- function(n = 30) {
  set.seed(7)
  xy <- cbind(runif(n, 1010, 2490), runif(n, 5010, 6430))
  xy[1:5, ] <- rbind(c(1015, 6430),      # near a corner of the raster
                     c(2510, 5700),      # 10 m beyond the east edge
                     c(1765, 5738),      # a cell center
                     c(1750, 5720),      # a cell corner
                     c(1003.7, 5004.1))  # near another corner
  pts <- sf::st_as_sf(data.frame(x = xy[, 1], y = xy[, 2]),
                      coords = c("x", "y"), crs = "EPSG:32617")
  rownames(pts) <- sprintf("p%02d", seq_len(n))
  pts
}

fkb_grid <- function(r) {
  e <- as.vector(terra::ext(r))
  c(e[["xmin"]], e[["ymax"]], terra::res(r), terra::nrow(r), terra::ncol(r))
}

# The extraction path (exactextractr on sf::st_buffer() polygons), which both
# preparation modes must reproduce. Since the full preparation also reads its
# cells with the fast engine, references are built with the engine turned off.
fkb_extracted <- function(expr) {
  old <- options(multiScaleR.fast_bins = FALSE)
  on.exit(options(old))
  expr
}

# The two engines read the same cells and give the same distances, values,
# and bins. Starting covariates are sums of exp() and pow() terms, and on
# some platforms (Linux on R-hub) they differ from the extraction path in
# the last bits, so whole objects are compared to near machine precision.
fkb_expect_same <- function(object, expected, ...) {
  expect_equal(object, expected, tolerance = 1e-12, ...)
}

# Lean and cell-level objects agree: identical counts and structure, sums and
# representative distances to rounding error, the same starting covariates.
expect_same_bins <- function(lean, full) {
  expect_false(lean$cell_data_stored)
  expect_null(lean$d_list)
  expect_null(lean$raw_cov)
  expect_identical(names(lean), names(full))
  bl <- lean$binned
  bf <- full$binned
  expect_identical(names(bl), names(bf))
  expect_identical(bl$csum, bf$csum)
  expect_equal(bl$vsum, bf$vsum, tolerance = 1e-12)
  expect_equal(bl$bin_rep, bf$bin_rep, tolerance = 1e-12)
  expect_identical(bl[c("covariates", "sources", "nbins", "n_points", "point_ids")],
                   bf[c("covariates", "sources", "nbins", "n_points", "point_ids")])
  expect_equal(lean$kernel_dat, full$kernel_dat, tolerance = 1e-10)
  expect_equal(lean$scl_params, full$scl_params, tolerance = 1e-10)
  keep <- setdiff(names(full), c("kernel_dat", "d_list", "raw_cov", "binned",
                                 "cell_data_stored", "scl_params"))
  expect_identical(lean[keep], full[keep])
}

test_that("buffer cells match exact_extract() on the sf::st_buffer() polygon", {
  skip_if_not_installed("exactextractr")
  r <- fkb_maps()$y1[["cont"]]
  pts <- fkb_points()
  xy <- sf::st_coordinates(pts)
  # On CRAN: the edge, center, and corner points at a small and a large radius.
  for (max_D in cran_values(c(100, 47, 260), c(47, 260))) {
    for (i in cran_values(seq_len(12), 1:5)) {
      extracted <- exactextractr::exact_extract(
        r, sf::st_buffer(pts[i, ], max_D), include_cell = TRUE,
        progress = FALSE
      )[[1]]
      expect_identical(
        multiScaleR:::msr_fast_bins_cells_cpp(xy[i, 1], xy[i, 2], fkb_grid(r), max_D),
        as.integer(extracted$cell),
        info = sprintf("point %d, max_D %g", i, max_D)
      )
    }
  }
})

test_that("lean kernel_prep() reproduces the cell-level bins and covariates", {
  rs <- fkb_maps()$y2
  pts <- fkb_points()
  for (nbins in c(256L, 7L)) {
    full <- fkb_extracted(kernel_prep(pts, rs, max_D = 100, nbins = nbins,
                                      verbose = FALSE))
    lean <- kernel_prep(pts, rs, max_D = 100, nbins = nbins,
                        store_cell_data = FALSE, verbose = FALSE)
    expect_same_bins(lean, full)
  }
  # A SpatVector input takes the same path. terra does not keep the sf row
  # names, so the point IDs become 1, 2, ...
  lean_v <- kernel_prep(terra::vect(pts), rs, max_D = 100, nbins = 7L,
                        store_cell_data = FALSE, verbose = FALSE)
  same <- setdiff(names(lean$binned), "point_ids")
  expect_identical(lean_v$binned[same], lean$binned[same])
})

test_that("lean preparation accepts rasters and points without a CRS", {
  rs <- fkb_maps()$y1
  terra::crs(rs) <- ""
  pts <- sf::st_set_crs(fkb_points(), NA)
  expect_true(multiScaleR:::.msr_fast_bins_ok(
    pts, list(rs), multiScaleR:::.msr_validate_scale_vars(NULL, rs, "gaussian"),
    TRUE, FALSE
  ))
  full <- fkb_extracted(kernel_prep(pts, rs, max_D = 100, verbose = FALSE))
  lean <- expect_silent(kernel_prep(pts, rs, max_D = 100,
                                    store_cell_data = FALSE, verbose = FALSE))
  expect_same_bins(lean, full)
})

test_that("lean preparation reproduces every kernel and per-covariate scales", {
  rs <- fkb_maps()$y3
  pts <- fkb_points()
  cases <- list(
    list(kernel = "exp", sigma = c(30, 60, 90), shape = NULL),
    list(kernel = "expow", sigma = c(40, 40, 80), shape = c(1.5, 1.5, 3)),
    list(kernel = "fixed", sigma = NULL, shape = NULL)
  )
  # On CRAN: the kernel with a shape and a scale per covariate.
  for (cs in cran_values(cases, cases[2])) {
    full <- fkb_extracted(kernel_prep(pts, rs, max_D = 100, kernel = cs$kernel,
                                      sigma = cs$sigma, shape = cs$shape,
                                      verbose = FALSE))
    lean <- kernel_prep(pts, rs, max_D = 100, kernel = cs$kernel,
                        sigma = cs$sigma, shape = cs$shape,
                        store_cell_data = FALSE, verbose = FALSE)
    expect_same_bins(lean, full)
  }
})

test_that("lean kernel_prep_by_group() reproduces the cell-level bins", {
  maps <- fkb_maps()
  pts <- fkb_points()
  group <- rep(names(maps), length.out = nrow(pts))  # interleaved groups
  full <- fkb_extracted(kernel_prep_by_group(pts, maps, group = group,
                                             max_D = 100, verbose = FALSE))
  lean <- kernel_prep_by_group(pts, maps, group = group, max_D = 100,
                               store_cell_data = FALSE, verbose = FALSE)
  expect_same_bins(lean, full)
  expect_identical(lean$raster_group, full$raster_group)
  # The same progress messages as the cell-level path, one per map in order.
  msgs <- testthat::capture_messages(
    kernel_prep_by_group(pts, maps, group = group, max_D = 100,
                         store_cell_data = FALSE, verbose = TRUE)
  )
  expect_identical(msgs, sprintf("Extracting raster group: %s\n", names(maps)))
})

test_that("lean preparation reads file-backed rasters and their missing-value code", {
  rs <- fkb_maps()$y2[["cat"]]
  rs[is.na(rs)] <- 255
  f <- tempfile(fileext = ".tif")
  on.exit(unlink(f), add = TRUE)
  terra::writeRaster(rs, f, datatype = "INT1U", NAflag = 255)
  rf <- terra::rast(f)
  names(rf) <- "cat"
  pts <- fkb_points()
  full <- fkb_extracted(kernel_prep(pts, rf, max_D = 100, verbose = FALSE))
  lean <- kernel_prep(pts, rf, max_D = 100, store_cell_data = FALSE,
                      verbose = FALSE)
  expect_same_bins(lean, full)
})

test_that("raster windows of any size give the same bins", {
  rs <- fkb_maps()$y2
  pts <- fkb_points()
  sv <- multiScaleR:::.msr_validate_scale_vars(NULL, rs, "gaussian")
  run <- function(window_cells) {
    multiScaleR:::.msr_fast_kernel_bins(
      sf::st_coordinates(pts), list(main = rs), rep("main", nrow(pts)), 100,
      sv, rep(0.5, 3), NULL, "gaussian", 32L, rownames(pts),
      window_cells = window_cells
    )
  }
  one <- run(NULL)
  expect_identical(run(200), one)   # about one buffer per window
  expect_identical(run(1500), one)
  # The cell data of the full preparation, with cell numbers, are assembled
  # in point order whatever the windows.
  run_cells <- function(window_cells) {
    multiScaleR:::.msr_fast_kernel_bins(
      sf::st_coordinates(pts), list(main = rs), rep("main", nrow(pts)), 100,
      sv, rep(0.5, 3), NULL, "gaussian", 32L, rownames(pts),
      window_cells = window_cells, keep_cells = TRUE, need_cells = TRUE
    )
  }
  cells <- run_cells(NULL)
  expect_identical(cells[c("binned", "n_cells")], one[c("binned", "n_cells")])
  # Sparse-stored points take their starting means from the sparse weighting.
  expect_equal(cells$cov, one$cov, tolerance = 1e-12)
  expect_identical(run_cells(200), cells)
  expect_identical(run_cells(1500), cells)
})

test_that("lean preparation uses the cell-level path when it must", {
  rs <- fkb_maps()$y1
  pts <- fkb_points()
  sv <- multiScaleR:::.msr_validate_scale_vars(NULL, rs, "gaussian")
  ok <- function(...) multiScaleR:::.msr_fast_bins_ok(...)
  expect_true(ok(pts, list(rs), sv, TRUE, FALSE))
  expect_false(ok(pts, list(rs), sv, TRUE, TRUE))   # cells requested
  expect_false(ok(pts, list(rs), sv, FALSE, FALSE)) # no bins
  land <- msr_vars(cov = kernel_var("cont"),
                   div = landscape_var("cat", "shdi", radius = 60))
  sv_land <- multiScaleR:::.msr_validate_scale_vars(land, rs, "gaussian")
  expect_false(ok(pts, list(rs), sv_land, TRUE, FALSE))
  other_crs <- sf::st_transform(pts, "EPSG:32616")
  expect_false(ok(other_crs, list(rs), sv, TRUE, FALSE))  # buffers would be transformed
  lonlat <- sf::st_transform(pts, "EPSG:4326")
  expect_false(ok(lonlat, list(rs), sv, TRUE, FALSE))
  multi <- sf::st_cast(sf::st_combine(pts[1:2, ]), "MULTIPOINT")
  expect_false(ok(sf::st_sf(geometry = multi), list(rs), sv, TRUE, FALSE))
  old <- options(multiScaleR.fast_bins = FALSE); on.exit(options(old), add = TRUE)
  expect_false(ok(pts, list(rs), sv, TRUE, FALSE))
})

test_that("options(multiScaleR.fast_bins = FALSE) gives the same lean object", {
  rs <- fkb_maps()$y2
  pts <- fkb_points()
  fast <- kernel_prep(pts, rs, max_D = 100, store_cell_data = FALSE,
                      verbose = FALSE)
  old <- options(multiScaleR.fast_bins = FALSE); on.exit(options(old), add = TRUE)
  slow <- kernel_prep(pts, rs, max_D = 100, store_cell_data = FALSE,
                      verbose = FALSE)
  expect_identical(fast$binned$csum, slow$binned$csum)
  expect_equal(fast$binned, slow$binned, tolerance = 1e-12)
  expect_equal(fast$kernel_dat, slow$kernel_dat, tolerance = 1e-10)
})

test_that("buffers with fewer than two cells keep the cell-level error", {
  maps <- fkb_maps()
  pts <- fkb_points()[6:9, ]
  # A 5-m buffer holds only the cell around each point.
  expect_error(
    kernel_prep_by_group(pts, maps[1:2], group = c("y1", "y2", "y1", "y2"),
                         max_D = 5, store_cell_data = FALSE, verbose = FALSE),
    "fewer than two raster cells"
  )
})

test_that("multiScale_optim() estimates the same scale from lean inputs", {
  rs <- fkb_maps()$y1[["cont"]]
  set.seed(3)
  xy <- cbind(runif(60, 1150, 2350), runif(60, 5150, 6290))
  pts <- sf::st_as_sf(data.frame(x = xy[, 1], y = xy[, 2]),
                      coords = c("x", "y"), crs = "EPSG:32617")
  full <- kernel_prep(pts, rs, max_D = 150, verbose = FALSE)
  lean <- kernel_prep(pts, rs, max_D = 150, store_cell_data = FALSE,
                      verbose = FALSE)
  y <- rpois(60, exp(0.3 + 0.8 * full$kernel_dat$cont))
  fit_full <- multiScale_optim(glm(y ~ cont, family = poisson,
                                   data = data.frame(y = y, full$kernel_dat)),
                               full, n_cores = 1, verbose = FALSE)
  fit_lean <- multiScale_optim(glm(y ~ cont, family = poisson,
                                   data = data.frame(y = y, lean$kernel_dat)),
                               lean, n_cores = 1, verbose = FALSE)
  expect_equal(summary(fit_lean)$opt_scale, summary(fit_full)$opt_scale,
               tolerance = 1e-6)
  expect_equal(coef(fit_lean$opt_mod), coef(fit_full$opt_mod), tolerance = 1e-6)
})

# The full preparation (cell data kept) reads its cells with the same engine.
# Its objects must be identical to those of the extraction path: the same
# distances, values, dense or sparse storage, cell numbers, bins, and starting
# covariates, bit for bit.

test_that("full kernel_prep() matches the extraction path's object", {
  maps <- fkb_maps()
  pts <- fkb_points()
  # On CRAN: the map with missing cells, at a small and a large radius.
  for (k in cran_values(names(maps), "y2")) {
    for (max_D in cran_values(c(100, 47, 260), c(47, 260))) {
      grid <- kernel_prep(pts, maps[[k]], max_D = max_D, verbose = FALSE)
      fkb_expect_same(
        grid,
        fkb_extracted(kernel_prep(pts, maps[[k]], max_D = max_D, verbose = FALSE)),
        info = sprintf("map %s, max_D %g", k, max_D)
      )
    }
  }
  # The zero-heavy layer alone is stored sparse at most points once buffers
  # hold enough cells, and those points' starting means come from the
  # sparse weighting.
  rare <- kernel_prep(pts, maps$y2[["rare"]], max_D = 260, verbose = FALSE)
  expect_true(any(vapply(rare$raw_cov, inherits, logical(1), "sparseMatrix")))
  fkb_expect_same(rare, fkb_extracted(kernel_prep(pts, maps$y2[["rare"]],
                                                   max_D = 260, verbose = FALSE)))
})

test_that("full preparation matches extraction for every kernel and bin rule", {
  rs <- fkb_maps()$y3
  pts <- fkb_points()
  cases <- list(
    list(kernel = "exp", sigma = c(30, 60, 90), shape = NULL),
    list(kernel = "expow", sigma = c(40, 40, 80), shape = c(1.5, 1.5, 3)),
    list(kernel = "fixed", sigma = NULL, shape = NULL)
  )
  # On CRAN: the kernel with a shape, and preparation without bins.
  for (cs in cran_values(cases, cases[2])) {
    args <- list(pts = pts, raster_stack = rs, max_D = 100, kernel = cs$kernel,
                 sigma = cs$sigma, shape = cs$shape, verbose = FALSE)
    fkb_expect_same(do.call(kernel_prep, args),
                     fkb_extracted(do.call(kernel_prep, args)),
                     info = cs$kernel)
  }
  extras <- list(list(bin = FALSE), list(nbins = 7L), list(bin_domain = "envelope"))
  for (extra in cran_values(extras, extras[1])) {
    args <- c(list(pts = pts, raster_stack = rs, max_D = 100, verbose = FALSE),
              extra)
    fkb_expect_same(do.call(kernel_prep, args),
                     fkb_extracted(do.call(kernel_prep, args)),
                     info = names(extra))
  }
  sv <- msr_vars(near = kernel_var("cont"), far = kernel_var("cont"),
                 rare = kernel_var("rare"))
  args <- list(pts = pts, raster_stack = rs, max_D = 100, scale_vars = sv,
               sigma = c(20, 80, 50), verbose = FALSE)
  fkb_expect_same(do.call(kernel_prep, args), fkb_extracted(do.call(kernel_prep, args)))
})

test_that("full preparation keeps the cells that landscape and surface metrics read", {
  set.seed(5)
  r <- terra::rast(nrows = 48, ncols = 50, xmin = 1000, xmax = 2500,
                   ymin = 5000, ymax = 6440, crs = "EPSG:32617")  # 30 m cells
  rs <- c(terra::setValues(r, stats::rnorm(terra::ncell(r))),
          terra::setValues(r, sample(1:4, terra::ncell(r), replace = TRUE)))
  names(rs) <- c("cont", "cat")
  rs[sample(terra::ncell(rs), 40)] <- NA
  pts <- fkb_points()
  sv <- msr_vars(cont = kernel_var("cont"),
                 ed = landscape_var("cat", "ed"),
                 shdi = landscape_var("cat", "shdi", radius = 60),
                 sq = surface_var("cont", "sq", weighted = TRUE),
                 sa = surface_var("cont", "sa", weighted = TRUE),
                 sdq = surface_var("cont", "sdq"))
  grid <- kernel_prep(pts, rs, max_D = 100, scale_vars = sv, verbose = FALSE)
  expect_false(is.null(attr(grid$raw_cov[[1]], "cell")))
  fkb_expect_same(grid, fkb_extracted(kernel_prep(pts, rs, max_D = 100,
                                                   scale_vars = sv,
                                                   verbose = FALSE)))
  # Metrics without a kernel mean; lean mode keeps the cells it needs.
  sv2 <- msr_vars(pland = landscape_var("cat", "pland", class = 3),
                  sq = surface_var("cont", "sq", weighted = TRUE))
  args <- list(pts = pts, raster_stack = rs, max_D = 100, scale_vars = sv2,
               store_cell_data = FALSE, verbose = FALSE)
  fkb_expect_same(do.call(kernel_prep, args), fkb_extracted(do.call(kernel_prep, args)))
})

test_that("full kernel_prep_by_group() matches the extraction path's object", {
  maps <- fkb_maps()
  pts <- fkb_points()
  group <- rep(names(maps), length.out = nrow(pts))
  fkb_expect_same(
    kernel_prep_by_group(pts, maps, group = group, max_D = 100, verbose = FALSE),
    fkb_extracted(kernel_prep_by_group(pts, maps, group = group, max_D = 100,
                                       verbose = FALSE))
  )
  rare <- lapply(maps, function(m) m[["rare"]])
  fkb_expect_same(
    kernel_prep_by_group(pts, rare, group = group, max_D = 100, verbose = FALSE),
    fkb_extracted(kernel_prep_by_group(pts, rare, group = group, max_D = 100,
                                       verbose = FALSE))
  )
})

test_that("full preparation reads file-backed rasters as extraction does", {
  rs <- fkb_maps()$y2[["cat"]]
  rs[is.na(rs)] <- 255
  f <- tempfile(fileext = ".tif")
  on.exit(unlink(f), add = TRUE)
  terra::writeRaster(rs, f, datatype = "INT1U", NAflag = 255)
  rf <- terra::rast(f)
  pts <- fkb_points()
  fkb_expect_same(kernel_prep(pts, rf, max_D = 100, verbose = FALSE),
                   fkb_extracted(kernel_prep(pts, rf, max_D = 100, verbose = FALSE)))
})

test_that("the full preparation uses the fast engine only when it can", {
  rs <- fkb_maps()$y1
  pts <- fkb_points()
  ok <- function(...) multiScaleR:::.msr_fast_cells_ok(...)
  expect_true(ok(pts, list(rs)))
  expect_false(ok(sf::st_transform(pts, "EPSG:32616"), list(rs)))
  expect_false(ok(sf::st_transform(pts, "EPSG:4326"), list(rs)))
  multi <- sf::st_cast(sf::st_combine(pts[1:2, ]), "MULTIPOINT")
  expect_false(ok(sf::st_sf(geometry = multi), list(rs)))
  dup <- rs
  names(dup) <- c("a", "a", "b")
  expect_false(ok(pts, list(dup)))
  old <- options(multiScaleR.fast_bins = FALSE); on.exit(options(old), add = TRUE)
  expect_false(ok(pts, list(rs)))
})

test_that("cell values are stored sparse exactly when that is smaller", {
  # 216 cases of a storage rule in R code; they run off CRAN.
  skip_on_cran()
  # The rule tries sparse storage only below two thirds nonzero values; it must
  # choose what always converting and comparing sizes would choose.
  always <- function(dense) {
    sparse <- methods::as(dense, "sparseMatrix")
    if (as.numeric(utils::object.size(sparse)) <
        as.numeric(utils::object.size(dense))) sparse else dense
  }
  set.seed(9)
  for (n in c(1, 2, 3, 5, 9, 17, 40, 333)) {
    for (p in 1:3) {
      for (share in c(0, 0.1, 0.5, 0.6, 0.65, 0.66, 0.67, 0.7, 1)) {
        m <- matrix(stats::rbinom(n * p, 1, share) * stats::runif(n * p),
                    n, p, dimnames = list(NULL, letters[seq_len(p)]))
        if (n > 4) m[sample(n * p, 2)] <- c(NA, -0)
        expect_identical(multiScaleR:::.msr_compact_values(m), always(m),
                         info = sprintf("n %d, p %d, share %g", n, p, share))
      }
    }
  }
})

test_that("a CRS on only one side gives one warning, as extraction did", {
  rs <- fkb_maps()$y1
  pts <- fkb_points()
  bare_pts <- sf::st_set_crs(pts, NA)
  bare_rs <- rs
  terra::crs(bare_rs) <- ""
  for (lean in c(FALSE, TRUE)) {
    expect_warning(
      kernel_prep(bare_pts, rs, max_D = 100, store_cell_data = !lean,
                  verbose = FALSE),
      "`pts` has no CRS"
    )
    expect_warning(
      kernel_prep(pts, bare_rs, max_D = 100, store_cell_data = !lean,
                  verbose = FALSE),
      "`raster_stack` has no CRS"
    )
  }
  # The values are those of the extraction path, which assumes the same.
  fkb_expect_same(
    suppressWarnings(kernel_prep(bare_pts, rs, max_D = 100, verbose = FALSE)),
    suppressWarnings(fkb_extracted(kernel_prep(bare_pts, rs, max_D = 100,
                                               verbose = FALSE)))
  )
})

# Points at cell centers with max_D a half-multiple of the cell size: the
# buffers' outermost vertices touch cells with zero area. For cell sizes that
# are not exact in binary, exact_extract() keeps or drops those cells by
# rounding, differently from the engine, so the engine leaves such
# preparations to the extraction path.
test_that("buffers with touching cells use the extraction path", {
  skip_if_not_installed("exactextractr")
  res <- 30.48
  r <- terra::rast(nrows = 30, ncols = 30, xmin = 500000,
                   xmax = 500000 + 30 * res, ymin = 4400000,
                   ymax = 4400000 + 30 * res, crs = "EPSG:32617")
  set.seed(3)
  terra::values(r) <- runif(terra::ncell(r))
  names(r) <- "cont"
  xy <- terra::xyFromCell(r, terra::cellFromRowCol(r, c(10, 15, 20),
                                                   c(12, 15, 18)))
  pts <- sf::st_as_sf(data.frame(x = xy[, 1], y = xy[, 2]),
                      coords = c("x", "y"), crs = "EPSG:32617")
  grid <- fkb_grid(r)

  # A half-multiple ties at every point; a radius off it ties at none.
  tied <- 2.5 * res
  for (i in 1:3) {
    expect_true(multiScaleR:::.msr_fast_tied(xy[i, 1], xy[i, 2], grid, tied))
  }
  expect_false(multiScaleR:::.msr_fast_tied(xy[, 1], xy[, 2], grid, 2.3 * res))

  # Either way, both preparations equal the extraction path's objects.
  for (max_D in c(tied, 2.3 * res)) {
    full <- kernel_prep(pts, r, max_D = max_D, verbose = FALSE)
    lean <- kernel_prep(pts, r, max_D = max_D, store_cell_data = FALSE,
                        verbose = FALSE)
    expect_equal(full, fkb_extracted(kernel_prep(pts, r, max_D = max_D,
                                                 verbose = FALSE)),
                 info = max_D)
    expect_equal(lean, fkb_extracted(kernel_prep(pts, r, max_D = max_D,
                   store_cell_data = FALSE, verbose = FALSE)), info = max_D)
  }
})

# Points on cell sides with max_D a multiple of the cell size, with the values
# along the touching axis exact in binary, as in the package's example data
# (whole-number x on the sides of 10 m cells). The buffers' axis vertices
# touch cells, but GEOS puts them exactly on the cell sides, so the engine and
# exact_extract() both drop those cells and the engine keeps the preparation.
test_that("exact ties keep the fast engine", {
  skip_if_not_installed("exactextractr")
  r <- terra::rast(nrows = 30, ncols = 30, xmin = 500000, xmax = 500300,
                   ymin = 4400000, ymax = 4400300, crs = "EPSG:32617")
  set.seed(5)
  terra::values(r) <- runif(terra::ncell(r))
  names(r) <- "cont"
  # On a vertical side within a row, on a cell corner, and on a vertical side
  # with a y that is not exact in binary (only the touching axis matters).
  xy <- cbind(c(500100, 500150, 500200), c(4400123.5, 4400150, 4400177.3))
  pts <- sf::st_as_sf(data.frame(x = xy[, 1], y = xy[, 2]),
                      coords = c("x", "y"), crs = "EPSG:32617")
  grid <- fkb_grid(r)
  max_D <- 50
  expect_false(multiScaleR:::.msr_fast_tied(xy[, 1], xy[, 2], grid, max_D))
  for (i in seq_len(nrow(xy))) {
    extracted <- exactextractr::exact_extract(
      r, sf::st_buffer(pts[i, ], max_D), include_cell = TRUE, progress = FALSE
    )[[1]]
    expect_identical(
      multiScaleR:::msr_fast_bins_cells_cpp(xy[i, 1], xy[i, 2], grid, max_D),
      as.integer(extracted$cell), info = i
    )
  }

  full <- kernel_prep(pts, r, max_D = max_D, verbose = FALSE)
  lean <- kernel_prep(pts, r, max_D = max_D, store_cell_data = FALSE,
                      verbose = FALSE)
  expect_equal(full, fkb_extracted(kernel_prep(pts, r, max_D = max_D,
                                               verbose = FALSE)))
  expect_equal(lean, fkb_extracted(kernel_prep(pts, r, max_D = max_D,
                 store_cell_data = FALSE, verbose = FALSE)))
})
