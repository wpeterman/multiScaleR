# Memory-bounded distance binning for lean preparation ----------------------
#
# In lean mode (`bin = TRUE`, `store_cell_data = FALSE`, kernel means only),
# kernel_prep() and kernel_prep_by_group() return only each point's distance
# bins and the starting kernel means. The general path extracts every buffer
# cell with exactextractr and keeps all points' cells until the bins are
# built, so its memory grows with points x cells x layers. The engine here
# (src/kernel_bins_fast.cpp) finds each point's buffer cells on the raster
# grid, reads the raster in windows, and bins each point as its cells are
# visited. Memory is the returned bins plus one raster window.
#
# The result equals what the general path builds from the extracted cells:
# the same cells (those sharing area with the sf::st_buffer() polygon), the
# same distances and breaks, the same bin sums and counts in the same order
# of accumulation, and starting means computed as scale_type() computes them.


# Can lean preparation use the fast engine? It reproduces exact_extract() on
# sf::st_buffer() for projected POINT geometries on north-up rasters, when
# exact_extract() would not transform the buffers to another CRS. Setting
# options(multiScaleR.fast_bins = FALSE) forces the general path.
.msr_fast_bins_ok <- function(pts, rasters, scale_vars, bin, store_cell_data) {
  if (!isTRUE(getOption("multiScaleR.fast_bins", TRUE))) return(FALSE)
  if (!isTRUE(bin) || !isFALSE(store_cell_data)) return(FALSE)
  if (is.null(scale_vars) || !nrow(scale_vars) ||
      !all(scale_vars$type == "kernel") || !all(scale_vars$optimize %in% TRUE)) {
    return(FALSE)
  }
  if (!inherits(pts, "sf") || !nrow(pts)) return(FALSE)
  geom <- sf::st_geometry(pts)
  if (!all(sf::st_geometry_type(geom) == "POINT") || any(sf::st_is_empty(geom))) {
    return(FALSE)
  }
  xy <- sf::st_coordinates(geom)
  if (!identical(colnames(xy), c("X", "Y")) || !all(is.finite(xy))) return(FALSE)
  if (isTRUE(sf::st_is_longlat(pts))) return(FALSE)
  crs_pts <- sf::st_crs(pts)
  for (r in rasters) {
    if (isTRUE(terra::is.rotated(r))) return(FALSE)
    # A raster without a CRS takes the points' CRS in exact_extract(), with no
    # transformation.
    wkt <- terra::crs(r)
    if (!nzchar(wkt)) next
    if (isTRUE(terra::is.lonlat(r))) return(FALSE)
    # exact_extract() transforms the buffers when the two CRS differ.
    crs_r <- tryCatch(sf::st_crs(wkt), error = function(e) NULL)
    if (is.null(crs_r)) return(FALSE)
    if (!is.na(crs_pts) && !is.na(crs_r) && !isTRUE(crs_pts == crs_r)) return(FALSE)
  }
  TRUE
}


# Starting kernel means and distance bins for lean preparation.
#
# xy          : two-column matrix of projected point coordinates.
# rasters     : list of SpatRasters on one grid (one element for kernel_prep()).
# group       : index or name in `rasters` for each point.
# max_D       : buffer radius in map units.
# scale_vars  : validated `scale_vars`, all kernel means.
# sigma, shape: starting scales divided by max_D, and expow shapes.
# kernel      : kernel name.
# nbins       : number of distance bins.
# point_ids   : point identifiers, in the order of `xy`.
# progress    : show a progress bar.
# group_message: announce each group, as kernel_prep_by_group() does.
# window_cells: largest raster window to read at once, in cells. The default
#               holds 64 MB of values (terra copies a window once while
#               reading it).
# envelope    : NULL for breaks over the largest observed distance, or
#               `.msr_bin_envelope()` output for `bin_domain = "envelope"`.
#
# Returns list(cov, binned, n_cells): the unscaled starting covariates (points
# x covariates), the structure .msr_build_kernel_bins() returns, and the cells
# per point. Returns NULL when some point has fewer than two cells or the
# distances are degenerate, so the general path runs and reports the problem.
.msr_fast_kernel_bins <- function(xy, rasters, group, max_D, scale_vars, sigma,
                                  shape, kernel, nbins, point_ids,
                                  progress = FALSE, group_message = FALSE,
                                  window_cells = NULL, envelope = NULL) {
  ref <- rasters[[1]]
  e <- as.vector(terra::ext(ref))
  cell_size <- terra::res(ref)
  grid <- c(e[["xmin"]], e[["ymax"]], cell_size[[1]], cell_size[[2]],
            terra::nrow(ref), terra::ncol(ref))
  n <- nrow(xy)

  # Pass 1 reads no raster values. The breaks depend on the largest distance
  # over all points, so they are fixed before any point is binned. Envelope
  # breaks depend on the declared geometry only; the largest distance then
  # only checks that every cell lies inside the envelope.
  geometry <- msr_fast_bins_extent_cpp(xy[, 1], xy[, 2], grid, max_D)
  if (any(geometry$n_cells < 2)) return(NULL)
  max_d <- max(geometry$max_d)
  if (!is.finite(max_d) || max_d <= 0) return(NULL)
  nbins <- as.integer(nbins)
  if (is.null(envelope)) {
    breaks <- seq(0, max_d * (1 + 1e-9), length.out = nbins + 1L)
  } else {
    breaks <- .msr_envelope_breaks(envelope$domain, nbins)
    if (max_d > breaks[[nbins + 1L]]) .msr_envelope_outside()
  }
  mids <- (breaks[-1L] + breaks[-length(breaks)]) / 2

  covariates <- scale_vars$covariate
  sources <- scale_vars$source
  layers <- names(ref)
  src <- unique(sources)
  src_cols <- match(src, layers) - 1L
  cov_cols <- match(sources, layers) - 1L
  # Kernel means with equal sigma and shape share their cell weights.
  shp <- if (identical(kernel, "expow")) as.numeric(shape) else
    rep(NA_real_, length(sigma))
  pair <- paste(match(sigma, unique(sigma)), match(shp, unique(shp)))
  pairs <- unique(pair)
  cov_group <- match(pair, pairs) - 1L
  group_sigma <- as.numeric(sigma)[match(pairs, pair)]
  group_shape <- shp[match(pairs, pair)]
  kernel_code <- match(kernel, c("gaussian", "exp", "fixed", "expow")) - 1L

  V <- replicate(length(src), matrix(0, nrow = n, ncol = nbins), simplify = FALSE)
  C <- replicate(length(src), matrix(0, nrow = n, ncol = nbins), simplify = FALSE)
  dist_sum <- matrix(0, nrow = n, ncol = nbins)
  d_cnt <- numeric(nbins)
  # Per-point cell counts by bin are kept only under the envelope rule.
  dist_cnt <- if (is.null(envelope)) NULL else matrix(0L, nrow = n, ncol = nbins)
  num <- den <- matrix(0, nrow = n, ncol = length(covariates))
  n_cells <- numeric(n)

  # Tiles of points share one raster window. A window spans its points' cells
  # plus a halo of k_r rows and k_c columns, enough for any buffer.
  k_r <- ceiling((max_D + cell_size[[2]] / 2) / cell_size[[2]]) + 1
  k_c <- ceiling((max_D + cell_size[[1]] / 2) / cell_size[[1]]) + 1
  if (is.null(window_cells)) {
    window_cells <- floor(2^26 / (8 * terra::nlyr(ref)))
  }
  side <- floor(-(k_r + k_c) + sqrt((k_r - k_c)^2 + window_cells))
  side <- max(side, 1)
  pt_row <- pmin(pmax(floor((grid[[2]] - xy[, 2]) / grid[[4]]), 0), grid[[5]] - 1)
  pt_col <- pmin(pmax(floor((xy[, 1] - grid[[1]]) / grid[[3]]), 0), grid[[6]] - 1)

  if (isTRUE(progress)) {
    pb <- utils::txtProgressBar(min = 0, max = n, initial = 0, char = "*",
                                style = 3)
    on.exit(close(pb), add = TRUE)
  }
  done <- 0
  group_key <- if (is.character(group)) group else as.character(group)
  for (g in unique(group_key)) {
    if (isTRUE(group_message)) message("Extracting raster group: ", g)
    idx <- which(group_key == g)
    r <- rasters[[g]]
    tile <- paste((pt_row[idx] - min(pt_row[idx])) %/% side,
                  (pt_col[idx] - min(pt_col[idx])) %/% side)
    for (ii in split(idx, factor(tile, levels = unique(tile)))) {
      r0 <- max(min(pt_row[ii]) - k_r, 0)
      r1 <- min(max(pt_row[ii]) + k_r, grid[[5]] - 1)
      c0 <- max(min(pt_col[ii]) - k_c, 0)
      c1 <- min(max(pt_col[ii]) + k_c, grid[[6]] - 1)
      values <- terra::values(r, row = r0 + 1, nrows = r1 - r0 + 1,
                              col = c0 + 1, ncols = c1 - c0 + 1, mat = TRUE)
      res <- msr_fast_bins_tile_cpp(values,
                                    as.integer(c(r0, c0, r1 - r0 + 1, c1 - c0 + 1)),
                                    grid, max_D, xy[ii, 1], xy[ii, 2], breaks,
                                    src_cols, cov_cols, cov_group, group_sigma,
                                    group_shape, kernel_code)
      rm(values)
      for (s in seq_along(src)) {
        cols <- (s - 1L) * nbins + seq_len(nbins)
        V[[s]][ii, ] <- res$vsum[, cols, drop = FALSE]
        C[[s]][ii, ] <- res$csum[, cols, drop = FALSE]
      }
      dist_sum[ii, ] <- res$dsum
      d_cnt <- d_cnt + colSums(res$dcnt)
      if (!is.null(dist_cnt)) dist_cnt[ii, ] <- res$dcnt
      num[ii, ] <- res$num
      den[ii, ] <- res$den
      n_cells[ii] <- res$n_cells
      done <- done + length(ii)
      if (isTRUE(progress)) utils::setTxtProgressBar(pb, done)
    }
  }

  # Pool the distance sums in point order, as .msr_build_kernel_bins() does.
  bin_rep <- msr_fast_bins_pool_cpp(dist_sum) / d_cnt
  empty <- !is.finite(bin_rep)
  bin_rep[empty] <- mids[empty]

  vsum <- stats::setNames(vector("list", length(covariates)), covariates)
  csum <- vsum
  for (k in seq_along(covariates)) {
    s <- match(sources[[k]], src)
    vsum[[covariates[[k]]]] <- V[[s]]
    csum[[covariates[[k]]]] <- C[[s]]
  }
  binned <- list(
    bin_rep = bin_rep,
    vsum = vsum,
    csum = csum,
    covariates = covariates,
    sources = stats::setNames(sources, covariates),
    nbins = nbins,
    n_points = n,
    point_ids = point_ids
  )

  cov <- num / den
  cov[!(is.finite(den) & den > 0)] <- NA_real_
  dimnames(cov) <- list(point_ids, covariates)
  if (!is.null(envelope)) {
    binned <- .msr_envelope_bin_fields(binned, envelope, breaks, dist_sum,
                                       dist_cnt, cov)
  }
  list(cov = cov, binned = binned, n_cells = n_cells)
}
