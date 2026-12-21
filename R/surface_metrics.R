# Internal helpers for continuous surface texture metric support.
#
# Surface texture metrics summarize the within-neighborhood heterogeneity of a
# *continuous* raster (elevation, NDVI, canopy height, temperature, moisture,
# and similar surfaces). Unlike the landscape metrics in `landscape_metrics.R`,
# they require continuous values rather than integer-like class codes, so they
# are exposed through `surface_var()` rather than `landscape_var()` to keep the
# two raster contracts separate.
#
# Supported metrics:
#   `sa`  average roughness     = mean absolute deviation from the neighborhood
#                                 mean.
#   `sq`  RMS roughness         = sample standard deviation of the neighborhood
#                                 values (matches `geodiv::sq()`, N - 1).
#   `ssk` skewness              = adjusted skewness of the neighborhood values
#                                 (matches `geodiv::ssk(adj = TRUE)`).
#   `sku` kurtosis              = excess kurtosis of the neighborhood values
#                                 (matches `geodiv::sku(excess = TRUE)`).
#   `sdq` root mean square slope = RMS of the local forward-difference gradient
#                                 (matches `geodiv::sdq()` up to a unit factor;
#                                 see `.surface_slope_metric()`).
#
# `sa`, `sq`, `ssk`, and `sku` are pointwise functions of the neighborhood value
# distribution. `sdq` additionally needs each cell's neighbors, so (like the
# landscape edge/adjacency metrics) it requires cell IDs. All definitions
# intentionally match the `geodiv` package so that `geodiv` can be used as a
# validation oracle in the tests.


# Validate that buffered raster values are usable as a continuous surface.
#
# This is the surface-metric counterpart to
# `.landscape_validate_categorical_values()`, but with the opposite contract:
# any finite continuous value is acceptable. The check only rejects non-finite
# values (e.g., Inf) that would silently propagate through the moment formulas.
# NA values are allowed and dropped during computation.
.surface_validate_continuous_values <- function(values,
                                                metric,
                                                context = "Surface texture metric") {
  finite_values <- as.vector(values)
  finite_values <- finite_values[!is.na(finite_values)]

  if (length(finite_values) == 0) {
    return(invisible(NULL))
  }

  if (any(!is.finite(finite_values))) {
    stop(
      sprintf(
        "%s `%s` requires finite continuous raster values; found non-finite values such as Inf.",
        context,
        metric
      ),
      call. = FALSE
    )
  }

  invisible(NULL)
}


# Adjusted skewness, matching geodiv::ssk(adj = TRUE): the third standardized
# moment (using the sample standard deviation, N - 1) times the bias-adjustment
# factor sqrt(N (N - 1)) / (N - 2). Returns NA when fewer than three finite
# values are available or the surface is flat (zero spread).
.surface_skewness <- function(z, n = length(z)) {
  if (n < 3) {
    return(NA_real_)
  }
  s <- stats::sd(z)
  if (!is.finite(s) || s == 0) {
    return(NA_real_)
  }
  zbar <- mean(z)
  val_unadj <- (sum((z - zbar)^3) / n) / s^3
  (sqrt(n * (n - 1)) / (n - 2)) * val_unadj
}


# Excess kurtosis, matching geodiv::sku(excess = TRUE): the fourth moment over N
# divided by the sample standard deviation (N - 1) to the fourth power, minus 3.
# Returns NA when fewer than two finite values are available or the surface is
# flat.
.surface_kurtosis <- function(z, n = length(z)) {
  if (n < 2) {
    return(NA_real_)
  }
  s <- stats::sd(z)
  if (!is.finite(s) || s == 0) {
    return(NA_real_)
  }
  zbar <- mean(z)
  (sum((z - zbar)^4) / n) / s^4 - 3
}


# Compute a single pointwise surface texture metric from a vector of continuous
# values. NA values are dropped before computation. Returns NA_real_ when there
# are too few finite values to define the metric.
.surface_metric <- function(values, metric) {
  metric <- match.arg(metric, c("sa", "sq", "ssk", "sku"))

  z <- values[!is.na(values)]
  n <- length(z)
  if (n == 0) {
    return(NA_real_)
  }

  switch(
    metric,
    sa = {
      zbar <- mean(z)
      sum(abs(z - zbar)) / n
    },
    sq = if (n < 2) NA_real_ else stats::sd(z),
    ssk = .surface_skewness(z, n),
    sku = .surface_kurtosis(z, n)
  )
}


# Root mean square slope from a reconstructed local grid (a matrix with NA
# outside the buffer). Uses forward differences to the right and down neighbors;
# a base cell contributes its squared gradient magnitude only if both neighbors
# are present (finite). The result is the *true* slope (rise over run), i.e.,
# the differences are divided by `resolution`. geodiv::sdq() hard-codes a cell
# spacing of 1 (slope in value units per pixel), so multiplying this value by
# `resolution` reproduces geodiv on the same grid. Returns NA when no base cell
# has both neighbors present.
.surface_slope_metric <- function(values, resolution) {
  validate_scalar_numeric(resolution, "resolution", positive = TRUE)
  if (!is.matrix(values)) {
    values <- as.matrix(values)
  }
  nr <- nrow(values)
  nc <- ncol(values)
  if (nr < 2 || nc < 2) {
    return(NA_real_)
  }

  # Forward differences aligned to the (nr - 1) x (nc - 1) base-cell grid.
  right_diff <- values[-nr, -nc, drop = FALSE] - values[-nr, -1, drop = FALSE]
  down_diff <- values[-nr, -nc, drop = FALSE] - values[-1, -nc, drop = FALSE]

  slope_sq <- (right_diff^2 + down_diff^2) / resolution^2
  valid <- is.finite(slope_sq)
  if (!any(valid)) {
    return(NA_real_)
  }

  sqrt(mean(slope_sq[valid]))
}


# Approximate 3D surface area of each cell quad, matching the triangulation in
# `geodiv::surface_area()`: the quad spanned by a cell (`z`), its right
# neighbor (`zx`), its down neighbor (`zy`), and its diagonal neighbor (`zxy`)
# is split two ways and the two areas are averaged. `dx`/`dy` are the cell
# dimensions. All arguments are matrices aligned to the base-cell grid.
.surface_akl <- function(z, zx, zy, zxy, dx, dy) {
  e_zy <- sqrt(dy^2 + (zy - z)^2)
  e_zx <- sqrt(dx^2 + (zx - z)^2)
  e_xy_x <- sqrt(dy^2 + (zxy - zx)^2)
  e_xy_y <- sqrt(dx^2 + (zxy - zy)^2)

  akl1 <- 0.5 * (e_zy * e_zx) + 0.5 * (e_xy_x * e_xy_y)
  akl2 <- 0.5 * (e_zy * e_xy_y) + 0.5 * (e_xy_x * e_zx)
  0.5 * (akl1 + akl2)
}


# Surface area ratio (`sdr`) from a reconstructed local grid: the percentage by
# which the true 3D surface area exceeds the flat projected area. Each interior
# cell quad (a cell with right, down, and diagonal neighbors present) is
# triangulated by `.surface_akl()` using physical units (real elevation values
# and the real cell `resolution`), so the result reflects actual terrain relief.
# This differs from `geodiv::sdr()`, which first z-scores the surface and
# normalizes the cell spacing, producing a dimensionless texture value; the
# physical definition used here is interpretable as a continuous edge-density
# analog and, unlike the z-scored version, can be projected by FFT. A flat
# surface returns 0; a tilted plane of slope s returns (sqrt(1 + s^2) - 1) * 100.
.surface_area_metric <- function(values, resolution) {
  validate_scalar_numeric(resolution, "resolution", positive = TRUE)
  if (!is.matrix(values)) {
    values <- as.matrix(values)
  }
  nr <- nrow(values)
  nc <- ncol(values)
  if (nr < 2 || nc < 2) {
    return(NA_real_)
  }

  z <- values[-nr, -nc, drop = FALSE]
  zx <- values[-nr, -1, drop = FALSE]
  zy <- values[-1, -nc, drop = FALSE]
  zxy <- values[-1, -1, drop = FALSE]

  akl <- .surface_akl(z, zx, zy, zxy, resolution, resolution)
  valid <- is.finite(akl)
  if (!any(valid)) {
    return(NA_real_)
  }

  surface_area <- sum(akl[valid])
  flat_area <- sum(valid) * resolution^2
  (surface_area / flat_area - 1) * 100
}


# Point-extraction path for the pointwise metrics (sa, sq, ssk, sku): compute
# the metric for every column of buffered raster values within `radius`.
# Mirrors `.landscape_composition_by_buffer()` so the dispatch in
# `.msr_eval_scale_vars()` is uniform across metric families. `validate` is set
# FALSE by the optimizer to skip the per-evaluation re-scan once the source
# raster has been checked at `kernel_prep()` time.
.surface_metric_by_buffer <- function(d,
                                      r_stack.df,
                                      radius,
                                      metric,
                                      validate = TRUE) {
  validate_scalar_numeric(radius, "radius", positive = TRUE)

  if (length(d) == 0) {
    stop("`d` must contain at least one distance.", call. = FALSE)
  }

  values <- as.matrix(r_stack.df)
  storage.mode(values) <- "double"
  if (nrow(values) != length(d)) {
    stop("`r_stack.df` must have one row for each distance in `d`.", call. = FALSE)
  }
  if (isTRUE(validate)) {
    .surface_validate_continuous_values(
      values,
      metric = metric,
      context = "Surface texture metric"
    )
  }

  keep <- is.finite(d) & d <= radius
  out <- vapply(
    seq_len(ncol(values)),
    function(j) .surface_metric(values[keep, j], metric),
    numeric(1)
  )

  stats::setNames(out, colnames(values))
}


# Point-extraction path for the neighbor-based metrics (sdq, sdr): reconstruct
# the local grid from the buffered cell IDs and compute the metric. Like the
# landscape edge/adjacency metrics, this needs `cells` and `n_cols`. `validate`
# behaves as in `.surface_metric_by_buffer()`.
.surface_neighbor_by_buffer <- function(d,
                                        r_stack.df,
                                        cells,
                                        radius,
                                        resolution,
                                        n_cols,
                                        metric = "sdq",
                                        validate = TRUE) {
  metric <- match.arg(metric, c("sdq", "sdr"))
  validate_scalar_numeric(radius, "radius", positive = TRUE)
  validate_scalar_numeric(resolution, "resolution", positive = TRUE)
  validate_scalar_numeric(n_cols, "n_cols", integerish = TRUE, positive = TRUE)

  if (length(d) == 0) {
    stop("`d` must contain at least one distance.", call. = FALSE)
  }
  if (length(cells) != length(d)) {
    stop("`cells` must have the same length as `d`.", call. = FALSE)
  }

  values <- as.matrix(r_stack.df)
  storage.mode(values) <- "double"
  if (nrow(values) != length(d)) {
    stop("`r_stack.df` must have one row for each distance in `d`.", call. = FALSE)
  }
  if (isTRUE(validate)) {
    .surface_validate_continuous_values(
      values,
      metric = metric,
      context = "Surface texture metric"
    )
  }

  keep <- is.finite(d) & d <= radius
  out <- vapply(
    seq_len(ncol(values)),
    function(j) {
      local_matrix <- .landscape_cells_to_matrix(
        values = values[keep, j],
        cells = cells[keep],
        n_cols = n_cols
      )
      if (metric == "sdq") {
        .surface_slope_metric(local_matrix, resolution)
      } else {
        .surface_area_metric(local_matrix, resolution)
      }
    },
    numeric(1)
  )

  stats::setNames(out, colnames(values))
}


# Prepare invariant neighbor contributions once per optimization context. A
# contribution enters a radius exactly when all of its cells enter. Keep the
# original matrix column order so mean/sum use the same arithmetic order; do
# not round radii or accumulate approximate prefix moments.
.msr_prepare_surface_neighbors_base <- function(d_list, cov_df, specs, resolution, n_cols) {
  if (is.null(d_list) || is.null(cov_df) || is.null(specs) ||
      length(d_list) != length(cov_df) || !nrow(specs)) return(NULL)
  specs <- specs[specs$type == "surface" & specs$metric %in% c("sdq", "sdr"), , drop = FALSE]
  if (!nrow(specs) || length(resolution) != 1L || !is.finite(resolution) ||
      resolution <= 0 || length(n_cols) != 1L || !is.finite(n_cols) ||
      n_cols < 1 || n_cols != trunc(n_cols)) return(NULL)
  lapply(seq_along(d_list), function(i) {
    d <- d_list[[i]]
    cells <- .msr_extract_cells(cov_df[[i]])
    if (!length(d) || length(cells) != length(d) || anyNA(cells) ||
        any(!is.finite(cells) | cells < 1 | cells != trunc(cells)) ||
        anyDuplicated(cells) || !any(is.finite(d))) return(NULL)
    # Column-major order matches the reconstructed local matrix, including
    # shuffled input cells. Prevent right neighbors from wrapping raster rows.
    cols <- (cells - 1) %% n_cols
    base <- order(cols, cells)
    base <- base[cols[base] < n_cols - 1]
    right <- match(cells[base] + 1, cells)
    down <- match(cells[base] + n_cols, cells)
    diagonal <- match(cells[base] + n_cols + 1, cells)
    distances <- d
    distances[!is.finite(distances)] <- Inf
    out <- list()
    for (source in unique(specs$source)) {
      z <- cov_df[[i]][, source]
      if (length(z) != length(d) || !is.numeric(z)) next
      # Match the reference double matrix arithmetic, including integer inputs.
      z <- as.double(z)
      needed <- specs[specs$source == source, , drop = FALSE]
      for (metric in unique(needed$metric)) {
        if (metric == "sdq") {
          value <- ((z[base] - z[right])^2 + (z[base] - z[down])^2) / resolution^2
          threshold <- pmax(distances[base], distances[right], distances[down])
        } else {
          value <- .surface_akl(z[base], z[right], z[down], z[diagonal], resolution, resolution)
          threshold <- pmax(distances[base], distances[right], distances[down], distances[diagonal])
        }
        keep <- is.finite(value) & is.finite(threshold)
        prepared <- list(value = value[keep], threshold = threshold[keep],
                         min_distance = min(d[is.finite(d)]), metric = metric,
                         resolution = resolution)
        for (name in needed$covariate[needed$metric == metric]) out[[name]] <- prepared
      }
    }
    out
  })
}

.msr_eval_surface_neighbors <- function(prepared, radius) {
  validate_scalar_numeric(radius, "radius", positive = TRUE)
  if (identical(prepared$metric, "sq")) {
    index <- findInterval(radius, prepared$threshold)
    return(if (index == 0L) NA_real_ else prepared$value[[index]])
  }
  value <- prepared$value[prepared$threshold <= radius]
  if (!length(value)) return(NA_real_)
  if (prepared$metric == "sdq") sqrt(mean(value)) else
    (sum(value) / (length(value) * prepared$resolution^2) - 1) * 100
}


# Raster-projection path for `sq`.
#
# Sq is the sample standard deviation within each circular neighborhood, which
# decomposes into neighborhood sums:
#   var = (sum(z^2) - sum(z)^2 / n) / (n - 1)
#   sq  = sqrt(var)
# Each of sum(z), sum(z^2), and n (the count of finite cells) is a circular
# convolution, so the whole surface is produced with three FFT passes. This
# matches the FFT idiom used by the kernel-smoothing and landscape-metric
# projections and is exact (verified to floating-point tolerance against the
# per-point computation). Cells with fewer than two finite neighbors return NA.
.surface_sq_raster_fft <- function(raster, radius, na.rm = TRUE,
                                     convolve = fft_convolution) {
  resolution <- .landscape_validate_single_layer_raster(raster, "Surface")
  values <- terra::as.matrix(raster, wide = TRUE)
  .surface_validate_continuous_values(
    values,
    metric = "sq",
    context = "Surface texture projection"
  )

  kernel <- .landscape_circle_kernel(radius = radius, resolution = resolution)

  valid <- matrix(as.numeric(!is.na(values)),
                  nrow = nrow(values),
                  ncol = ncol(values))
  # Center before forming squares; raw second moments lose small roughness on
  # a surface with a large additive elevation or coordinate offset.
  anchor <- mean(values, na.rm = TRUE)
  if (!is.finite(anchor)) anchor <- 0
  z0 <- values - anchor
  z0[is.na(z0)] <- 0

  n <- .landscape_clean_count_matrix(
    convolve(valid, kernel, fun = "sum", na.rm = na.rm)
  )
  s1 <- convolve(z0, kernel, fun = "sum", na.rm = na.rm)
  s2 <- convolve(z0 * z0, kernel, fun = "sum", na.rm = na.rm)

  variance <- (s2 - (s1 * s1) / n) / (n - 1)
  # Guard against tiny negative variances from floating-point cancellation.
  variance[!is.finite(variance) | variance < 0] <- 0
  result <- sqrt(variance)
  result[!is.finite(n) | n < 2] <- NA_real_

  out <- terra::rast(raster)
  terra::values(out) <- as.vector(result)
  names(out) <- paste0(names(raster), "_sq")
  out
}


# Raster-projection path for the higher standardized moments `ssk` and `sku`.
#
# Both are functions of the neighborhood central moments, which decompose into
# convolved power sums (sum(z), sum(z^2), sum(z^3), sum(z^4), and the count).
# To control the catastrophic cancellation that raw power sums of large-mean
# surfaces would otherwise produce, the values are first centered on the global
# raster mean; skewness and kurtosis are shift-invariant, so this does not
# change the result but keeps the convolved sums small. Cells with too few
# finite neighbors (or a flat neighborhood) return NA.
.surface_moment_raster_fft <- function(raster, radius, metric, na.rm = TRUE,
                                     convolve = fft_convolution) {
  metric <- match.arg(metric, c("ssk", "sku"))
  resolution <- .landscape_validate_single_layer_raster(raster, "Surface")
  values <- terra::as.matrix(raster, wide = TRUE)
  .surface_validate_continuous_values(
    values,
    metric = metric,
    context = "Surface texture projection"
  )

  kernel <- .landscape_circle_kernel(radius = radius, resolution = resolution)

  global_mean <- mean(values, na.rm = TRUE)
  if (!is.finite(global_mean)) {
    global_mean <- 0
  }
  centered <- values - global_mean

  valid <- matrix(as.numeric(!is.na(values)),
                  nrow = nrow(values),
                  ncol = ncol(values))
  z0 <- centered
  z0[is.na(z0)] <- 0

  n <- .landscape_clean_count_matrix(
    convolve(valid, kernel, fun = "sum", na.rm = na.rm)
  )
  s1 <- convolve(z0, kernel, fun = "sum", na.rm = na.rm)
  s2 <- convolve(z0^2, kernel, fun = "sum", na.rm = na.rm)
  s3 <- convolve(z0^3, kernel, fun = "sum", na.rm = na.rm)

  mu <- s1 / n
  variance <- (s2 - (s1 * s1) / n) / (n - 1)
  variance[!is.finite(variance) | variance < 0] <- 0
  s <- sqrt(variance)

  # Central third moment from the (centered) power sums.
  m3 <- s3 - 3 * mu * s2 + 2 * n * mu^3

  if (metric == "ssk") {
    result <- (sqrt(n * (n - 1)) / (n - 2)) * (m3 / n) / s^3
    result[!is.finite(n) | n < 3 | s == 0] <- NA_real_
  } else {
    s4 <- convolve(z0^4, kernel, fun = "sum", na.rm = na.rm)
    m4 <- s4 - 4 * mu * s3 + 6 * mu^2 * s2 - 3 * n * mu^4
    result <- (m4 / n) / s^4 - 3
    result[!is.finite(n) | n < 2 | s == 0] <- NA_real_
  }
  result[!is.finite(result)] <- NA_real_

  out <- terra::rast(raster)
  terra::values(out) <- as.vector(result)
  names(out) <- paste0(names(raster), "_", metric)
  out
}


# Raster-projection path for `sdq` (RMS slope).
#
# Each cell's squared gradient magnitude (forward differences to the right and
# down neighbors, divided by resolution to give true slope) is precomputed on
# the full raster, then the circular neighborhood mean is taken via FFT and
# square-rooted. Because the per-cell slope uses each cell's actual raster
# neighbors, a window-edge base cell may use a neighbor just outside the
# circular window; the point-extraction path instead restricts to in-buffer
# neighbors, so the two paths agree closely but not bit-for-bit at boundaries
# (the same boundary behavior as the landscape edge metrics). Cells with no
# valid base cell in the window return NA.
.surface_sdq_raster_fft <- function(raster, radius, na.rm = TRUE,
                                     convolve = fft_convolution) {
  resolution <- .landscape_validate_single_layer_raster(raster, "Surface")
  values <- terra::as.matrix(raster, wide = TRUE)
  .surface_validate_continuous_values(
    values,
    metric = "sdq",
    context = "Surface texture projection"
  )

  nr <- nrow(values)
  nc <- ncol(values)

  right_diff <- matrix(NA_real_, nrow = nr, ncol = nc)
  down_diff <- matrix(NA_real_, nrow = nr, ncol = nc)
  if (nc > 1) {
    right_diff[, -nc] <- values[, -nc, drop = FALSE] - values[, -1, drop = FALSE]
  }
  if (nr > 1) {
    down_diff[-nr, ] <- values[-nr, , drop = FALSE] - values[-1, , drop = FALSE]
  }

  # A base cell needs both forward neighbors, so slope_sq is NA in the last row
  # and column and wherever a neighbor is NA.
  slope_sq <- (right_diff^2 + down_diff^2) / resolution^2
  valid <- matrix(as.numeric(is.finite(slope_sq)), nrow = nr, ncol = nc)
  slope_sq[!is.finite(slope_sq)] <- 0

  kernel <- .landscape_circle_kernel(radius = radius, resolution = resolution)
  num <- convolve(slope_sq, kernel, fun = "sum", na.rm = na.rm)
  den <- .landscape_clean_count_matrix(
    convolve(valid, kernel, fun = "sum", na.rm = na.rm)
  )

  mean_slope_sq <- num / den
  mean_slope_sq[!is.finite(mean_slope_sq) | mean_slope_sq < 0] <- 0
  result <- sqrt(mean_slope_sq)
  result[!is.finite(den) | den < 1] <- NA_real_

  out <- terra::rast(raster)
  terra::values(out) <- as.vector(result)
  names(out) <- paste0(names(raster), "_sdq")
  out
}


# Raster-projection path for `sdr` (surface area ratio).
#
# Each cell's approximate quad surface area (`.surface_akl()`, physical units)
# is precomputed on the full raster, then the circular neighborhood sums of the
# quad area and of the base-cell count are taken via FFT. The ratio of the
# summed surface area to the summed flat area, minus one, in percent, is `sdr`.
# As with `sdq`, the per-cell quad uses each cell's actual raster neighbors, so
# the projection and the point path agree closely but not bit-for-bit at window
# boundaries. Cells with no valid quad in the window return NA.
.surface_sdr_raster_fft <- function(raster, radius, na.rm = TRUE,
                                     convolve = fft_convolution) {
  resolution <- .landscape_validate_single_layer_raster(raster, "Surface")
  values <- terra::as.matrix(raster, wide = TRUE)
  .surface_validate_continuous_values(
    values,
    metric = "sdr",
    context = "Surface texture projection"
  )

  nr <- nrow(values)
  nc <- ncol(values)

  akl_full <- matrix(NA_real_, nrow = nr, ncol = nc)
  if (nr > 1 && nc > 1) {
    z <- values[-nr, -nc, drop = FALSE]
    zx <- values[-nr, -1, drop = FALSE]
    zy <- values[-1, -nc, drop = FALSE]
    zxy <- values[-1, -1, drop = FALSE]
    akl_full[-nr, -nc] <- .surface_akl(z, zx, zy, zxy, resolution, resolution)
  }

  valid <- matrix(as.numeric(is.finite(akl_full)), nrow = nr, ncol = nc)
  akl0 <- akl_full
  akl0[!is.finite(akl0)] <- 0

  kernel <- .landscape_circle_kernel(radius = radius, resolution = resolution)
  surface_area <- convolve(akl0, kernel, fun = "sum", na.rm = na.rm)
  base_cells <- .landscape_clean_count_matrix(
    convolve(valid, kernel, fun = "sum", na.rm = na.rm)
  )

  flat_area <- base_cells * resolution^2
  result <- (surface_area / flat_area - 1) * 100
  result[!is.finite(base_cells) | base_cells < 1] <- NA_real_
  result[!is.finite(result)] <- NA_real_

  out <- terra::rast(raster)
  terra::values(out) <- as.vector(result)
  names(out) <- paste0(names(raster), "_sdr")
  out
}


# Raster-projection path for `sa`.
#
# Sa is the mean absolute deviation from the *neighborhood* mean. Because that
# mean changes with the output location, Sa is not a convolution and has no
# exact FFT decomposition (the absolute value couples every cell to the output
# location through that window's own mean). It is therefore projected with an
# exact masked focal pass, implemented in compiled code (`surface_sa_focal_cpp`)
# rather than via an R closure through `terra::focal()`, which is far faster
# while remaining exact. The circular kernel from `.landscape_circle_kernel()`
# supplies the in-window mask; NA and non-finite neighbors are dropped, and a
# window with no finite cells returns NA. `terra::as.matrix(wide = TRUE)` and
# `as.vector(t(...))` round-trip the raster so cell order is preserved.
.surface_sa_raster_cpp <- function(raster, radius, na.rm = TRUE) {
  resolution <- .landscape_validate_single_layer_raster(raster, "Surface")
  values <- terra::as.matrix(raster, wide = TRUE)
  .surface_validate_continuous_values(
    values,
    metric = "sa",
    context = "Surface texture projection"
  )

  kernel <- .landscape_circle_kernel(radius = radius, resolution = resolution)
  anchor <- mean(values, na.rm = TRUE)
  if (!is.finite(anchor)) anchor <- 0
  result <- surface_sa_focal_cpp(values - anchor, kernel)

  out <- terra::rast(raster)
  terra::values(out) <- as.vector(t(result))
  names(out) <- paste0(names(raster), "_sa")
  out
}


# --- Kernel-weighted surface moments -----------------------------------------
#
# The metrics above summarize a hard-edged circular neighborhood: every cell
# within `radius` counts equally, and the optimized parameter is that radius.
# The weighted variants below instead weight each cell by the model's distance
# kernel (gaussian, exp, expow) and optimize the kernel scale (sigma), exactly
# like a `kernel_var()` mean. This estimates the scale of effect of
# heterogeneity itself with a likelihood that is smooth in sigma, because the
# weights vary smoothly with sigma. Weighted skewness and kurtosis use the plain
# standardized central moments (the small-sample bias adjustment that
# `geodiv::ssk()` applies is a discrete-count correction that does not transfer
# to continuous weights). Weighted Sq uses the weighted root-mean-square
# deviation (population-style, normalized by the sum of weights).

# Compute a single weighted surface moment from aligned value and weight
# vectors. Cells that are NA, or carry a non-positive/non-finite weight, are
# dropped. Returns NA when no positive weight remains or the weighted spread is
# zero (for the standardized higher moments).
.surface_weighted_metric <- function(values, weights, metric) {
  fin <- is.finite(values) & is.finite(weights) & weights > 0
  v <- values[fin]
  w <- weights[fin]
  s0 <- sum(w)
  if (length(v) == 0 || !is.finite(s0) || s0 <= 0) {
    return(NA_real_)
  }

  v <- v - v[[1L]]
  mu <- sum(w * v) / s0
  dev <- v - mu
  m2 <- sum(w * dev^2) / s0

  switch(
    metric,
    sa = sum(w * abs(dev)) / s0,
    sq = if (m2 <= 0) 0 else sqrt(m2),
    ssk = if (m2 <= 0) NA_real_ else (sum(w * dev^3) / s0) / m2^1.5,
    sku = if (m2 <= 0) NA_real_ else (sum(w * dev^4) / s0) / m2^2 - 3
  )
}


# Point-extraction path for weighted moments: weight every buffered cell by the
# model kernel at the current sigma (and shape, for expow) and reduce to the
# weighted moment. `sigma`/`shape` are in the same internal (scaled) units as
# `d`, exactly as the kernel-mean path receives them.
.surface_weighted_by_buffer <- function(d,
                                        r_stack.df,
                                        kernel,
                                        sigma,
                                        shape,
                                        metric,
                                        validate = TRUE) {
  validate_scalar_numeric(sigma, "sigma", positive = TRUE)

  if (length(d) == 0) {
    stop("`d` must contain at least one distance.", call. = FALSE)
  }

  values <- as.matrix(r_stack.df)
  storage.mode(values) <- "double"
  if (nrow(values) != length(d)) {
    stop("`r_stack.df` must have one row for each distance in `d`.", call. = FALSE)
  }
  if (isTRUE(validate)) {
    .surface_validate_continuous_values(
      values,
      metric = metric,
      context = "Surface texture metric"
    )
  }

  # Centered two-pass SQ with one weight buffer shared across columns.
  # Keep the R implementation below as the reference for other moments.
  if (identical(metric, "sq") &&
      (!identical(kernel, "expow") || (length(shape) == 1L && is.finite(shape)))) {
    out <- msr_surface_weighted_sq_cpp(d, values, sigma,
      if (identical(kernel, "expow")) shape else 1, kernel)
    return(stats::setNames(out, colnames(values)))
  }

  weights <- .msr_kernel_shape_weight(
    d = d,
    sigma = sigma,
    shape = if (identical(kernel, "expow")) shape else NULL,
    kernel = kernel
  )

  out <- vapply(
    seq_len(ncol(values)),
    function(j) .surface_weighted_metric(values[, j], weights, metric),
    numeric(1)
  )

  stats::setNames(out, colnames(values))
}


# Reuse centered moments only within one buffer, from the very same source
# column and exact scale/shape. Thus the distances and valid-cell mask are
# identical by construction; nothing is cached across points or evaluations.
.msr_shared_weighted_metrics <- function(d, cov_df, specs, covariates,
                                         sigma, shape, kernel, param_covariates,
                                         validate) {
  if (length(covariates) < 2L ||
      sum(specs$type == "surface" & specs$weighted, na.rm = TRUE) < 2L)
    return(numeric(0))
  selected <- specs[match(covariates, specs$covariate), , drop = FALSE]
  pending <- which(selected$type == "surface" & selected$weighted &
                     selected$metric %in% c("sa", "sq", "ssk", "sku"))
  out <- numeric(0)
  if (length(pending) < 2L) return(out)
  parameter <- match(selected$covariate, param_covariates)
  if (!anyDuplicated(unname(sigma[parameter[pending]]))) return(out)
  while (length(pending)) {
    i <- pending[1L]
    same <- pending[vapply(pending, function(j)
      identical(selected$source[i], selected$source[j]) &&
        identical(unname(sigma[[parameter[i]]]), unname(sigma[[parameter[j]]])) &&
        (is.null(shape) || identical(unname(shape[[parameter[i]]]),
                                     unname(shape[[parameter[j]]]))), TRUE)]
    pending <- setdiff(pending, same)
    if (length(same) < 2L) next
    values <- cov_df[, selected$source[i], drop = FALSE]
    sig <- sigma[[parameter[i]]]
    shp <- if (is.null(shape)) NULL else shape[[parameter[i]]]
    metrics <- selected$metric[same]
    if (length(unique(metrics)) == 1L) {
      answer <- rep(.surface_weighted_by_buffer(d, values, kernel, sig, shp,
                                                metrics[1L], validate)[[1L]], length(same))
    } else {
      validate_scalar_numeric(sig, "sigma", positive = TRUE)
      if (!length(d)) stop("`d` must contain at least one distance.", call. = FALSE)
      values <- as.numeric(values[, 1L])
      if (length(values) != length(d))
        stop("`r_stack.df` must have one row for each distance in `d`.", call. = FALSE)
      if (isTRUE(validate)) .surface_validate_continuous_values(values, metrics[1L])
      weights <- .msr_kernel_shape_weight(d, sig,
        if (identical(kernel, "expow")) shp else NULL, kernel)
      valid <- is.finite(values) & is.finite(weights) & weights > 0
      v <- values[valid]; w <- weights[valid]; s0 <- sum(w)
      answer <- rep(NA_real_, length(same))
      if (length(v) && is.finite(s0) && s0 > 0) {
        v <- v - v[[1L]]
        dev <- v - sum(w * v) / s0
        m2 <- sum(w * dev^2) / s0
        # Compute each requested statistic once; retain the scalar reference's
        # arithmetic order and centered powers rather than raw-moment subtraction.
        unique_metrics <- unique(metrics)
        result <- vapply(unique_metrics, function(metric) switch(metric,
          sa = sum(w * abs(dev)) / s0,
          sq = if (m2 <= 0) 0 else sqrt(m2),
          ssk = if (m2 <= 0) NA_real_ else (sum(w * dev^3) / s0) / m2^1.5,
          sku = if (m2 <= 0) NA_real_ else (sum(w * dev^4) / s0) / m2^2 - 3), 0)
        answer <- unname(result[match(metrics, unique_metrics)])
      }
    }
    out <- c(out, stats::setNames(answer, selected$covariate[same]))
  }
  out
}

# The match_buffer footprint: the cells of `template`, a grid centered on the
# origin, that share area with the sf::st_buffer() polygon of radius
# `buffer_radius` around the origin, as terra cell numbers. These are the
# cells exactextractr::exact_extract() returns for that polygon, and the
# grid engine of kernel_prep() finds the same cells without loading
# exactextractr. `crs` is the CRS of the projected raster.
.surface_buffer_cells <- function(template, buffer_radius,
                                  crs = terra::crs(template)) {
  center <- sf::st_sf(geometry = sf::st_sfc(sf::st_point(c(0, 0)),
    crs = if (nzchar(crs)) sf::st_crs(crs) else sf::NA_crs_))
  cells <- .surface_buffer_engine_cells(template, center, buffer_radius)
  if (is.null(cells)) {
    terra::values(template) <- 0
    polygon <- sf::st_buffer(center, dist = buffer_radius)
    cells <- as.integer(exactextractr::exact_extract(template, polygon,
      include_cell = TRUE, progress = FALSE)[[1L]]$cell)
  }
  cells
}

# The footprint from the grid engine (src/kernel_bins_fast.cpp), or NULL when
# exact_extract() must decide it. The engine applies where kernel_prep()
# would use it (.msr_fast_cells_ok()). It also needs every boundary cell to
# be clear of the polygon or to share more than a sliver of area with it. A
# cell that only touches the polygon, as when the radius is a half-multiple
# of the cell size, is returned or not depending on rounding in GEOS and
# exactextractr (.msr_fast_tied()), unless the cell size and radius are exact
# in binary, when both drop it.
.surface_buffer_engine_cells <- function(template, center, buffer_radius) {
  if (!.msr_fast_cells_ok(center, list(template))) return(NULL)
  e <- as.vector(terra::ext(template))
  cell_size <- terra::res(template)
  grid <- c(e[["xmin"]], e[["ymax"]], cell_size[[1]], cell_size[[2]],
            terra::nrow(template), terra::ncol(template))
  if (.msr_fast_tied(0, 0, grid, buffer_radius)) return(NULL)
  msr_fast_bins_cells_cpp(0, 0, grid, buffer_radius)
}

# Build the kernel weight matrix used to project a weighted surface metric. This
# mirrors the focal-window construction in `.msr_kernel_raster_one()`: a window
# sized using the historical one-dimensional `pct_wt` cutoff, filled with the
# distance-decay weights for the given kernel, sigma, and shape.
.surface_kernel_weight_matrix <- function(raster, sigma, shape, kernel, pct_wt,
                                          buffer_radius = NULL) {
  if (!is.null(buffer_radius)) {
    validate_scalar_numeric(buffer_radius, "buffer_radius", positive = TRUE)
    resolution <- terra::res(raster)
    if (!isTRUE(all.equal(resolution[1L], resolution[2L])))
      stop("Prepared-buffer projection requires square raster cells.", call. = FALSE)
    offsets <- seq.int(-ceiling(buffer_radius / resolution[1L]),
                       ceiling(buffer_radius / resolution[1L])) * resolution[1L]
    distance <- sqrt(outer(offsets^2, offsets^2, "+"))
    weights <- matrix(.msr_kernel_shape_weight(as.vector(distance), sigma, shape, kernel),
                       nrow(distance), ncol(distance))
    # kernel_prep() keeps every cell returned by polygon intersection, including
    # partial boundary cells. Reproduce its GEOS buffer and extraction footprint;
    # a center-distance circle would silently omit those weighted cells.
    half <- resolution[1L] / 2
    template <- terra::rast(nrows = length(offsets), ncols = length(offsets),
      xmin = min(offsets) - half, xmax = max(offsets) + half,
      ymin = min(offsets) - half, ymax = max(offsets) + half,
      crs = terra::crs(raster))
    cells <- .surface_buffer_cells(template, buffer_radius, terra::crs(raster))
    support <- rep(FALSE, length(weights))
    support[cells] <- TRUE
    support <- matrix(support, nrow(weights), ncol(weights), byrow = TRUE)
    weights[!support] <- 0
    return(weights)
  }
  mx <- kernel_dist(kernel = kernel, sigma = sigma, shape = shape, prob = pct_wt,
                    dimension = "1d")
  r_res <- terra::res(raster)[1]
  focal_d <- ceiling(mx / r_res) * 2
  if ((focal_d %% 2) == 0) {
    focal_d <- focal_d + 1
  }

  r_wt <- terra::rast(matrix(0, focal_d, focal_d))
  terra::crs(r_wt) <- terra::crs(raster)
  cntr_crd <- terra::xyFromCell(r_wt, ceiling(focal_d^2 / 2))
  cell_crds <- terra::crds(r_wt)
  d_vec <- fields::rdist(cntr_crd, cell_crds)[1, ] * r_res
  terra::values(r_wt) <- scale_type_r(d = d_vec,
                                      kernel = kernel,
                                      sigma = sigma,
                                      shape = shape,
                                      output = "wts")
  terra::as.matrix(r_wt, wide = TRUE)
}


# Raster-projection path for the weighted moments. `sq`, `ssk`, and `sku`
# decompose into weight-convolved power sums (S0 = sum of weights, S1..S4 =
# weighted power sums), centered on the global raster mean for numerical
# stability. `sa` again has no convolution form, so it reuses the compiled
# weighted focal pass with the kernel weight matrix.
.surface_weighted_raster_fft <- function(raster,
                                         kernel,
                                         sigma,
                                         shape,
                                         metric,
                                         pct_wt = 0.975,
                                         na.rm = TRUE,
                                         buffer_radius = NULL,
                                         convolve = fft_convolution) {
  metric <- match.arg(metric, c("sa", "sq", "ssk", "sku"))
  .landscape_validate_single_layer_raster(raster, "Surface")
  values <- terra::as.matrix(raster, wide = TRUE)
  .surface_validate_continuous_values(
    values,
    metric = metric,
    context = "Surface texture projection"
  )

  wt_mat <- .surface_kernel_weight_matrix(
    raster = raster,
    sigma = sigma,
    shape = shape,
    kernel = kernel,
    pct_wt = pct_wt,
    buffer_radius = buffer_radius
  )

  out <- terra::rast(raster)

  if (metric == "sa") {
    anchor <- mean(values, na.rm = TRUE)
    if (!is.finite(anchor)) anchor <- 0
    result <- surface_sa_focal_cpp(values - anchor, wt_mat)
    if (!is.null(buffer_radius)) result[is.na(values)] <- NA_real_
    terra::values(out) <- as.vector(t(result))
    names(out) <- paste0(names(raster), "_sa")
    return(out)
  }

  global_mean <- mean(values, na.rm = TRUE)
  if (!is.finite(global_mean)) {
    global_mean <- 0
  }
  centered <- values - global_mean
  valid <- matrix(as.numeric(!is.na(values)),
                  nrow = nrow(values),
                  ncol = ncol(values))
  z0 <- centered
  z0[is.na(z0)] <- 0

  s0 <- convolve(valid, wt_mat, fun = "sum", na.rm = na.rm)
  s1 <- convolve(z0, wt_mat, fun = "sum", na.rm = na.rm)
  s2 <- convolve(z0^2, wt_mat, fun = "sum", na.rm = na.rm)

  mu <- s1 / s0
  m2 <- s2 / s0 - mu^2
  m2[!is.finite(m2) | m2 < 0] <- 0

  if (metric == "sq") {
    result <- sqrt(m2)
  } else if (metric == "ssk") {
    s3 <- convolve(z0^3, wt_mat, fun = "sum", na.rm = na.rm)
    m3 <- s3 / s0 - 3 * mu * (s2 / s0) + 2 * mu^3
    result <- m3 / m2^1.5
  } else {
    s3 <- convolve(z0^3, wt_mat, fun = "sum", na.rm = na.rm)
    s4 <- convolve(z0^4, wt_mat, fun = "sum", na.rm = na.rm)
    m4 <- s4 / s0 - 4 * mu * (s3 / s0) + 6 * mu^2 * (s2 / s0) - 3 * mu^4
    result <- m4 / m2^2 - 3
  }

  if (metric == "sq") {
    # Weighted population spread is zero on constant support, unlike the
    # standardized higher moments. This matches point extraction in both modes.
    result[!is.finite(s0) | s0 <= 0] <- NA_real_
  } else result[!is.finite(s0) | s0 <= 0 | m2 <= 0] <- NA_real_
  result[!is.finite(result)] <- NA_real_
  if (!is.null(buffer_radius)) result[t(is.na(values))] <- NA_real_

  terra::values(out) <- as.vector(result)
  names(out) <- paste0(names(raster), "_", metric)
  out
}


# Projection dispatcher used by `.msr_scale_vars_raster()`. `sq` and the
# higher moments (`ssk`, `sku`) use FFT moment convolutions; `sdq` uses an FFT
# slope convolution; `sa` uses the compiled masked focal path.
.surface_metric_raster_fft <- function(raster, radius, metric, na.rm = TRUE,
                                     convolve = fft_convolution) {
  metric <- match.arg(metric, c("sa", "sq", "ssk", "sku", "sdq", "sdr"))
  validate_scalar_numeric(radius, "radius", positive = TRUE)
  validate_scalar_logical(na.rm, "na.rm")

  switch(
    metric,
    sq = .surface_sq_raster_fft(raster = raster, radius = radius, na.rm = na.rm, convolve = convolve),
    sa = .surface_sa_raster_cpp(raster = raster, radius = radius, na.rm = na.rm),
    ssk = .surface_moment_raster_fft(raster = raster, radius = radius,
                                     metric = "ssk", na.rm = na.rm, convolve = convolve),
    sku = .surface_moment_raster_fft(raster = raster, radius = radius,
                                     metric = "sku", na.rm = na.rm, convolve = convolve),
    sdq = .surface_sdq_raster_fft(raster = raster, radius = radius, na.rm = na.rm, convolve = convolve),
    sdr = .surface_sdr_raster_fft(raster = raster, radius = radius, na.rm = na.rm, convolve = convolve)
  )
}
