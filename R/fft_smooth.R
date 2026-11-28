#' @title Fast Fourier Transformation
#' @description Kernel smoothing with fft
#' @param x A matrix of the raster layer
#' @param kernel A weight matrix for the smoothing
#' @param fun Either "mean" or "sum"
#' @param na.rm Logical; should NA values be removed from mean calculation?
#'
#' @return A matrix
#' @rdname fft_convolution
#' @noRd
#' @importFrom stats fft

fft_convolution <- function(x, kernel, fun = "mean", na.rm = TRUE) {
  x <- x_mat <- as.matrix(x)

  if (!is.matrix(x) && !is.data.frame(x)) {
    stop("'x' must be a matrix or data frame")
  }
  if (!is.matrix(kernel)) {
    stop("'kernel' must be a matrix")
  }
  if (!is.numeric(x) || !is.numeric(kernel)) {
    stop("'x' and 'kernel' must be numeric")
  }
  if (!(fun %in% c("mean", "sum"))) {
    stop("'fun' must be either 'mean' or 'sum'")
  }

  nr_x <- nrow(x_mat)
  nc_x <- ncol(x_mat)
  nr_k <- nrow(kernel)
  nc_k <- ncol(kernel)

  row_off <- floor(nr_k / 2)
  col_off <- floor(nc_k / 2)

  i1 <- row_off + 1
  i2 <- row_off + nr_x
  j1 <- col_off + 1
  j2 <- col_off + nc_x

  # Zero-pad to at least the size of the full linear convolution. A dimension
  # with a large prime factor is rounded up further (see .msr_fft_length()).
  # The extra zeros lie beyond the linear convolution, so the cropped result
  # is unchanged.
  nr <- .msr_fft_length(nr_x + nr_k - 1)
  nc <- .msr_fft_length(nc_x + nc_k - 1)

  x_na_mask <- is.na(x_mat)
  if (any(x_na_mask)) {
    x_mat[x_na_mask] <- 0
  }
  k_sum <- sum(kernel)
  if (fun == "mean" && k_sum == 0) {
    stop("Sum of kernel is zero; cannot normalize by mean.")
  }

  pad_k <- matrix(0, nr, nc)
  pad_k[1:nr_k, 1:nc_k] <- kernel
  fft_k <- fft(pad_k)

  if (fun == "mean" && na.rm) {
    # Weighted mean over the finite cells of each window, including at raster
    # edges. Both sums come from one complex transform: the real part carries
    # the values and the imaginary part the finite-cell indicator. The kernel
    # is real, so the inverse transform returns the weighted value sum as its
    # real part and the weight sum as its imaginary part. Values are first
    # centered and scaled to the range of the indicator, which keeps the
    # rounding error of the weight sum small for rasters with large values:
    # mean = center + spread * sum(w * z) / sum(w), with z the scaled values.
    out <- matrix(NA_real_, nr_x, nc_x)
    finite <- !x_na_mask & is.finite(x_mat)
    if (any(!x_na_mask)) {
      center <- if (any(finite)) mean(x_mat[finite]) else 0
      spread <- if (any(finite)) max(abs(x_mat[finite] - center)) else 1
      if (!is.finite(spread) || spread == 0) spread <- 1
      z <- (x_mat - center) / spread
      z[x_na_mask] <- 0
      pad <- matrix(0 + 0i, nr, nc)
      pad[1:nr_x, 1:nc_x] <- complex(real = z, imaginary = !x_na_mask)
      conv <- fft(fft(pad) * fft_k, inverse = TRUE)[i1:i2, j1:j2, drop = FALSE] /
        (nr * nc)
      weight <- Im(conv)
      out <- center + spread * Re(conv) / weight
      out[weight <= 0] <- NA_real_
    }
    out[x_na_mask] <- NA_real_
    return(t(out))
  }

  # Sums, and means without missing-value removal.
  pad_x <- matrix(0, nr, nc)
  pad_x[1:nr_x, 1:nc_x] <- x_mat
  conv_crop <- Re(fft(fft(pad_x) * fft_k, inverse = TRUE))[i1:i2, j1:j2, drop = FALSE] /
    (nr * nc)
  if (fun == "mean") {
    conv_crop <- conv_crop / k_sum
  }
  if (!na.rm) {
    # Keep only complete windows: count the finite cells under the kernel's
    # nonzero support, including beyond the raster edge.
    pad_valid <- matrix(0, nr, nc)
    pad_valid[1:nr_x, 1:nc_x] <- !x_na_mask
    support <- matrix(0, nr, nc)
    support[1:nr_k, 1:nc_k] <- kernel != 0
    count_full <- Re(fft(fft(pad_valid) * fft(support), inverse = TRUE)) / (nr * nc)
    # This convolution counts cells, so its exact values are integers.
    complete <- round(count_full[i1:i2, j1:j2, drop = FALSE]) == sum(kernel != 0)
    conv_crop[!complete] <- NA_real_
  }

  conv_crop[x_na_mask] <- NA_real_

  t(conv_crop)
}

# Length to which fft_convolution() pads a dimension of linear-convolution
# length n. stats::fft() handles small prime factors efficiently but slows
# sharply when the length has a large prime factor: a 2017 x 2017 transform
# took 4.2 s against 0.33 s at 2025 x 2025. In timings of 77 lengths from 400
# to 3000, rounding up to the next length whose only prime factors are 2, 3,
# and 5 paid off when the largest prime factor exceeded 100 (median 3.7 times
# faster), while rounding up lengths with only smaller factors added cells
# without saving time. This rule came within 2% of the faster choice summed
# over all 77 lengths.
.msr_fft_length <- function(n) {
  if (.msr_largest_prime_factor(n) > 100) stats::nextn(n) else n
}

# Largest prime factor of a positive whole number, by trial division.
.msr_largest_prime_factor <- function(n) {
  n <- as.numeric(n)
  p <- 2
  largest <- 1
  while (n > 1 && p * p <= n) {
    if (n %% p == 0) {
      largest <- p
      n <- n / p
    } else {
      p <- p + 1
    }
  }
  if (n > 1) n else largest
}

# terra::focal() refuses a window more than twice the raster in either
# dimension and reports "[focal] nrow(w) > 2 * nrow(x)". Stop before the call
# with a message that names the sizes and points to fft = TRUE, whose padded
# convolution accepts any window size. `x` is a matrix or a SpatRaster.
.msr_check_focal_window <- function(w, x) {
  if (nrow(w) > 2 * nrow(x) || ncol(w) > 2 * ncol(x))
    stop(sprintf(paste0(
      "The kernel window (%d x %d cells) is more than twice the size of the ",
      "raster (%d x %d cells), which the direct focal path (fft = FALSE) ",
      "cannot use. Use fft = TRUE (the default), which accepts any window size."),
      nrow(w), ncol(w), nrow(x), ncol(x)), call. = FALSE)
  invisible(TRUE)
}

# Direct sum counterpart with the same transposed output and zero padding as
# fft_convolution(). Reverse the stencil because focal uses correlation, while
# FFT uses convolution. This matters for directional adjacency/edge kernels.
.msr_focal_convolution <- function(x, kernel, fun = "sum", na.rm = TRUE) {
  if (!identical(fun, "sum"))
    stop("Direct metric convolution supports sums only.", call. = FALSE)
  x <- as.matrix(x)
  if (!any(kernel != 0)) {
    result <- matrix(0, nrow(x), ncol(x))
  } else {
    weights <- kernel[nrow(kernel):1L, ncol(kernel):1L, drop = FALSE]
    weights[weights == 0] <- NA_real_
    .msr_check_focal_window(weights, x)
    result <- terra::as.matrix(terra::focal(terra::rast(x), w = weights,
      fun = "sum", na.rm = na.rm, fillvalue = if (na.rm) 0 else NA_real_,
      expand = FALSE), wide = TRUE)
  }
  result[is.na(x)] <- NA_real_
  t(result)
}
