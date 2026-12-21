#' @title Prepare Kernel Inputs for Scale Optimization
#'
#' @description Extracts the raster cells around each survey point, records
#' the distance from the point to each cell, and computes a first set of
#' kernel-weighted covariates. Fit your starting model to those covariates,
#' then pass the model and the returned object to [multiScale_optim()]. This
#' is the first step of every `multiScaleR` workflow, shown in
#' `vignette("v01-quickstart", package = "multiScaleR")`.
#'
#' @param pts Survey point locations as a `SpatVector` (terra) or `sf` object,
#'   in a projected coordinate system whose units match `max_D`. Row names
#'   are kept as point IDs.
#' @param raster_stack A `SpatRaster` (terra) with one or more layers, on the
#'   same projection as `pts`. Without `scale_vars`, each layer becomes a
#'   covariate with the layer's name, so the names must match the model
#'   formula. Layer names cannot be `"x"`, which is reserved for internal
#'   coordinate data. The raster must cover a buffer of `max_D` around every
#'   point.
#' @param max_D Positive numeric scalar. Radius, in map units, of the circle
#'   around each point within which raster cells are extracted. It is also
#'   the upper bound of the sigma search, and kernels are cut off at this
#'   distance. Set it above the largest plausible scale of effect, at least
#'   about 3.3 times the largest plausible sigma for a Gaussian kernel. If an
#'   estimate comes back near `max_D`, increase it and run `kernel_prep()`
#'   again. See the section on choosing `max_D` in [multiScaleR-kernels].
#' @param kernel Character. Distance-weighting function used for every
#'   covariate: `"gaussian"` (default), `"exp"` (negative exponential),
#'   `"expow"` (exponential power, which also estimates a shape), or
#'   `"fixed"` (equal weight within a radius). The weight functions are given
#'   in [multiScaleR-kernels]. To compare kernels, run `kernel_prep()` once
#'   per kernel.
#' @param scale_vars Optional covariate specifications created with
#'   [msr_vars()]. Omit it to make each raster layer one kernel-weighted mean.
#'   Supply it to define derived covariates, such as a kernel mean and a
#'   landscape or surface metric from the same layer.
#' @param sigma Optional numeric vector of starting sigma values, in map
#'   units, one per covariate whose scale is estimated (one per raster layer
#'   when `scale_vars` is omitted). Default: `NULL`, which starts every sigma
#'   at `max_D / 2`. The default is recommended. These values set the
#'   covariates in `kernel_dat` and are not the starting values of
#'   [multiScale_optim()], which chooses its own.
#' @param shape Optional numeric vector of starting shape values for
#'   `kernel = "expow"`, with the same length as `sigma`. Default: `NULL`,
#'   which starts every shape at 2 (the Gaussian form). Ignored for other
#'   kernels.
#' @param projected Logical. Whether `pts` and `raster_stack` use projected
#'   (planar) coordinates. Only projected coordinates are supported, so
#'   `FALSE` is an error. Default: `TRUE`.
#' @param progress Logical. Show progress bars during extraction and weighting.
#'   Default: `FALSE`.
#' @param verbose Logical. Print status messages. Default: `TRUE`.
#' @param bin Logical. If `TRUE` (default), summarize each kernel mean's cell
#'   values into distance bins. [multiScale_optim()] then evaluates kernel
#'   means from the bins instead of every cell, which is much faster and no
#'   longer depends on `max_D`, at the cost of a negligible approximation.
#'   The analytic backends and [multiScale_bayes()] require it for kernel
#'   means. With the default `refit` backend it also bins kernel-weighted
#'   surface metrics (`surface_var(weighted = TRUE)` with `"sq"`, `"ssk"`, or
#'   `"sku"`): each cell's centered value powers are split between the two
#'   nearest distance nodes, which keeps their approximation as small as that
#'   of a binned kernel mean. Weighted `"sa"`, `kernel = "fixed"`, landscape
#'   metrics, and hard-radius surface metrics are never binned, and the
#'   analytic backends and [multiScale_bayes()] evaluate weighted surface
#'   metrics from every cell. `FALSE` forces exact cell-by-cell evaluation.
#' @param nbins Integer, at least 2. Number of equal-width distance bins when
#'   `bin = TRUE`. More bins increase accuracy and memory. The default
#'   (`256`) reproduces exact optimization results to several significant
#'   figures. Ignored when `bin = FALSE`.
#' @param store_cell_data Logical. If `TRUE` (default), the per-cell distances
#'   (`d_list`) and values (`raw_cov`) are kept. If `FALSE`, only the distance
#'   bins are kept, often shrinking the object by one to two orders of
#'   magnitude. This lean mode needs `bin = TRUE` and only kernel means. It
#'   also prepares the inputs faster and in much less memory, because each
#'   point's cells are binned as they are read instead of being stored first
#'   (see "Manage memory" below). With landscape or surface metrics, or
#'   `bin = FALSE`, the cell data are kept and a message says so. The bins
#'   suffice for optimization, [profile_sigma()], and the final refit.
#'   Cross-validation of a lean object also needs `bin_domain = "envelope"`.
#' @param bin_domain Character. Where the distance bins end when
#'   `bin = TRUE`. The default `"observed"` ends them at the largest cell
#'   distance found around any point. `"envelope"` ends them at `max_D` plus
#'   half a cell diagonal, the edges that [cross_validate()] uses, and also
#'   stores what a lean object needs to be cross-validated without its cells.
#'   See "Bin edges for cross-validation" below. Ignored when `bin = FALSE`.
#'
#' @return An object of class `multiScaleR_data`, a list. Its full structure
#' is described in [multiScaleR_data-class]. The parts you use directly:
#' * `kernel_dat`: data frame with one row per point and one column per
#'   covariate. Values are centered and scaled (mean 0, standard deviation 1)
#'   at the starting sigma. Combine it with your response data to fit the
#'   starting model.
#' * `scl_params`: list with the `mean` and `sd` used for that scaling, in
#'   the covariates' own units.
#' * `kernel`, `max_D`, `min_D`, and `scale_vars`: the settings passed on to
#'   [multiScale_optim()] and [kernel_scale.raster()].
#'
#' Printing the object reports the number of points and covariates, the
#' kernel, the number of cells extracted around the first point ("Number of
#' elements"), whether binning is on, the minimum distance (`min_D`, about one
#' cell width and the lower bound of the sigma search), the maximum distance
#' (`max_D`), and the unit conversion (distances are stored divided by
#' `max_D`).
#'
#' @details
#' # Prepare the points and rasters
#'
#' Points and rasters must share a defined, projected CRS. Every distance,
#' including `max_D` and any `sigma` you supply, is in the linear unit of
#' that projection, usually meters. Landscape and surface metrics also need
#' square cells. Row names of `pts` are kept throughout, so model data can be
#' joined back to the points.
#'
#' Each point's buffer is the circle of radius `max_D`, and every cell it
#' intersects is extracted, including partly covered boundary cells, which
#' keep their full kernel weight. Missing cells drop out of each weighted
#' mean, and the remaining weights renormalize.
#'
#' `kernel_prep()` finds each buffer's cells directly on the raster grid and
#' reads the raster in windows of about 64 MB (larger only when a single
#' buffer needs more). Each buffer is the 120-sided polygon that
#' `sf::st_buffer()` builds, and every cell that shares area with it is
#' included, so the cells, distances, and bins are those of an extraction
#' with `exactextractr`. When a cell only touches a buffer, as for a point at
#' a cell center with `max_D` a half-multiple of the cell size, rounding
#' decides whether it is included, so `kernel_prep()` then extracts the
#' buffers with `exactextractr`. This does not happen when the coordinates,
#' cell size, and `max_D` are exact in binary (whole numbers, for example),
#' because both methods then drop such cells. The full preparation returns
#' the same object, although the starting covariates can differ in the last
#' digits on some platforms.
#' This applies to point geometries in a projected CRS shared with the
#' raster. In other cases, or after `options(multiScaleR.fast_bins = FALSE)`,
#' `kernel_prep()` extracts the buffers with `exactextractr` in batches of 25
#' points, which takes several times longer.
#'
#' # Manage memory
#'
#' A larger `max_D` extracts more cells per point. Check the size of the
#' object and the memory needed for parallel optimization with
#' [estimate_multiscale_ram()]. When every covariate is a kernel mean,
#' `store_cell_data = FALSE` keeps only the bins.
#'
#' The full preparation stores every point's cells, so its memory grows with
#' the number of points times the cells per buffer. Lean mode instead adds
#' each point's cells to its bins as it reads them and never stores them.
#' Memory then depends on the number of points and bins rather than on the
#' number of cells, and preparation is faster still. The starting covariates
#' in `kernel_dat` agree with those of the full preparation to rounding error.
#' When lean mode cannot read the grid directly (see above), it extracts the
#' cells as the full preparation does and drops them after binning.
#'
#' # Bin edges for cross-validation
#'
#' The cross-validation functions ([cross_validate()] and its variants) rebuild
#' the distance bins inside every fold from the analysis points alone, with
#' edges from 0 to `max_D` plus half a cell diagonal. The default
#' `bin_domain = "observed"` ends the bins at the largest cell distance around
#' any point, so a fold needs the cell data and a lean object cannot be
#' cross-validated. With `bin_domain = "envelope"`, the bins use the
#' cross-validation edges and keep per-point distance sums, so a lean object
#' gives the same cross-validation results as one that keeps its cells.
#' Preparation stops if a cell lies outside the envelope. The extra summaries
#' add about 6% to the bins, and a fit from envelope bins differs slightly from
#' one from observed bins, so use one rule for every model you compare.
#' # Related preparation functions
#'
#' To assign each observation to a different annual raster while estimating
#' one pooled landscape relationship, use [kernel_prep_by_group()]. To
#' prepare inputs for `unmarked` models, see [prepare_unmarked_data()].
#'
#' @seealso [multiScale_optim()], [msr_vars()], [multiScaleR-kernels],
#'   [multiScaleR_data-class], [estimate_multiscale_ram()].
#'   `vignette("v02-user-guide", package = "multiScaleR")` explains each
#'   argument on a worked example.
#'
#' @examples
#' ## Survey points and a binary habitat raster bundled with the package
#' data("pts")
#' data("count_data")
#' hab <- terra::rast(system.file("extdata", "hab.tif",
#'                                package = "multiScaleR"))
#'
#' kernel_inputs <- kernel_prep(pts = pts,
#'                              raster_stack = hab,
#'                              max_D = 250,          # map units (meters)
#'                              kernel = "gaussian",
#'                              verbose = FALSE)
#' # 75 points, one covariate, cells within 250 m of each point
#' kernel_inputs
#'
#' # Standardized kernel-weighted habitat at the starting sigma (125 m)
#' head(kernel_inputs$kernel_dat)
#'
#' # Fit the starting model that multiScale_optim() will optimize
#' df <- data.frame(count_data["y"], kernel_inputs$kernel_dat)
#' mod <- glm(y ~ hab, family = poisson, data = df)
#'
#' ## Lean mode keeps only the distance bins
#' lean_inputs <- kernel_prep(pts = pts, raster_stack = hab, max_D = 250,
#'                            store_cell_data = FALSE, verbose = FALSE)
#' # Object sizes in megabytes
#' c(full = as.numeric(object.size(kernel_inputs)),
#'   lean = as.numeric(object.size(lean_inputs))) / 1e6
#' @rdname kernel_prep
#' @export
#' @importFrom terra nlyr
#' @importFrom sf st_as_sf st_buffer st_coordinates
#' @importFrom fields rdist
#' @importFrom utils setTxtProgressBar txtProgressBar
#' @importFrom Matrix as.matrix
#' @importFrom methods as

kernel_prep <- function(pts,
                        raster_stack,
                        max_D,
                        kernel = c('gaussian', 'exp', 'expow', 'fixed'),
                        scale_vars = NULL,
                        sigma = NULL,
                        shape = NULL,
                        projected = TRUE,
                        progress = FALSE,
                        verbose = TRUE,
                        bin = TRUE,
                        nbins = 256L,
                        store_cell_data = TRUE,
                        bin_domain = c("observed", "envelope")){
  unit_conv <- max_D

  kernel <- match.arg(kernel)
  bin_domain <- match.arg(bin_domain)
  validate_scalar_numeric(max_D, "max_D", positive = TRUE)
  validate_scalar_logical(projected, "projected")
  validate_scalar_logical(progress, "progress")
  validate_scalar_logical(verbose, "verbose")
  validate_scalar_logical(bin, "bin")
  validate_scalar_logical(store_cell_data, "store_cell_data")
  if (isTRUE(bin)) {
    validate_scalar_numeric(nbins, "nbins", integerish = TRUE, lower = 2)
  }

  if(!inherits(raster_stack, "SpatRaster")){
    stop('Raster layers must be provided as a `SpatRaster` object from `terra`')
  }
  validate_reserved_variable_names(names(raster_stack), "raster layer name")

  scale_vars <- .msr_validate_scale_vars(scale_vars = scale_vars,
                                         raster_stack = raster_stack,
                                         kernel = kernel)
  validate_reserved_variable_names(scale_vars$covariate, "derived covariate name")
  opt_scale_vars <- .msr_optimized_scale_vars(scale_vars)
  n_optimized <- nrow(opt_scale_vars)

  if (any(scale_vars$type %in% c("landscape", "surface"))) {
    raster_res <- terra::res(raster_stack)
    if (!isTRUE(all.equal(raster_res[[1]], raster_res[[2]]))) {
      stop("Landscape and surface metric variables require square raster cells.",
           call. = FALSE)
    }
  }

  if(is.null(sigma)){
    sigma <- rep(max_D/2, n_optimized) ## Need to set to minimum distance...no scale
    if(verbose && n_optimized > 0){
      cat(paste("\nNo sigma values provided...",
                "Creating necessary elements to optimize sigma\n", sep = '\n'))
    }
  }

  if(is.null(shape) & kernel == 'expow' & n_optimized > 0){
    shape <- rep(2, n_optimized) ## Need to set shape
    if(verbose){
      cat(paste("\nNo shape values provided...",
                "Creating necessary elements to optimize shape\n", sep = '\n'))
    }
  }


  if(length(sigma) != n_optimized){
    stop("Number of sigma values must equal the number of optimized covariates!!!")
  }
  if(n_optimized > 0){
    validate_numeric_vector(sigma,
                            "sigma",
                            length_ = n_optimized,
                            positive = TRUE)
  }

  if(kernel == 'expow' && n_optimized > 0){
    validate_numeric_vector(shape,
                            "shape",
                            length_ = n_optimized,
                            positive = TRUE)
  }

  # Bin edges: NULL keeps the observed-distance rule; otherwise the declared
  # extraction envelope that cross_validate() also uses (R/kernel_bins.R).
  envelope <- if (isTRUE(bin)) {
    .msr_prep_envelope(bin_domain, max_D, terra::res(raster_stack))
  } else {
    NULL
  }

  # Only projected coordinates are supported.
  if(isFALSE(projected)){
    stop("Currently, spatial points must be projected")
  } else { ## Projected points
    if (!any(grep(paste(c("SpatVector",
                          "sf"), collapse = "|"), class(pts))))
      stop("`pts` must be terra or sf class object")

    if(class(pts)[1] == "SpatVector"){
      pts <- st_as_sf(pts)
    }

    if(nrow(pts) == 0){
      stop("`pts` must contain at least one point.")
    }

    if(verbose){
      cat(paste0("\nExtracting values from raster layers...\n"))
    }

    # The lower bound of the sigma search is one cell width, as in
    # kernel_prep_by_group(). It used to be the distance between the first two
    # cells extracted for the first point. Those are neighbors in one row
    # unless the top row of that buffer holds a single cell, when the second
    # cell lies on the next row and min_D became several cells wide.
    min_D <- floor(terra::res(raster_stack)[1])

    n_pts <- dim(pts)[1]
    point_ids <- row.names(pts)
    if (is.null(point_ids) || length(point_ids) != n_pts ||
        anyNA(point_ids) || any(!nzchar(point_ids)) || anyDuplicated(point_ids)) {
      point_ids <- as.character(seq_len(n_pts))
    }

    # The fast engine finds each buffer's cells on the raster grid and gives
    # the same cells, distances, and bins as the extraction below, and
    # starting kernel means equal to rounding error, in a fraction of the
    # time (R/kernel_bins_fast.R).
    # Lean preparation of kernel means bins the cells as they are read and
    # never stores them; otherwise the engine also returns the cell data.
    fast <- NULL
    # The engine warns about a CRS on only one side as exact_extract() does.
    # If it then leaves the points to extraction (a tied buffer), that
    # warning is not repeated.
    crs_warned <- FALSE
    lean <- .msr_fast_bins_ok(pts, list(raster_stack), scale_vars, bin,
                              store_cell_data)
    if (lean || .msr_fast_cells_ok(pts, list(raster_stack))) {
      .msr_fast_crs_warning(pts, raster_stack)
      crs_warned <- TRUE
      kern <- scale_vars$type == "kernel"
      k_par <- match(scale_vars$covariate[kern], opt_scale_vars$covariate)
      fast <- .msr_fast_kernel_bins(
        xy = st_coordinates(pts), rasters = list(main = raster_stack),
        group = rep("main", n_pts), max_D = max_D,
        scale_vars = scale_vars[kern, , drop = FALSE],
        sigma = sigma[k_par] / unit_conv,
        shape = if (is.null(shape)) NULL else shape[k_par], kernel = kernel,
        nbins = if (isTRUE(bin)) nbins else 2L, point_ids = point_ids,
        progress = progress, envelope = envelope,
        keep_cells = !lean, need_cells = .msr_needs_cells(scale_vars)
      )
    }
    D <- fast$d_list
    cell_list <- fast$values

    if (is.null(fast)) {
      buff_poly <- st_buffer(pts,
                             dist = max_D)

      # Extract, convert, and compute distances in batches of points so the
      # full extraction table (values, x, y, coverage fraction, and cell for
      # every cell in every buffer) never sits in memory at once. Each point's
      # buffer is extracted independently, so results are identical to a
      # single call.
      n_pts_all <- dim(pts)[1]
      batch_size <- 25L
      batches <- split(seq_len(n_pts_all),
                       ceiling(seq_len(n_pts_all) / batch_size))
      need_cells <- .msr_needs_cells(scale_vars)
      single_layer <- nlyr(raster_stack) == 1
      cell_list <- vector("list", n_pts_all)
      D <- vector("list", n_pts_all)

      if(isTRUE(progress)){
        pb = txtProgressBar(min = 0,
                            max = n_pts_all,
                            initial = 0,
                            char = "*",
                            style = 3)
      }

      for (b in batches) {
        # Called through `::` so that exactextractr, and the raster and sp
        # packages it loads, load on first use rather than with multiScaleR.
        r_ext <- .msr_muffle_crs_warning(
          exactextractr::exact_extract(raster_stack,
                                       buff_poly[b, ],
                                       include_xy = T,
                                       include_cell = need_cells,
                                       progress = FALSE),
          crs_warned)
        for (j in seq_along(b)) {
          i <- b[j]
          df <- r_ext[[j]]
          if (single_layer) {
            c_names <- colnames(df)
            c_names[1] <- names(raster_stack)
            colnames(df) <- c_names
          }
          xy <- df[, c("x", "y")]
          cell_list[[i]] <- df_to_values(df)
          D[[i]] <- rdist(st_coordinates(pts[i,]), xy)[1,] / unit_conv
          r_ext[j] <- list(NULL)
        }
        rm(r_ext, df, xy)
        if(isTRUE(progress)){
          setTxtProgressBar(pb, max(b))
        }
      }
      if(isTRUE(progress)){
        close(pb)
      }
    }
  } ## End ifelse for projected points

  cov.w <- matrix(NA_real_,
                  nrow = n_pts,
                  ncol = nrow(scale_vars))
  colnames(cov.w) <- scale_vars$covariate
  rownames(cov.w) <- point_ids
  sigma <- sigma / unit_conv

  if (!is.null(D)) {
    names(D) <- point_ids
    names(cell_list) <- point_ids
  }

  # Covariates still evaluated cell by cell: all of them after extraction,
  # and those other than kernel means after the fast engine, which already
  # returned the starting kernel means.
  eval_covs <- scale_vars$covariate
  if (!is.null(fast)) {
    cov.w[, colnames(fast$cov)] <- fast$cov
    eval_covs <- setdiff(eval_covs, colnames(fast$cov))
  }
  if (length(eval_covs)) {
    # `sigma` and `shape` hold one value per optimized covariate; keep those
    # of the optimized covariates evaluated here.
    eval_par <- match(eval_covs[eval_covs %in% opt_scale_vars$covariate],
                      opt_scale_vars$covariate)
    eval_sigma <- sigma[eval_par]
    eval_shape <- if (is.null(shape)) NULL else shape[eval_par]
    resolution <- terra::res(raster_stack)[[1]]
    n_cols <- terra::ncol(raster_stack)

    if(isTRUE(progress)){
      cat(paste0("\nCalculating weights...\n"))


      pb = txtProgressBar(min = 0,
                          max = dim(pts)[1],
                          initial = 0,
                          char = "*",
                          style = 3)
    }
    for(i in seq_len(n_pts)){
      if(isTRUE(progress)){
        setTxtProgressBar(pb,i)
      }

      cov.w[i, eval_covs] <- .msr_eval_scale_vars(
        d = D[[i]],
        cov_df = cell_list[[i]],
        scale_vars = scale_vars,
        sigma = eval_sigma,
        shape = eval_shape,
        kernel = kernel,
        unit_conv = unit_conv,
        resolution = resolution,
        n_cols = n_cols,
        covariates = eval_covs
      )

    }
    if(isTRUE(progress)){
      close(pb)
    }
  }

  validate_covariates_before_scale(cov.w,
                                   context = "`kernel_prep()` covariates",
                                   scale_vars = scale_vars)
  scl_df <- scale(cov.w)
  kernel_dat <- as.data.frame(scl_df)

  # Precompute distance-binned summaries for kernel-type covariates so the
  # optimizer can evaluate kernel-weighted means in O(nbins) per point instead
  # of O(n_cells). See R/kernel_bins.R.
  binned <- NULL
  kernel_specs <- scale_vars[scale_vars$type == "kernel", , drop = FALSE]
  if (!is.null(fast)) {
    # The engine always bins; without `bin` the bins are not kept.
    if (isTRUE(bin)) binned <- fast$binned
  } else if (isTRUE(bin) && nrow(kernel_specs) > 0) {
    binned <- .msr_build_kernel_bins(
      d_list = D,
      value_list = cell_list,
      covariates = kernel_specs$covariate,
      sources = kernel_specs$source,
      nbins = nbins,
      point_ids = point_ids,
      envelope = envelope,
      start = if (is.null(envelope)) NULL else cov.w
    )
  }

  # Kernel-weighted surface moments (sq, ssk, sku) are linearly binned power
  # sums, so the optimizer evaluates them in O(nbins) as well. The cell data
  # stay stored for these covariates. See R/kernel_bins.R.
  surface_binned <- NULL
  if (isTRUE(bin)) {
    surface_binned <- .msr_build_surface_bins(
      d_list = D,
      value_list = cell_list,
      specs = .msr_surface_bin_specs(scale_vars, kernel),
      nbins = nbins,
      point_ids = point_ids
    )
  }

  # Cell-level data (`d_list`/`raw_cov`) can be dropped only when every
  # covariate is kernel-type (landscape metrics need the full per-cell spatial
  # detail) and binned summaries are available to drive the optimizer.
  has_landscape <- any(scale_vars$type == "landscape")
  drop_cells <- isFALSE(store_cell_data) && !is.null(binned) &&
    !has_landscape && all(scale_vars$type == "kernel")
  if (isFALSE(store_cell_data) && !drop_cells && verbose) {
    cat(paste0("\n`store_cell_data = FALSE` was ignored: cell-level data are ",
               "still required for this configuration.\n"))
  }

  out <- list(kernel_dat = kernel_dat,
              d_list = if (drop_cells) NULL else D,
              raw_cov = if (drop_cells) NULL else cell_list,
              kernel = kernel,
              shape = shape,
              min_D = min_D,
              max_D = max_D,
              n_covs = n_optimized,
              unit_conv = unit_conv,
              sigma = sigma,
              scale_vars = scale_vars,
              resolution = terra::res(raster_stack)[[1]],
              cell_size = terra::res(raster_stack),
              n_cols = terra::ncol(raster_stack),
              binned = binned,
              surface_binned = surface_binned,
              cell_data_stored = !drop_cells,
              scl_params = list(mean = attr(scl_df, "scaled:center"),
                                sd = attr(scl_df, "scaled:scale")))

  class(out) <- 'multiScaleR_data'
  return(out)
}

# Convert an extracted data frame to a compact per-point matrix of raster
# values. Dense storage is faster to weight (`scale_type()` evaluates it in
# vectorized R instead of via per-cell sparse random access) and avoids the
# repeated sparse-to-dense conversion in the landscape-metric C++ path. Sparse
# storage is smaller only when most cells are zero (e.g. low-prevalence binary
# rasters). We keep whichever representation is smaller per point, so memory is
# never worse than the previous sparse-only storage while continuous and
# categorical layers (the common cases) get the faster dense path. Raster cell
# ids are preserved as an attribute for the landscape edge/adjacency metrics;
# `scale_type()` and the landscape path dispatch on the stored type.
df_to_values <- function(df) {
  cells <- if ("cell" %in% names(df)) df$cell else NULL
  value_cols <- setdiff(names(df), c("x", "y", "cell", "coverage_fraction"))
  dense <- as.matrix(df[, value_cols, drop = FALSE])
  storage.mode(dense) <- "double"
  .msr_compact_values(dense, cells)
}

# Store one point's dense value matrix as df_to_values() does: sparse when
# that is smaller, with the raster cell numbers (`cells`) as an attribute.
# `nonzero` is the number of values that sparse storage would keep (nonzero or
# missing). Sparse storage needs at least 12 bytes per kept value (an 8-byte
# value and a 4-byte row index) against 8 bytes per dense value, plus more
# overhead, so the conversion is tried only when fewer than two thirds of the
# values are kept; otherwise it could not win the size comparison.
.msr_compact_values <- function(dense, cells = NULL, nonzero = NULL) {
  out <- dense
  if (is.null(nonzero)) nonzero <- sum(dense != 0 | is.na(dense))
  if (3 * nonzero < 2 * length(dense)) {
    sparse <- tryCatch(as(dense, "sparseMatrix"), error = function(e) NULL)
    if (!is.null(sparse) &&
        as.numeric(utils::object.size(sparse)) <
          as.numeric(utils::object.size(dense))) {
      out <- sparse
    }
  }
  if (!is.null(cells)) {
    attr(out, "cell") <- cells
  }
  out
}
