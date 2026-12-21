# Lean inputs prepared with bin_domain = "envelope" keep, for every point, its
# distance bins on the edges that cross-validation uses, its distance sums and
# cell counts by bin, and its unscaled starting kernel means. These tests pin
# CV from such lean inputs to CV from the cells (R/kernel_bins.R and
# .msr_cv_bins() in R/cross_validate.R).

# Lean and cell-level inputs come from different engines. On Windows they
# agree bit for bit, but on some platforms (Ubuntu in GitHub Actions) sums and
# distances differ in the last bits. Prepared data are compared to near machine
# precision. Fitted results carry those differences through each optimizer, so
# they are compared at 1e-6, without the SHA-256 fields that hash the numbers.
# Records of individual optimizer starts are left out as well: the per-start
# tables (`start_results`, field-fit `attempts`), the count of starts that
# passed the native audits (`eligible_starts`), and the message of the
# optimizer that reached the selected fit. On Ubuntu a secondary start can end
# with code 52 on one engine and 0 on the other, a start can pass or miss an
# audit threshold, and a different optimizer can reach the same optimum first,
# while the selected fit (`par`, `value`, `convergence`) and the CV scores
# agree.
lcv_unhashed <- function(x, optimizer = FALSE) {
  if (!is.list(x)) return(x)
  nm <- names(x)
  drop <- !is.null(nm) & (grepl("sha256$", nm) |
    nm %in% c("start_results", "attempts", "eligible_starts") |
    (optimizer & nm == "message"))
  if (any(drop)) x <- x[!drop]
  nm <- names(x)
  for (i in seq_along(x)) if (is.list(x[[i]]))
    x[[i]] <- lcv_unhashed(x[[i]], optimizer = identical(nm[i], "optimizer"))
  x
}
lcv_same_data <- function(object, expected, ...) {
  expect_equal(object, expected, tolerance = 1e-12, ...)
}
lcv_same_fit <- function(object, expected, ...) {
  expect_equal(lcv_unhashed(object), lcv_unhashed(expected), tolerance = 1e-6, ...)
}

# Two aligned maps, the second with missing cells. "cont" is continuous and
# "rare" a zero-heavy binary layer, which the cell-level path stores as a
# sparse matrix. Cells are 30 x 36 m, so the envelope adds half of a
# nonsquare cell diagonal to max_D.
lcv_maps <- function() {
  set.seed(42)
  r <- terra::rast(nrows = 40, ncols = 50, xmin = 1000, xmax = 2500,
                   ymin = 5000, ymax = 6440, crs = "EPSG:32617")
  base <- c(terra::setValues(r, runif(terra::ncell(r))),
            terra::setValues(r, as.numeric(runif(terra::ncell(r)) < 0.08)))
  names(base) <- c("cont", "rare")
  v <- terra::values(base)
  v[sample(nrow(v), 120), ] <- NA
  list(y1 = base, y2 = terra::setValues(base, v))
}

lcv_points <- function(n = 30) {
  set.seed(7)
  xy <- cbind(runif(n, 1010, 2490), runif(n, 5010, 6430))
  pts <- sf::st_as_sf(data.frame(x = xy[, 1], y = xy[, 2]),
                      coords = c("x", "y"), crs = "EPSG:32617")
  rownames(pts) <- sprintf("p%02d", seq_len(n))
  pts
}

# Evaluate `expr` with the cell-level extraction engine, which builds lean
# bins from extracted cells and then drops the cells.
lcv_extract <- function(expr) {
  op <- options(multiScaleR.fast_bins = FALSE)
  on.exit(options(op))
  expr
}

# Group preparations are memoized by their arguments and by the engine option
# that lcv_extract() sets, so tests that need the same preparation share it.
lcv_group_prep <- local({
  cache <- list()
  function(...) {
    key <- paste(deparse(list(..., fast_bins = getOption("multiScaleR.fast_bins"))),
                 collapse = "")
    if (is.null(cache[[key]])) {
      pts <- lcv_points()
      cache[[key]] <<- kernel_prep_by_group(pts, lcv_maps(),
        rep(c("y1", "y2"), length.out = nrow(pts)),
        max_D = 100, nbins = 16L, verbose = FALSE, ...)
    }
    cache[[key]]
  }
})

test_that("the default bin_domain leaves prepared objects unchanged", {
  rs <- lcv_maps()$y2
  pts <- lcv_points()
  # On CRAN: the lean object, built without stored cells.
  for (store in cran_values(c(TRUE, FALSE), FALSE)) {
    a <- kernel_prep(pts, rs, max_D = 100, nbins = 16L, store_cell_data = store,
                     verbose = FALSE)
    b <- kernel_prep(pts, rs, max_D = 100, nbins = 16L, store_cell_data = store,
                     verbose = FALSE, bin_domain = "observed")
    expect_identical(a, b)
    expect_identical(names(a$binned), c("bin_rep", "vsum", "csum", "covariates",
                                        "sources", "nbins", "n_points", "point_ids"))
  }
  expect_error(kernel_prep(pts, rs, max_D = 100, bin_domain = "cells", verbose = FALSE),
               "should be one of")
  # bin = FALSE builds no bins under either rule.
  expect_null(kernel_prep(pts, rs, max_D = 100, bin = FALSE, verbose = FALSE,
                          bin_domain = "envelope")$binned)
})

test_that("envelope bins use the CV edges in both engines, lean or full", {
  rs <- lcv_maps()$y2
  pts <- lcv_points()
  prep <- function(...) kernel_prep(pts, rs, max_D = 100, nbins = 16L, verbose = FALSE,
                                    bin_domain = "envelope", ...)
  full <- prep()
  lean <- prep(store_cell_data = FALSE)
  lean_x <- lcv_extract(prep(store_cell_data = FALSE))
  b <- full$binned

  # The edges are those every CV fold builds from max_D and the cell size.
  envelope <- .msr_bin_envelope(full$max_D, full$unit_conv, full$cell_size)
  expect_identical(b$domain, envelope$domain)
  expect_identical(b$breaks, .msr_envelope_breaks(envelope$domain, 16L))
  expect_equal(b$domain, (100 + sqrt(30^2 + 36^2) / 2) / 100, tolerance = 1e-14)

  # Every cell is counted once, missing values included, as bin_rep pools them.
  expect_identical(storage.mode(b$dcnt), "integer")
  expect_identical(dim(b$dsum), c(30L, 16L))
  expect_equal(rowSums(b$dcnt), lengths(full$d_list), ignore_attr = TRUE)
  expect_equal(rowSums(b$dsum), vapply(full$d_list, sum, 0), tolerance = 1e-12,
               ignore_attr = TRUE)
  expect_equal(b$bin_rep, colSums(b$dsum) / colSums(b$dcnt), tolerance = 1e-14)

  # The starting means are the unscaled starting covariates.
  unscaled <- sweep(sweep(as.matrix(full$kernel_dat), 2L, full$scl_params$sd, "*"),
                    2L, full$scl_params$mean, "+")
  expect_identical(colnames(b$start), c("cont", "rare"))
  expect_equal(b$start, unscaled, tolerance = 1e-12, ignore_attr = TRUE)

  # Lean objects carry the same bins. The fast engine agrees to rounding.
  lcv_same_data(lean_x$binned, b)
  exact <- c("covariates", "sources", "nbins", "n_points", "point_ids", "domain",
             "breaks", "csum", "dcnt")
  expect_identical(lean$binned[exact], b[exact])
  expect_identical(names(lean$binned), names(b))
  rounded <- c("bin_rep", "vsum", "dsum", "start")
  expect_equal(lean$binned[rounded], b[rounded], tolerance = 1e-12)

  # Only the bins change; the starting covariates do not depend on them.
  observed <- kernel_prep(pts, rs, max_D = 100, nbins = 16L, verbose = FALSE)
  expect_identical(full[setdiff(names(full), "binned")],
                   observed[setdiff(names(observed), "binned")])
  expect_false(identical(b$bin_rep, observed$binned$bin_rep))
  expect_output(print(lean), "declared extraction envelope")

  # Subsetting covariates keeps the starting means aligned with them.
  expect_identical(colnames(.msr_subset_binned(b, "rare")$start), "rare")
})

test_that("kernel_prep_by_group() records the same envelope bins", {
  full <- lcv_group_prep(bin_domain = "envelope")
  lean <- lcv_group_prep(bin_domain = "envelope", store_cell_data = FALSE)
  lean_x <- lcv_extract(lcv_group_prep(bin_domain = "envelope", store_cell_data = FALSE))
  b <- full$binned
  lcv_same_data(lean_x$binned, b)
  exact <- c("covariates", "sources", "nbins", "n_points", "point_ids", "domain",
             "breaks", "csum", "dcnt")
  expect_identical(lean$binned[exact], b[exact])
  rounded <- c("bin_rep", "vsum", "dsum", "start")
  expect_equal(lean$binned[rounded], b[rounded], tolerance = 1e-12)
  # The edges depend on the declared geometry only, not on the points or maps.
  single <- kernel_prep(lcv_points()[1:5, ], lcv_maps()$y1, max_D = 100, nbins = 16L,
                        verbose = FALSE, bin_domain = "envelope")
  expect_identical(single$binned$breaks, b$breaks)
})

test_that("a cell beyond the declared envelope stops preparation", {
  d <- list(a = c(0.2, 0.5, 1.2), b = c(0.1, 0.4))
  v <- list(a = matrix(c(1, 2, 3), ncol = 1L, dimnames = list(NULL, "x")),
            b = matrix(c(1, 2), ncol = 1L, dimnames = list(NULL, "x")))
  start <- matrix(1, nrow = 2L, ncol = 1L, dimnames = list(NULL, "x"))
  expect_error(.msr_build_kernel_bins(d, v, "x", "x", 8L, envelope = list(domain = 1),
                                      start = start),
               "beyond the declared extraction envelope")
  # Eight bins of width 1.5 / 8 = 0.1875: point a has cells in bins 2, 3, and
  # 7, and point b in bins 1 and 3.
  ok <- .msr_build_kernel_bins(d, v, "x", "x", 8L, envelope = list(domain = 1.5),
                               start = start)
  expect_identical(ok$dcnt, rbind(c(0L, 1L, 1L, 0L, 0L, 0L, 1L, 0L),
                                  c(1L, 0L, 1L, 0L, 0L, 0L, 0L, 0L)))
  expect_identical(ok$dsum, rbind(c(0, 0.2, 0.5, 0, 0, 0, 1.2, 0),
                                  c(0.1, 0, 0.4, 0, 0, 0, 0, 0)))
  expect_identical(ok$start, start)
  # The fast engine checks its geometry pass against the envelope.
  rs <- lcv_maps()$y1[["cont"]]
  pts <- lcv_points()
  specs <- .msr_validate_scale_vars(NULL, rs, "gaussian")
  expect_error(.msr_fast_kernel_bins(sf::st_coordinates(pts), list(main = rs),
                                     rep("main", nrow(pts)), 100, specs, 0.5, NULL,
                                     "gaussian", 8L, rownames(pts),
                                     envelope = list(domain = 0.9)),
               "beyond the declared extraction envelope")
})

test_that("lean folds rebuild the cell-level bins and starting values", {
  full <- lcv_group_prep()
  lean_x <- lcv_extract(lcv_group_prep(bin_domain = "envelope", store_cell_data = FALSE))
  lean <- lcv_group_prep(bin_domain = "envelope", store_cell_data = FALSE)
  ids <- rownames(full$kernel_dat)
  analysis <- ids[rep(c(TRUE, TRUE, FALSE), length.out = length(ids))]
  assessment <- setdiff(ids, analysis)
  covs <- c("rare", "cont")
  for (rows in list(analysis, rev(analysis))) {
    a <- .msr_cv_inputs(full, rows, covs)
    la <- .msr_cv_inputs(lean_x, rows, covs)
    lcv_same_data(la$binned, a$binned)
    lcv_same_data(.msr_cv_initial_values(la), .msr_cv_initial_values(a))
    expect_identical(la$raster_group, a$raster_group)
    b <- .msr_cv_inputs(full, assessment, covs, a$binned$cv_reference)
    lb <- .msr_cv_inputs(lean_x, assessment, covs, la$binned$cv_reference)
    lcv_same_data(lb$binned, b$binned)
    lcv_same_data(.msr_cv_initial_values(lb), .msr_cv_initial_values(b))
  }
  # The fast engine agrees to rounding.
  a <- .msr_cv_inputs(full, analysis, covs)
  la <- .msr_cv_inputs(lean, analysis, covs)
  expect_equal(la$binned, a$binned, tolerance = 1e-12)
  expect_equal(.msr_cv_initial_values(la), .msr_cv_initial_values(a), tolerance = 1e-12)
  # A frozen reference from other edges is refused.
  ref <- a$binned$cv_reference
  ref$domain <- ref$domain * 2
  expect_error(.msr_cv_inputs(lean, assessment, covs, ref),
               "Invalid frozen training bin reference")
})

test_that("lean training never reads full-preparation summaries or assessment rows", {
  lean <- lcv_extract(lcv_group_prep(bin_domain = "envelope", store_cell_data = FALSE))
  ids <- rownames(lean$kernel_dat)
  analysis <- ids[seq(1L, length(ids), by = 2L)]
  assessment <- setdiff(ids, analysis)
  covs <- c("cont", "rare")
  base <- .msr_cv_inputs(lean, analysis, covs)
  changed <- lean
  changed$kernel_dat[] <- 1e6
  changed$scl_params <- list(mean = c(cont = -1e9, rare = 4), sd = c(cont = 1e-3, rare = 9))
  changed$binned$bin_rep[] <- 1e-5
  held <- match(assessment, changed$binned$point_ids)
  for (nm in covs) {
    changed$binned$vsum[[nm]][held, ] <- changed$binned$vsum[[nm]][held, ] * 10 + 1
    changed$binned$csum[[nm]][held, ] <- changed$binned$csum[[nm]][held, ] + 1
  }
  changed$binned$dsum[held, ] <- changed$binned$dsum[held, ] * 0.7
  changed$binned$dcnt[held, ] <- changed$binned$dcnt[held, ] + 3L
  changed$binned$start[held, ] <- changed$binned$start[held, ] + 5
  alt <- .msr_cv_inputs(changed, analysis, covs)
  expect_identical(alt$binned, base$binned)
  expect_identical(.msr_cv_initial_values(alt), .msr_cv_initial_values(base))
  # Assessment bins keep the frozen training reference but use their own rows.
  held_bins <- .msr_cv_inputs(changed, assessment, covs, base$binned$cv_reference)
  expect_identical(held_bins$binned$bin_rep, base$binned$bin_rep)
  expect_false(identical(held_bins$binned$vsum,
                         .msr_cv_inputs(lean, assessment, covs,
                                        base$binned$cv_reference)$binned$vsum))
})

test_that("CV names the remedy for lean inputs it cannot use", {
  pts <- lcv_points()
  rs <- lcv_maps()$y1
  observed <- kernel_prep(pts, rs, max_D = 100, nbins = 16L, store_cell_data = FALSE,
                          verbose = FALSE)
  envelope <- kernel_prep(pts, rs, max_D = 100, nbins = 16L, store_cell_data = FALSE,
                          verbose = FALSE, bin_domain = "envelope")
  set.seed(3)
  dat <- data.frame(y = rpois(30, 3), g = rep(c("a", "b"), 15), observed$kernel_dat)
  ids <- rownames(dat)
  folds <- list(a = list(analysis = ids[1:20], assessment = ids[21:30]))
  fix <- "bin_domain = \"envelope\""
  expect_error(cross_validate(y ~ cont, dat, observed, folds, family = "poisson"),
               fix, fixed = TRUE)
  expect_error(cross_validate(y ~ cont, dat, observed, folds, family = "nbinom2"),
               fix, fixed = TRUE)
  expect_error(cross_validate_bayes(y ~ cont, dat, observed, folds, family = "poisson",
                                    method = "laplace"),
               "or set bin_reference = 'fixed'", fixed = TRUE)
  expect_error(cross_validate(y ~ cont, dat, envelope, folds, family = "poisson",
                              backend = "refit",
                              optim_args = list(radius_grid = list(cont = c(40, 80)))),
               "radius_grid profiles hard radii")
  # Damaged or mismatched envelope bins are treated as unusable lean inputs.
  damaged <- envelope
  damaged$binned$dcnt <- NULL
  expect_error(cross_validate(y ~ cont, dat, damaged, folds, family = "poisson"),
               fix, fixed = TRUE)
  moved <- envelope
  moved$max_D <- 120
  expect_error(cross_validate(y ~ cont, dat, moved, folds, family = "poisson"),
               fix, fixed = TRUE)
  # The mixed, field, and choice CV functions make the same two checks first,
  # before they look at the formula, coordinates, or choice sets.
  radius <- list(radius_grid = list(cont = c(40, 80)))
  expect_error(cross_validate_mixed(y ~ cont + (1 | g), dat, folds, kernel_inputs = observed),
               fix, fixed = TRUE)
  expect_error(cross_validate_mixed(y ~ cont + (1 | g), dat, folds, kernel_inputs = damaged),
               fix, fixed = TRUE)
  expect_error(cross_validate_mixed(y ~ cont + (1 | g), dat, folds, kernel_inputs = envelope,
                                    optim_args = radius),
               "radius_grid profiles hard radii")
  expect_error(cross_validate_field(y ~ cont, dat, folds = folds, audit_dir = tempdir(),
                                    kernel_inputs = observed),
               fix, fixed = TRUE)
  expect_error(cross_validate_field(y ~ cont, dat, folds = folds, audit_dir = tempdir(),
                                    kernel_inputs = envelope, optim_args = radius),
               "radius_grid profiles hard radii")
  expect_error(cross_validate_clogit(y ~ cont, dat, folds, kernel_inputs = observed),
               fix, fixed = TRUE)
  expect_error(cross_validate_clogit(y ~ cont, dat, folds, kernel_inputs = envelope,
                                     backend = "refit", optim_args = radius),
               "radius_grid profiles hard radii")
})

# End-to-end fold fits, skipped on CRAN to keep the check within its time
# limit. Lean inputs from the extraction engine must give identical results;
# the fast engine's starting means agree with the cells to rounding, so its
# results are compared with a tolerance.
lcv_cv_fixture <- function() {
  rs <- sim_rast(dim = 60, resolution = 10, user_seed = 11)[[c("bin1", "cont1")]]
  sim <- sim_dat(alpha = 0.5, beta = c(0.6, -0.4), kernel = "gaussian",
                 sigma = c(60, 90), type = "count", n_points = 40, raster_stack = rs,
                 max_D = 250, user_seed = 11)
  prep <- function(...) kernel_prep(pts = sim$pts, raster_stack = rs, max_D = 250,
                                    nbins = 32L, verbose = FALSE, ...)
  full <- prep()
  lean_x <- lcv_extract(prep(store_cell_data = FALSE, bin_domain = "envelope"))
  lean <- prep(store_cell_data = FALSE, bin_domain = "envelope")
  dat <- data.frame(count = sim$obs, full$kernel_dat)
  dat$present <- as.integer(dat$count > stats::median(dat$count))
  dat$log_count <- log1p(dat$count)
  dat$positive <- dat$count + 0.5
  ids <- rownames(dat)
  folds <- grouped_cv_folds(rep(1:2, length.out = nrow(dat)), k = 2, ids = ids)
  # The scaled kernel means at the simulated scales, the points, and their
  # coordinates build the responses and inputs of the mixed and field tests.
  xy <- sf::st_coordinates(sim$pts)
  rownames(xy) <- ids
  list(full = full, lean_x = lean_x, lean = lean, dat = dat, folds = folds,
       truth = sim$df[c("bin1", "cont1")], xy = xy, pts = sim$pts, rs = rs)
}

# Everything a CV result reports except wall-clock time.
lcv_cv_record <- function(x) {
  training <- lapply(x$training, function(f) {
    if (is.data.frame(f$start_results))
      f$start_results <- f$start_results[setdiff(names(f$start_results), "seconds")]
    f
  })
  keep <- intersect(c("predictions", "metrics", "fold_results", "summary", "complete",
                      "assessment_counts", "errors", "distribution", "settings"), names(x))
  c(x[keep], list(training = training))
}

test_that("cross_validate() on lean envelope inputs equals CV from the cells", {
  skip_on_cran()
  z <- lcv_cv_fixture()
  cases <- list(
    gaussian = list(log_count ~ bin1 + cont1, "gaussian", "profile_glm"),
    poisson = list(count ~ bin1 + cont1, "poisson", "profile_glm"),
    binomial = list(present ~ bin1 + cont1, "binomial", "profile_glm"),
    refit = list(count ~ bin1 + cont1, "poisson", "refit"),
    nb2 = list(count ~ bin1 + cont1, "nbinom2", "profile_glm"),
    nb2_joint = list(count ~ bin1 + cont1, "nbinom2", "joint_nb2"),
    gamma = list(positive ~ bin1 + cont1, "Gamma", "refit"))
  run <- function(case, inputs) msr_quiet_incomplete(suppressWarnings(cross_validate(
    case[[1]], z$dat, inputs, z$folds, family = case[[2]], backend = case[[3]])))
  scored <- 0L
  for (name in names(cases)) {
    full <- run(cases[[name]], z$full)
    lean_x <- run(cases[[name]], z$lean_x)
    lcv_same_fit(lcv_cv_record(lean_x), lcv_cv_record(full), info = name)
    scored <- scored + sum(full$fold_results$status == "scored")
  }
  # Most folds must be scored, so the comparison covers fitted results.
  expect_gte(scored, 10L)
  for (name in c("poisson", "nb2_joint")) {
    full <- run(cases[[name]], z$full)
    lean <- run(cases[[name]], z$lean)
    expect_equal(lean$predictions, full$predictions, tolerance = 1e-6, info = name)
    expect_equal(lean$summary, full$summary, tolerance = 1e-6, info = name)
  }
})

test_that("cross_validate_bayes() on lean envelope inputs equals CV from the cells", {
  skip_on_cran()
  skip_if_not_installed("RTMB")
  z <- lcv_cv_fixture()
  run <- function(inputs) msr_quiet_incomplete(suppressWarnings(cross_validate_bayes(
    count ~ bin1 + cont1, z$dat, inputs, z$folds, family = "poisson",
    method = "laplace", seed = 1)))
  full <- run(z$full)
  lean_x <- run(z$lean_x)
  keep <- c("predictions", "joint_scores", "fold_results", "summary", "errors")
  lcv_same_fit(lean_x[keep], full[keep])
  lcv_same_data(lapply(lean_x$training, `[[`, "bin_reference"),
                   lapply(full$training, `[[`, "bin_reference"))
  expect_identical(lean_x$settings$bin_reference, "training")
})

# Everything a mixed, field, or choice CV result reports except wall-clock
# time, the field audit file paths, the call, and kept fits (which hold each
# fold's inputs, with or without their cells).
lcv_model_record <- function(x) {
  x$training <- lapply(x$training, function(f) {
    if (is.data.frame(f$start_results))
      f$start_results <- f$start_results[setdiff(names(f$start_results), "seconds")]
    f
  })
  x$diagnostics <- lapply(x$diagnostics, function(d) {
    if (is.list(d) && !is.null(d$attempts)) {
      d$audit_file <- NULL
      d$attempts <- lapply(d$attempts, function(a) {
        a[c("construction_optimization_seconds", "covariance_seconds")] <- NULL
        a
      })
    }
    d
  })
  x[setdiff(names(x), c("call", "fits"))]
}

test_that("cross_validate_mixed() on lean envelope inputs equals CV from the cells", {
  skip_on_cran()
  skip_if_not_installed("glmmTMB")
  z <- lcv_cv_fixture()
  # Ten sites of four points, each site with its own baseline. Whole sites
  # are held out, so every prediction is for a new site.
  set.seed(21)
  site <- factor(sprintf("s%02d", rep(1:10, each = 4)))
  d <- data.frame(site = site, row.names = rownames(z$dat))
  d$y <- 0.5 + 0.6 * z$truth$bin1 - 0.4 * z$truth$cont1 +
    stats::rnorm(10, sd = 0.6)[site] + stats::rnorm(nrow(d), sd = 0.3)
  folds <- grouped_cv_folds(d$site, k = 2, ids = rownames(d))
  form <- y ~ bin1 + cont1 + (1 | site)
  run <- function(inputs) msr_quiet_incomplete(suppressWarnings(cross_validate_mixed(
    form, d, folds, kernel_inputs = inputs)))
  full <- run(z$full)
  lean_x <- run(z$lean_x)
  # Both folds must be scored, so the comparison covers fitted results.
  expect_true(full$complete, info = paste(unlist(full$errors), collapse = " "))
  lcv_same_fit(lcv_model_record(lean_x), lcv_model_record(full))
  expect_false(is.null(lean_x$training[[1]]$bin_reference))
})

test_that("cross_validate_field() on lean envelope inputs equals CV from the cells", {
  skip_on_cran()
  skip_if_not_installed("glmmTMB")
  skip_if_not_installed("TMB")
  z <- lcv_cv_fixture()
  # Each of the 40 locations is surveyed three times. Repeated surveys share
  # one field value, which separates the field from the observation noise, so
  # both declared starts of the Gaussian field fit agree.
  visit <- rep(seq_len(nrow(z$xy)), each = 3)
  prep <- function(...) kernel_prep(pts = z$pts[visit, ], raster_stack = z$rs, max_D = 250,
                                    nbins = 32L, verbose = FALSE, ...)
  full <- prep()
  lean_x <- lcv_extract(prep(store_cell_data = FALSE, bin_domain = "envelope"))
  ids <- rownames(full$kernel_dat)
  xy <- z$xy[visit, ]
  rownames(xy) <- ids
  set.seed(23)
  covariance <- 0.5^2 * exp(-as.matrix(stats::dist(z$xy)) / 120)
  field <- drop(t(chol(covariance + diag(1e-8, nrow(z$xy)))) %*% stats::rnorm(nrow(z$xy)))
  set.seed(24)
  d <- data.frame(y = 1 + 0.6 * z$truth$bin1[visit] - 0.4 * z$truth$cont1[visit] +
                    field[visit] + stats::rnorm(length(visit), sd = 0.2), row.names = ids)
  folds <- spatial_cv_folds(xy, block_size = 200, k = 2, crs = "EPSG:32617", ids = ids,
                            group = visit)[1]
  # The field recipe hash serializes the formula's environment, so give the
  # formula one whose contents do not change between the two runs.
  form <- y ~ bin1
  environment(form) <- new.env(parent = globalenv())
  run <- function(inputs) msr_quiet_incomplete(suppressWarnings(cross_validate_field(
    form, d, xy, folds, audit_dir = gdr_test_audit_path("lean-field-cv-"),
    crs = "EPSG:32617", kernel_inputs = inputs,
    optim_args = list(start_strategy = "single"))))
  full_cv <- run(full)
  lean_cv <- run(lean_x)
  expect_true(full_cv$complete, info = paste(unlist(full_cv$errors), collapse = " "))
  # The integrity hash also covers the wall-clock times and audit paths, so it
  # differs between any two runs. Each result's hash matches its own records.
  record <- function(x) {
    x <- lcv_model_record(x)
    x$integrity_sha256 <- NULL
    x
  }
  lcv_same_fit(record(lean_cv), record(full_cv))
  for (x in list(full_cv, lean_cv))
    expect_identical(x$integrity_sha256, .msr_gdr_hash(.msr_field_cv_payload(x)))
  expect_gt(lean_cv$training[[1]]$refits, 0L)
})

# Thirty choice sets of three alternatives on a larger map. The used
# alternative has the largest utility plus Gumbel noise, as the conditional
# logit assumes.
lcv_choice_fixture <- function() {
  rs <- sim_rast(dim = 80, resolution = 10, user_seed = 12)[[c("bin1", "cont1")]]
  sim <- sim_dat(alpha = 0, beta = c(1, -1), kernel = "gaussian", sigma = c(60, 90),
                 type = "count", n_points = 90, raster_stack = rs, max_D = 250,
                 user_seed = 12)
  prep <- function(...) kernel_prep(pts = sim$pts, raster_stack = rs, max_D = 250,
                                    nbins = 32L, verbose = FALSE, ...)
  full <- prep()
  lean_x <- lcv_extract(prep(store_cell_data = FALSE, bin_domain = "envelope"))
  ids <- rownames(full$kernel_dat)
  set.seed(22)
  step <- rep(1:30, each = 3)
  utility <- 1.5 * sim$df$bin1 - sim$df$cont1 - log(-log(stats::runif(length(step))))
  used <- as.numeric(stats::ave(utility, step, FUN = function(u) u == max(u)))
  list(full = full, lean_x = lean_x,
       choices = data.frame(step = step, used = used, row.names = ids),
       folds = grouped_cv_folds(step, k = 2, ids = ids))
}

test_that("cross_validate_clogit() on lean envelope inputs equals CV from the cells", {
  skip_on_cran()
  skip_if_not_installed("survival")
  z <- lcv_choice_fixture()
  for (backend in c("conditional_logit", "refit")) {
    run <- function(inputs) msr_quiet_incomplete(suppressWarnings(cross_validate_clogit(
      used ~ bin1 + cont1 + strata(step), z$choices, z$folds, kernel_inputs = inputs,
      backend = backend, keep_selection = TRUE)))
    full <- run(z$full)
    lean_x <- run(z$lean_x)
    expect_true(full$complete, info = paste(backend, unlist(full$errors)))
    lcv_same_fit(lcv_model_record(lean_x), lcv_model_record(full), info = backend)
  }
})
