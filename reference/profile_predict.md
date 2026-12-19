# Confidence Limits That Include Scale Uncertainty

Computes confidence limits for the expected response, or the linear
predictor, that let the kernel scales (sigma) vary over every value the
data support, along with the regression coefficients. The limits from
`predict(fit, uncertainty = "conditional")` treat the estimated scales
as known, so they are too narrow when the scale of effect is uncertain.
This function is experimental, and its arguments and output may change.

## Usage

``` r
profile_predict(
  object,
  newdata = NULL,
  kernel_inputs = NULL,
  profile = NULL,
  scales = c("auto", "grid", "univariate"),
  level = 0.95,
  type = c("response", "link"),
  grid_points = NULL,
  n_cores = NULL,
  max_vectors = NULL,
  raster_args = list(),
  verbose = TRUE,
  ...
)
```

## Arguments

- object:

  A fitted `multiScaleR` object from
  [`multiScale_optim()`](https://wpeterman.github.io/multiScaleR/reference/multiScale_optim.md)
  with the default `"refit"` backend or the `"profile_glm"` or
  `"joint_nb2"` backend. Fits from the `"conditional_logit"` and
  `"joint_mixed"` backends, results of
  [`multiScale_joint()`](https://wpeterman.github.io/multiScaleR/reference/multiScale_joint.md),
  Bayesian fits from
  [`multiScale_bayes()`](https://wpeterman.github.io/multiScaleR/reference/multiScale_bayes.md),
  `unmarked` models, and quasi families (which have no likelihood) are
  refused with a message that says why.

- newdata:

  Where to predict. One of:

  - `NULL` (the default), with `kernel_inputs = NULL`, for the rows used
    to fit the model.

  - A data frame of new rows, supplied together with `kernel_inputs`,
    under the rules of
    [`predict.multiScaleR()`](https://wpeterman.github.io/multiScaleR/reference/predict.multiScaleR.md):
    it holds every non-spatial variable in the model formula, and its
    row names match the point IDs in `kernel_inputs`.

  - A `SpatRaster` of the source layers, the layers you would pass to
    [`kernel_scale.raster()`](https://wpeterman.github.io/multiScaleR/reference/kernel_scale.raster.md)
    rather than its output, to map every cell. See "Predict across a
    raster".

- kernel_inputs:

  A `multiScaleR_data` object from
  [`kernel_prep()`](https://wpeterman.github.io/multiScaleR/reference/kernel_prep.md)
  for the points in `newdata`, prepared with the fitted kernel,
  covariates, and `max_D` (and `bin = TRUE` for the analytic backends).
  Leave it `NULL` for the fitted rows or a raster. Default `NULL`.

- profile:

  Optional `sigma_profile` object from
  [`profile_sigma()`](https://wpeterman.github.io/multiScaleR/reference/profile_sigma.md)
  with `method = "profile"`, computed from the same fit at the same
  `level`. Supply it to reuse a profile you already have. With the
  default `NULL`, the function computes
  `profile_sigma(object, method = "profile", refine = TRUE, level = level)`.
  Leave it `NULL` for a fit with a hard-radius covariate (see "Hard
  radii").

- scales:

  Character. Which sigma vectors to search. `"auto"` (the default) uses
  `"grid"` for one or two smooth scales and `"univariate"` for three or
  more. `"grid"` searches a grid over the region the smooth scales
  support jointly, for one or two scales. `"univariate"` uses only the
  supported points of each scale's own profile, which is faster but
  approximate with two or more scales. See "Which sigma vectors are
  searched".

- level:

  Number between 0 and 1. Confidence level of the pointwise limits: each
  row's interval aims to cover that row's expected response with this
  probability. Default `0.95`. A supplied `profile` must have the same
  level.

- type:

  `"response"` (the default) for the expected response, or `"link"` for
  the linear predictor. Limits are computed on the link scale and
  transformed with the inverse link, so response limits need not be
  symmetric around `fit`. `"response"` needs a model whose expected
  response is the inverse link of its linear predictor. Use `"link"` for
  zero-inflated, hurdle, and Cox models.

- grid_points:

  Positive integer, at least 5. Number of log-spaced sigma values along
  each axis of the grid. Default `NULL`: 41 for one smooth scale and 21
  for two. A larger value searches more finely at the cost of more
  refits.

- n_cores:

  Optional positive integer. Number of PSOCK workers for the predictions
  at the supported sigma vectors, on every backend, and for the profile
  and the grid search on the default refit backend (the analytic
  backends profile serially). Workers pay off for maps and for slow
  models, because starting them takes several seconds. Each worker
  receives the fit and the prediction data once, every sigma vector is
  fitted from the estimate, and the limits are minima and maxima, so the
  result does not depend on the number of workers. Default `NULL`
  (serial).

- max_vectors:

  Optional positive integer, at least 2. A cap on the number of
  supported sigma vectors whose predictions enter the limits. When more
  are supported, the estimate and a spread-out subset are kept, chosen
  by farthest-point sampling on log sigma, which drops near duplicates.
  The limits can then be slightly narrower, and the `thinned` attribute
  records the counts. It matters most for maps: in tests with two scales
  and about 1,000 supported vectors, keeping 200 moved the limits at new
  points by at most 1.4% of the conditional interval width (0.2% on
  average). With one scale, 25 is a reasonable first try for a map: on a
  field map with 83 supported vectors, keeping 25 cut the time by two
  thirds and changed the mapped limits by at most 3.1% of their value
  (0.2% on average). Default `NULL` (no cap).

- raster_args:

  A named list of controls for a raster `newdata`. `clamp`, `pct_mx`,
  `fft`, `site_values`, `offset_values`, and `include_fixed` go to
  [`kernel_scale.raster()`](https://wpeterman.github.io/multiScaleR/reference/kernel_scale.raster.md)
  at every sigma vector, and `filename`, `overwrite`, and `wopt` go to
  [`terra::writeRaster()`](https://rspatial.github.io/terra/reference/writeRaster.html)
  for the finished map. Default
  [`list()`](https://rdrr.io/r/base/list.html).

- verbose:

  Logical. Print progress messages, and for a raster the number of sigma
  vectors and an estimated time before mapping them. Default `TRUE`.

- ...:

  Further prediction controls passed to
  [`predict.multiScaleR()`](https://wpeterman.github.io/multiScaleR/reference/predict.multiScaleR.md)
  at every sigma vector, such as `include_fixed`, `join_by`, or
  `native_args`.

## Value

A data frame with one row per prediction row, named by row ID, and these
columns, all on the scale of `type`:

- `fit`: the prediction at the estimated scales, as
  `predict(object, type = type)` returns it.

- `lower`, `upper`: the confidence limits that include scale
  uncertainty. They always contain the conditional limits.

- `lower_conditional`, `upper_conditional`: the limits that hold every
  scale at its estimate, the link-scale Wald interval `eta +/- z * SE`
  (z = 1.96 for 95%) transformed like `lower` and `upper`. For the
  analytic backends they equal
  `predict(object, interval = "confidence", uncertainty = "conditional")`.

- `lower_sigma_<covariate>`, `upper_sigma_<covariate>`: for each smooth
  scale, the range of the prediction along that scale's own profile,
  with the other scales and the coefficients at their best values for
  each sigma. They show how far one scale alone moves the prediction.
  They leave out coefficient uncertainty, so they are not confidence
  limits.

The data frame also carries these attributes:

- `vectors`: a data frame with one row per supported sigma vector that
  entered the limits. It holds each covariate's sigma (map units), the
  shape (`shape_<covariate>`) for `kernel = "expow"`, `LL` (the
  log-likelihood with the coefficients refit), `budget` (`LL` minus the
  cutoff), `multiplier` (`sqrt(2 * budget)`, the number of standard
  errors that vector adds on each side of its prediction), and `source`
  (`"estimate"`, `"profile"`, `"grid"`, or `"refine"`).

- `open_at_bound`: a data frame with columns `covariate`, `lower`, and
  `upper`, `TRUE` where the supported scales reach `min_D` or `max_D`.

- `conditional_on`: the hard-radius covariates held at their estimates,
  an empty character vector when there are none.

- `zero_effect_supported`: named logical vector, `TRUE` for a smooth
  covariate whose model without that covariate lies above the cutoff, so
  the data do not locate its scale (see "Zero-effect check" in
  [`profile_sigma()`](https://wpeterman.github.io/multiScaleR/reference/profile_sigma.md)).

- `level`, `type`, `cutoff` (the log-likelihood cutoff), `construction`
  (`"prediction_profile_union"`), `parameter_set` (`"grid"`,
  `"univariate"`, or `"estimate"` when every scale is a hard radius),
  `approximate` (`TRUE` for a univariate union with two or more smooth
  scales), and `thinned` (`NULL`, or the numbers of supported and kept
  vectors under `max_vectors`).

- `prediction_contract`: a
  [prediction_contract](https://wpeterman.github.io/multiScaleR/reference/prediction_contract.md)
  that records the quantity, the treatment of the scales
  (`"profile_wise_union"`), and what the limits leave out, including
  observation noise.

For a `SpatRaster` `newdata`, the result is a `SpatRaster` on the grid
of `newdata` with layers `fit`, `lower`, and `upper`, on the scale of
`type`, carrying the same attributes. The conditional limits and the
sigma-only ranges are not mapped.

## How the limits are computed

A kernel scale changes every kernel-weighted covariate, so it changes
the prediction. `profile_predict()` refits the model at many sigma
vectors (one sigma per optimized covariate). Each refit gives a
log-likelihood `LL_k`, a link-scale prediction `eta_k`, and its standard
error `se_k` with that vector held fixed. A vector is supported when
`LL_k >= c`, where `c = LL_max - qchisq(level, 1) / 2`, 1.92
log-likelihood units below the best fit for 95%. Each supported vector
contributes `eta_k +/- sqrt(2 * (LL_k - c)) * se_k`, the coefficient
values that keep the likelihood above `c` under a quadratic
approximation. The limits are the union of these intervals, transformed
with the inverse link for `type = "response"`. At the estimate this is
the conditional interval, so the limits always contain it, and they
widen most where a prediction depends on a scale that the data locate
poorly. The construction extends profile-wise analysis (Simpson and
Maclaren 2023) by keeping the coefficient uncertainty at each sigma
vector.

## Which sigma vectors are searched

- **One smooth scale:** `grid_points` (41) log-spaced values over the
  sigma values that the profile supports.

- **Two smooth scales:** a `grid_points` by `grid_points` (21 by 21)
  grid over the box that the two profiles support, which holds the whole
  region the two scales support together.

- **Three or more smooth scales:** the supported points of each scale's
  profile. This union can miss combinations of scales that the data
  support together, so the result is labeled approximate
  (`attr(x, "approximate")`).

A refinement pass halves the step next to the cutoff. The search costs
one refit per grid value and one prediction per supported vector,
usually a few hundred to about two thousand vectors for two scales. Use
`n_cores`, `grid_points`, or `max_vectors` to trade time for resolution.

## Predict across a raster

Give the source layers as `newdata`, in a projected or local planar
coordinate reference system at the prepared resolution, as
[`kernel_scale.raster()`](https://wpeterman.github.io/multiScaleR/reference/kernel_scale.raster.md)
needs for `match_buffer = TRUE`. At every supported sigma vector, the
layers are smoothed at that vector's scales, standardized with that
vector's training mean and standard deviation (and clamped to its
training range with `raster_args = list(clamp = TRUE)`), and predicted
by the model refit at that vector. Only running lower and upper limits
are kept, so memory does not grow with the number of vectors. Each
vector costs about one call of
[`kernel_scale.raster()`](https://wpeterman.github.io/multiScaleR/reference/kernel_scale.raster.md)
and one of
[`predict.multiScaleR()`](https://wpeterman.github.io/multiScaleR/reference/predict.multiScaleR.md)
on the map. The function prints the number of vectors and an estimated
time before it starts.

## Coverage and when to trust the limits

In a simulation of 18 scenarios (one or two Gaussian scales, independent
or correlated layers, Poisson or binary responses, 75 to 300 points, the
refit backend), the conditional limits from
[`predict()`](https://rspatial.github.io/terra/reference/predict.html)
held the true expected response at the fitted sites in 0.82 to 0.92 of
data sets against a nominal 0.95. These limits held it in 0.940 to 0.961
in 17 scenarios and in 0.937 in the hardest one (two correlated scales,
counts, 300 points), at 1.10 to 1.27 times the conditional width. Keep
in mind that:

- they are pointwise, not a band for a whole map at once;

- the coefficient part is a Wald approximation at each sigma vector;

- they describe the expected response, not a future observation;

- Gaussian and negative binomial responses, new points, raster cells,
  and three or more scales were not simulated.

On the analytic backends, `predict(fit, uncertainty = "joint")` also
adds scale uncertainty, by the delta method. It is refused under weak
identification or competing scale modes, and it holds a scale at a
search bound fixed, the cases where these limits matter most.

## Hard radii

Landscape metrics, unweighted surface metrics, and covariates fitted
with `kernel = "fixed"` have a hard radius, whose likelihood changes in
steps, so a chi-square cutoff does not apply to it. Each radius stays at
its estimate, every smooth scale is profiled and searched with the radii
held fixed, and `attr(x, "conditional_on")` names them. When every scale
is a hard radius, `lower` and `upper` equal the conditional limits.

## Scales at a search bound

When the supported scales reach `min_D` or `max_D`, the limits on that
side are cut off by the search range rather than by the data.
`attr(x, "open_at_bound")` flags each covariate and side, and the
function warns once. Widen `max_D` (or lower `min_D`) in
[`kernel_prep()`](https://wpeterman.github.io/multiScaleR/reference/kernel_prep.md)
and refit before you rely on those limits. If the profile or the grid
finds a log-likelihood more than 0.001 units above the fit, the fit
missed its optimum: the cutoff then uses the higher value, and the
function warns. Refit with more starting values before you rely on the
estimates or the limits.

## How to read the output

Compare `upper - lower` with `upper_conditional - lower_conditional` row
by row. A ratio near 1 means the scales hardly matter for that
prediction. A ratio well above 1 means the prediction depends on a scale
that the data locate poorly, and the sigma-only columns show which scale
moves it most. `attr(x, "vectors")` lists the supported sigma vectors,
and its `multiplier` column shows how many standard errors each one
adds: 1.96 at the estimate (for 95%), falling to 0 at the edge of the
region. Check `attr(x, "open_at_bound")` before you report a limit.

## References

Simpson, M. J., & Maclaren, O. J. (2023). Profile-Wise Analysis: a
profile likelihood-based workflow for identifiability analysis,
estimation, and prediction with mechanistic mathematical models. *PLoS
Computational Biology*, 19, e1011515.
[doi:10.1371/journal.pcbi.1011515](https://doi.org/10.1371/journal.pcbi.1011515)

## See also

[`predict.multiScaleR()`](https://wpeterman.github.io/multiScaleR/reference/predict.multiScaleR.md)
for conditional and delta-method limits,
[`profile_sigma()`](https://wpeterman.github.io/multiScaleR/reference/profile_sigma.md)
and
[`profile_sigma_pair()`](https://wpeterman.github.io/multiScaleR/reference/profile_sigma_pair.md)
for the likelihood surfaces behind the search,
[multiScaleR-prediction](https://wpeterman.github.io/multiScaleR/reference/multiScaleR-prediction.md)
and
[prediction_contract](https://wpeterman.github.io/multiScaleR/reference/prediction_contract.md)
for what a prediction includes, and
[`vignette("v09-estimates-and-intervals", package = "multiScaleR")`](https://wpeterman.github.io/multiScaleR/articles/v09-estimates-and-intervals.md)
for scale intervals.

## Examples

``` r
# \donttest{
data("pts")
data("count_data")
hab <- terra::rast(system.file("extdata", "hab.tif",
                               package = "multiScaleR"))
kernel_inputs <- kernel_prep(pts = pts, raster_stack = hab, max_D = 250,
                             kernel = "gaussian", verbose = FALSE)
mod <- glm(y ~ hab, family = poisson,
           data = data.frame(count_data["y"], kernel_inputs$kernel_dat))
opt <- multiScale_optim(fitted_mod = mod, kernel_inputs = kernel_inputs,
                        verbose = FALSE)

## Expected counts with limits that include the uncertainty in sigma
pp <- profile_predict(opt, verbose = FALSE)
head(pp[, c("fit", "lower", "upper",
            "lower_conditional", "upper_conditional")])
#>         fit     lower    upper lower_conditional upper_conditional
#> 1 0.8489910 0.5765329 1.211848         0.6302088          1.143725
#> 2 6.3488066 5.1530468 7.826143         5.2127035          7.732522
#> 3 2.1604551 1.7934020 2.602849         1.8264968          2.555475
#> 4 0.9062055 0.6698137 1.220658         0.6800048          1.207651
#> 5 1.0315190 0.7404084 1.426563         0.7905093          1.346008
#> 6 4.4971738 3.4798317 5.730079         3.8267344          5.285073

## How much wider than the limits that hold sigma at its estimate
summary((pp$upper - pp$lower) /
          (pp$upper_conditional - pp$lower_conditional))
#>    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
#>   1.000   1.022   1.079   1.166   1.236   1.905 

## The supported sigma values (m) and the standard errors each adds
head(attr(pp, "vectors"))
#>        hab        LL    budget multiplier   source
#> 1 76.16573 -114.1443 1.9207294   1.959964 estimate
#> 2 63.52065 -115.2541 0.8109423   1.273532  profile
#> 3 67.48333 -114.6315 1.4336049   1.693284  profile
#> 4 71.69321 -114.2637 1.8013921   1.898100  profile
#> 5 80.69745 -114.2467 1.8183872   1.907033  profile
#> 6 85.49880 -114.5376 1.5274906   1.747850  profile

## Reuse a profile, and predict the linear predictor instead
prof <- profile_sigma(opt, method = "profile", refine = TRUE,
                      verbose = FALSE)
pp_link <- profile_predict(opt, profile = prof, type = "link",
                           verbose = FALSE)

## Map the limits. The source layer needs a planar coordinate reference
## system, and max_vectors keeps this example short.
terra::crs(hab) <- "local"
limits <- profile_predict(opt, hab, profile = prof, max_vectors = 10,
                          verbose = FALSE)
terra::plot(limits)   # expected count, then the lower and upper limits

# }
```
