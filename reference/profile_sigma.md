# Profile Model Fit Across Sigma

Evaluates the log-likelihood and AICc of a fitted model at a grid of
sigma values (or hard radii) for each optimized covariate. The resulting
curve shows whether an estimate sits at a clear optimum or on a flat
plateau, which tells you how well the data identify the scale of effect.
By default the other scales stay at their estimates (a slice).
`method = "profile"` refits them at each value, which gives the profile
likelihood. Plot the result with
[`plot.sigma_profile()`](https://wpeterman.github.io/multiScaleR/reference/plot.sigma_profile.md),
and see
[`profile_sigma_pair()`](https://wpeterman.github.io/multiScaleR/reference/profile_sigma_pair.md)
to profile two scales together.

## Usage

``` r
profile_sigma(
  x,
  n_pts = 10,
  metric = c("AICc", "LL"),
  verbose = TRUE,
  n_cores = NULL,
  spacing = c("log", "linear"),
  sigma_values = NULL,
  sigma_range = NULL,
  method = c("slice", "profile"),
  refine = FALSE,
  level = 0.95
)
```

## Arguments

- x:

  A fitted `multiScaleR` object returned by
  [`multiScale_optim()`](https://wpeterman.github.io/multiScaleR/reference/multiScale_optim.md).
  A Bayesian fit from
  [`multiScale_bayes()`](https://wpeterman.github.io/multiScaleR/reference/multiScale_bayes.md)
  is refused; summarize its scales with
  [`posterior_scales()`](https://wpeterman.github.io/multiScaleR/reference/posterior_scales.md)
  instead.

- n_pts:

  Positive integer, at least 3. Number of sigma values in the generated
  grid for each covariate. More values give a smoother curve at the cost
  of more model refits. Ignored when `sigma_values` is supplied.
  Default: `10`.

- metric:

  Character. Which quantity
  [`plot.sigma_profile()`](https://wpeterman.github.io/multiScaleR/reference/plot.sigma_profile.md)
  draws: `"AICc"` (default) or `"LL"` (log-likelihood). Both are always
  computed. The log-likelihood is highest, and AICc lowest, at the
  best-supported sigma.

- verbose:

  Logical. Print a progress message for each covariate. Default: `TRUE`.

- n_cores:

  Optional positive integer. Number of CPU cores to use on a PSOCK
  cluster. Default: `NULL` (serial). A slice from the default backend
  runs one covariate per worker, so it starts at most one worker per
  covariate. A profile (`method = "profile"`) runs each covariate as two
  warm chains, one on each side of the estimate, so up to twice as many
  workers as covariates help, even with one covariate. Each worker
  receives the fit's data once and refits the model at the estimated
  scales before profiling, and `profile_sigma()` stops if a worker fails
  or disagrees with the main R session. PSOCK workers start without the
  objects in your R session, so the model's fitting call must not name
  them (see "Speed up the search" in
  [`multiScale_optim()`](https://wpeterman.github.io/multiScaleR/reference/multiScale_optim.md)).
  Starting the workers takes several seconds, so parallel runs pay off
  only for slow refits, such as a profile of an `unmarked` model. The
  analytic, conditional-logistic, and joint mixed backends always
  profile serially.

- spacing:

  Character. Spacing of the generated grid. `"log"` (default) places
  more values at small sigma, where the likelihood usually changes
  fastest. `"linear"` spaces them evenly. Ignored when `sigma_values` is
  supplied.

- sigma_values:

  Optional positive numeric vector of sigma values, in map units, to
  evaluate directly. Duplicates are removed and the values are sorted,
  and at least 3 unique values are required. When supplied, `spacing`,
  `sigma_range`, and `n_pts` are ignored.

- sigma_range:

  Optional positive numeric vector of length 2 giving the smallest and
  largest sigma, in map units, of the generated grid. Default: the
  search range of the fit, `min_D` to `max_D`. Ignored when
  `sigma_values` is supplied.

- method:

  Character. `"slice"` (default) holds every other sigma (and any shape)
  at its estimate. It costs one refit per value and shows how well a
  scale is identified if the other scales were known. `"profile"` refits
  the other scales and shapes at each value as well, which gives the
  profile likelihood that `summary(fit, profile = TRUE)` uses. It shows
  weak identification, scales that trade roles, and second supported
  ranges that a slice hides when layers are correlated. See "Slice or
  profile" below. With one covariate and a Gaussian or negative
  exponential kernel, the two agree. `"profile"` is not available for
  `"conditional_logit"` fits, or for a model with several covariates
  when any of them has a hard radius.

- refine:

  Logical. Add sigma values where the curve needs them: where it crosses
  the cutoff set by `level`, next to its highest value, and where it
  bends or changes sharply. Adds at most 20 values per covariate. See
  "Refine the grid" below. Default: `FALSE`.

- level:

  Number between 0 and 1. Confidence level that sets the cutoff, the
  log-likelihood `qchisq(level, 1) / 2` below the fitted maximum (1.92
  units for the default `0.95`). Used by `method = "profile"` and
  `refine = TRUE`. Default: `0.95`.

## Value

A list of class `sigma_profile` with these elements:

- `profiles`: data frame with one row per covariate and evaluated sigma,
  and columns `variable` (covariate name), `sigma` (map units), `LL`
  (log-likelihood of the refit model), and `AICc`. `LL` and `AICc` are
  `NA` where the refit failed. AICc is also `NA` when the number of
  observations `n` is not larger than `K + 1`, where `K` is the
  parameter count. With `method = "profile"` or `refine = TRUE`, the
  estimate is one of the rows, and so are any added values. On the
  analytic backends (`"profile_glm"` and `"joint_nb2"`), `slope` gives
  the slope of `LL` with respect to log(sigma), computed exactly from
  the likelihood's gradient. Because the other parameters sit at their
  best values, it is also the slope of the curve itself, and
  [`plot.sigma_profile()`](https://wpeterman.github.io/multiScaleR/reference/plot.sigma_profile.md)
  uses it to draw the curve between values. `method = "profile"` adds
  three columns:

  - `status`: `"profile"`; `"unconverged"`, a refit that stopped early
    outside the cutoff, so its `LL` is only a lower bound; or
    `"failed"`, every refit failed and `LL` is `NA`.

  - `verified`: `TRUE` when independent starts confirmed the value.
    Every value outside the cutoff is confirmed.

  - `supported`: `TRUE` when `LL` lies above the cutoff, so the profile
    likelihood supports that sigma.

- `opt_sigma`: named numeric vector with the estimated sigma of each
  covariate, in map units.

- `metric`: the metric chosen for plotting.

- `spacing`: the grid type, `"log"`, `"linear"`, or `"custom"` (for
  `sigma_values`).

- `sigma_grid`: the base grid of sigma values, shared by all covariates.

- `method`, `refine`, `level`: the settings used.

With `method = "profile"`, four more elements describe the profile. They
are `NULL` for a slice.

- `cutoff`: the log-likelihood at the cutoff, the fitted maximum minus
  `qchisq(level, 1) / 2`.

- `ridge`: data frame with columns `variable` and `sigma`, then one
  column per covariate, named for it, holding that covariate's sigma
  (map units) in the refit at each profile value. It shows how the other
  scales move as one scale changes.

- `zero_effect`: named numeric vector with the log-likelihood of the
  model without each covariate, with the other scales refit, or `NA`
  where that model could not be built (see "Zero-effect check" below).

- `better_optimum`: named logical vector, `TRUE` for a covariate whose
  profile found a higher log-likelihood than the fit.

## How the profile is computed

For each covariate in turn, sigma is set to each grid value, the model
is refit so its coefficients adjust, and the log-likelihood is recorded.
With the default `method = "slice"`, every other sigma (and any shape)
stays at its estimate, so a model with several covariates gives a slice
through the likelihood surface. With `method = "profile"`, the other
scales and shapes are refit too, which gives the profile likelihood.
AICc counts all free likelihood parameters (including ancillary,
`unmarked` detection, and variance parameters) plus the estimated sigma
and shape parameters, as in
[`aic_tab()`](https://wpeterman.github.io/multiScaleR/reference/aic_tab.md),
and uses the model's observation count. Every value of a profile uses
that same count, so AICc differences along a profile are twice the
log-likelihood differences.

**How to read the profile.** A sharp peak in log-likelihood (or trough
in AICc) at the estimate means the data identify the scale well. A flat
curve over a wide range means many scales fit about equally well, so
treat the estimate with caution. A curve still improving at `max_D`
suggests the scale may lie beyond the search range. In that case,
increase `max_D` in
[`kernel_prep()`](https://wpeterman.github.io/multiScaleR/reference/kernel_prep.md)
and refit. For `method = "profile"`, the plot adds a dotted line at the
cutoff, and the values above it (`supported`) are the sigma values the
profile likelihood supports. Where that range reaches a search limit,
the limit is not a confidence limit. Two separate stretches above the
line mean that the data support two different scales.
`summary(fit, profile = TRUE)` reports the limits of the stretch that
contains the estimate. See
[`vignette("v09-estimates-and-intervals", package = "multiScaleR")`](https://wpeterman.github.io/multiScaleR/articles/v09-estimates-and-intervals.md).

## Slice or profile

A slice answers a narrower question than a profile: how well would the
data locate this scale if the other scales were known? The two curves
agree when the layers are nearly independent. When two layers are
correlated, a change in one scale can be offset by a change in the
other, so the profile is flatter than the slice and can show a second
supported range where the layers trade roles. In a simulation with
kernel means correlated at about 0.92, the slice's 95% range was 24% to
39% narrower than the profile's, and it held the true scale in 38 of 50
profiles against 46 of 50.

Each profile value fixes sigma and refits every other scale,
warm-started from the neighboring value. A value that falls below the
cutoff is rechecked from independent starts, and any improvement is
passed on to its neighbors. A slice costs one refit per value. A profile
costs an optimization at each value, about 20 to 180 refits on the
default backend in tests with two or three covariates. For slow models
such as `unmarked` fits, use a coarse grid, `sigma_values`, or
`n_cores`. **Zero-effect check.** Before it profiles a covariate,
`method = "profile"` refits the model with that covariate's terms set to
zero, with the other scales refit. That model fits equally well at every
sigma of the covariate, so the profile can never fall below its
log-likelihood, which `zero_effect` reports. When it lies above the
cutoff, every sigma in the range is supported, and the data do not
locate that scale. `summary(fit, profile = TRUE)` uses the same check.
It requires every term that uses the covariate to vanish when the
covariate is zero, as linear terms, products, interactions, and `I(x^2)`
do. It is skipped for offsets, random-effect terms, transforms such as
[`exp()`](https://rdrr.io/r/base/Log.html) or
[`poly()`](https://rdrr.io/r/stats/poly.html), a custom `refit_fn`,
transformed-expression designs on the analytic backends, and
`"joint_mixed"` fits.

**A higher optimum.** When a profile value, or the model without a
covariate, beats the fitted log-likelihood by more than 0.001 units, the
fit missed its optimum. `profile_sigma()` warns, and `better_optimum`
flags the covariate. Refit with more or different starting values before
you rely on the estimates or intervals.

## Refine the grid

With `refine = TRUE`, values are added where the curve needs them: in
each interval where it crosses the cutoff, so a limit can be read from
the plot; next to its highest value; in intervals that touch the
supported range and change by more than 1 log-likelihood unit; and next
to a value more than 1 unit off the straight line through its neighbors
(a sharp bend, a dip, or a second peak). Each added value splits an
interval at its midpoint on the log scale. Refinement stops when the
remaining intervals span less than about 10% of sigma, or after 20 added
values per covariate. It cannot find a narrow feature that lies entirely
between two grid values, so keep `n_pts` large enough for the base grid
to sample the whole range.

A value whose refit fails is `NA`. If every refit for a covariate fails,
profiling stops with an error instead of returning an artificially flat
profile. Keep the model formula and data available to the stored model
call, or give
[`multiScale_optim()`](https://wpeterman.github.io/multiScaleR/reference/multiScale_optim.md)
a working `refit_fn`.

## Profile a hard radius

Landscape metrics, unweighted surface metrics, and every covariate
fitted with `kernel = "fixed"` have a hard radius, so a cell either
counts fully or not at all. The covariate changes only when the radius
passes a cell center, so the likelihood changes in steps. The Hessian
standard error is therefore not a useful measure of uncertainty, and the
default summary shows `NA` for the standard error and Wald interval. Use
this profile to inspect the likelihood, and report the estimate as a
radius in map units. The plot joins grid values with straight lines, so
it does not show the steps between them, and an interval read from a
profile cutoff does not by itself establish coverage for a stepped
likelihood. Candidate scales that make a covariate undefined at a
modeled observation are rejected during fitting, so all likelihoods
compare the same observations. Hard-radius covariates can be profiled in
exponential-power fits, and their unused shape positions do not affect
the profile or the parameter count. See
[multiScaleR-kernels](https://wpeterman.github.io/multiScaleR/reference/multiScaleR-kernels.md).

## Analytic, conditional-logistic, and joint mixed fits

Fits from `backend = "profile_glm"`, `"joint_nb2"`,
`"conditional_logit"`, and `"joint_mixed"` profile serially, and every
sigma value must lie within the fitted bounds (`min_D` to `max_D`). For
a `"conditional_logit"` fit, each grid value is the log-likelihood of a
native
[`survival::coxph()`](https://rdrr.io/pkg/survival/man/coxph.html) refit
at that sigma, with the coefficients refit and every other scale held at
its estimate. That backend withholds scale uncertainty, so
`summary(fit, profile = TRUE)` returns no profile interval for it. The
grid describes the likelihood surface only.

For a `"joint_mixed"` fit, each grid value is the log-likelihood of a
new native `glmmTMB` fit at that sigma, the same refit the backend uses
to check each start. The coefficients, the random-intercept standard
deviation, and any NB2 dispersion are re-estimated, the random intercept
is integrated out with the Laplace approximation, and every other scale
stays at its estimate. A refit that fails gives `NA` at that value, and
profiling stops if every refit for a covariate fails.

## See also

[`plot.sigma_profile()`](https://wpeterman.github.io/multiScaleR/reference/plot.sigma_profile.md),
[`profile_sigma_pair()`](https://wpeterman.github.io/multiScaleR/reference/profile_sigma_pair.md),
[`multiScale_optim()`](https://wpeterman.github.io/multiScaleR/reference/multiScale_optim.md),
[`summary.multiScaleR()`](https://wpeterman.github.io/multiScaleR/reference/summary.multiScaleR.md),
[multiScaleR-kernels](https://wpeterman.github.io/multiScaleR/reference/multiScaleR-kernels.md).

## Examples

``` r
# \donttest{
data("pts")
data("count_data")
hab <- terra::rast(system.file("extdata", "hab.tif",
                               package = "multiScaleR"))

kernel_inputs <- kernel_prep(pts = pts,
                             raster_stack = hab,
                             max_D = 250,
                             kernel = "gaussian",
                             verbose = FALSE)
mod <- glm(y ~ hab, family = poisson,
           data = data.frame(count_data["y"], kernel_inputs$kernel_dat))
opt <- multiScale_optim(fitted_mod = mod,
                        kernel_inputs = kernel_inputs,
                        verbose = FALSE)

## Default: 10 log-spaced values from min_D to max_D
prof <- profile_sigma(opt, verbose = FALSE)
# Log-likelihood and AICc at each sigma (m)
prof$profiles
#>    variable     sigma        LL     AICc
#> 1       hab  10.00000 -150.4780 307.2941
#> 2       hab  14.29969 -148.3958 303.1297
#> 3       hab  20.44812 -143.4012 293.1404
#> 4       hab  29.24018 -135.4055 277.1490
#> 5       hab  41.81255 -125.0251 256.3882
#> 6       hab  59.79066 -116.1267 238.5913
#> 7       hab  85.49880 -114.5376 235.4132
#> 8       hab 122.26064 -118.7302 243.7984
#> 9       hab 174.82895 -123.0816 252.5013
#> 10      hab 250.00000 -125.7652 257.8684
plot(prof)   # AICc is lowest near the estimated sigma (dashed line)


## Linearly spaced values between explicit limits
prof <- profile_sigma(opt, n_pts = 8, spacing = "linear",
                      sigma_range = c(25, 250), verbose = FALSE)

## Your own sigma values, drawn as log-likelihood
prof <- profile_sigma(opt, sigma_values = c(25, 50, 75, 100, 150, 250),
                      metric = "LL", verbose = FALSE)
plot(prof)   # log-likelihood peaks near the estimate


## A true profile with an adaptive grid. This model has one scale, so the
## profile matches the slice; with correlated layers it is flatter.
prof <- profile_sigma(opt, method = "profile", refine = TRUE,
                      metric = "LL", verbose = FALSE)
prof$profiles   # status, verified, and supported for each sigma (m)
#>    variable     sigma        LL     AICc  status verified supported
#> 1       hab  10.00000 -150.4780 307.2941 profile     TRUE     FALSE
#> 2       hab  11.95813 -149.7607 305.8593 profile     TRUE     FALSE
#> 3       hab  14.29969 -148.3958 303.1297 profile     TRUE     FALSE
#> 4       hab  17.09976 -146.2762 298.8904 profile     TRUE     FALSE
#> 5       hab  20.44812 -143.4012 293.1404 profile     TRUE     FALSE
#> 6       hab  24.45213 -139.7756 285.8892 profile     TRUE     FALSE
#> 7       hab  29.24018 -135.4055 277.1490 profile     TRUE     FALSE
#> 8       hab  34.96579 -130.3854 267.1087 profile     TRUE     FALSE
#> 9       hab  41.81255 -125.0251 256.3882 profile     TRUE     FALSE
#> 10      hab  50.00000 -119.9676 246.2733 profile     TRUE     FALSE
#> 11      hab  59.79066 -116.1267 238.5913 profile     TRUE     FALSE
#> 12      hab  63.52065 -115.2541 236.8463 profile    FALSE      TRUE
#> 13      hab  67.48333 -114.6315 235.6010 profile    FALSE      TRUE
#> 14      hab  71.69321 -114.2637 234.8654 profile    FALSE      TRUE
#> 15      hab  76.16573 -114.1443 234.6267 profile     TRUE      TRUE
#> 16      hab  80.69745 -114.2467 234.8314 profile    FALSE      TRUE
#> 17      hab  85.49880 -114.5376 235.4132 profile    FALSE      TRUE
#> 18      hab  93.49571 -115.2930 236.9240 profile    FALSE      TRUE
#> 19      hab 102.24059 -116.3169 238.9718 profile     TRUE     FALSE
#> 20      hab 122.26064 -118.7302 243.7984 profile     TRUE     FALSE
#> 21      hab 174.82895 -123.0816 252.5013 profile     TRUE     FALSE
#> 22      hab 250.00000 -125.7652 257.8684 profile     TRUE     FALSE
plot(prof)      # dotted line: the 95% cutoff

# }
```
