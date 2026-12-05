# Profile Two Scales of Effect Together

Evaluates the log-likelihood on a grid of sigma values for two
covariates at once. The result maps which combinations of the two scales
the data support, and it shows when two correlated layers can trade
roles, which a profile of one scale at a time cannot show. Plot the
result with
[`plot.sigma_profile_pair()`](https://wpeterman.github.io/multiScaleR/reference/plot.sigma_profile_pair.md).
This function is experimental, and its arguments and output may change.

## Usage

``` r
profile_sigma_pair(
  x,
  pair = NULL,
  n_pts = 12,
  method = c("profile", "slice"),
  spacing = c("log", "linear"),
  sigma_range = NULL,
  level = 0.95,
  verbose = TRUE
)
```

## Arguments

- x:

  A fitted `multiScaleR` object from
  [`multiScale_optim()`](https://wpeterman.github.io/multiScaleR/reference/multiScale_optim.md)
  with the default `"refit"` backend or the `"profile_glm"` or
  `"joint_nb2"` backend, and at least two optimized scales.

- pair:

  Character vector of two covariate names (rows of `x$scale_est`).
  Default: `NULL`, the first two covariates.

- n_pts:

  Positive integer, at least 3. Number of sigma values along each axis.
  The estimate of each scale is added to its axis, so the grid has
  `(n_pts + 1)^2` cells. Default: `12`.

- method:

  Character. `"profile"` (default) refits every other scale of effect at
  each cell, so the surface is a profile likelihood of the pair.
  `"slice"` holds every other scale (and any shape) at its estimate.
  With exactly two scales and a Gaussian or negative exponential kernel,
  the two methods give the same surface, the full likelihood of both
  scales.

- spacing:

  Character. `"log"` (default) or `"linear"` spacing of each axis.

- sigma_range:

  Optional positive numeric vector of length 2 giving the smallest and
  largest sigma, in map units, of both axes. Default: the search range
  of the fit, `min_D` to `max_D`. The analytic backends need values
  inside that range.

- level:

  Confidence level of the joint region. Default: `0.95`.

- verbose:

  Logical. Print progress messages. Default: `TRUE`.

## Value

A list of class `sigma_profile_pair` with these elements:

- `surface`: data frame with one row per grid cell. The first two
  columns, named for the two covariates, give each scale's sigma in map
  units. `LL` is the log-likelihood (with the other scales refit for
  `method = "profile"`), `status` is `"profile"`, `"unconverged"` (a
  refit that stopped early, whose `LL` is only a lower bound), or
  `"failed"` (`LL` is `NA`), and `supported` is `TRUE` inside the joint
  region.

- `ridge`: a list with one data frame per covariate. For each sigma of
  that covariate on the grid, it gives the sigma of the other covariate
  with the highest log-likelihood (`best`) and that log-likelihood
  (`LL`), so it traces a profile of each scale read from the grid.

- `pair`, `opt_sigma` (the two estimates, in map units), `method`,
  `spacing`, `level`.

- `cutoff`: the log-likelihood that bounds the joint region, the fitted
  maximum minus `qchisq(level, 2) / 2` (3.00 units for 95%).

- `better_optimum`: `TRUE` when a cell beat the fitted log-likelihood by
  more than 0.001 units, meaning the fit missed its optimum. A warning
  says so.

## How the surface is computed

Each cell fixes both scales and refits the model, and with
`method = "profile"` any other scales and shapes as well. Cells are
solved outward from the estimate, each starting from a solved neighbor,
and cells just outside the region are rechecked from independent starts.
The joint region uses a chi-square cutoff with 2 degrees of freedom
(3.00 log-likelihood units for 95%), so it is wider along each axis than
the one-scale interval from `summary(fit, profile = TRUE)`.

**How to read the surface.** A compact, round region means the data
locate both scales. A long diagonal region means the two scales trade
off. A cross-shaped or L-shaped region, or two separate regions, means
either layer can carry the broad-scale effect, so report the
alternatives rather than a single pair of estimates. For two copies of
one layer, the surface is a mirror image across the diagonal, so read
one side only.

## Cost

The default 12 values per axis give 169 cells, each one refit with two
scales, which takes a few seconds for a generalized linear model. With
more scales and `method = "profile"`, each cell can take 20 to 60
refits, so use a coarser grid or `method = "slice"` for slow models such
as `unmarked` fits. Hard-radius covariates (landscape metrics,
unweighted surface metrics, and `kernel = "fixed"`) and the
`"conditional_logit"` and `"joint_mixed"` backends are not supported.

## See also

[`plot.sigma_profile_pair()`](https://wpeterman.github.io/multiScaleR/reference/plot.sigma_profile_pair.md),
[`profile_sigma()`](https://wpeterman.github.io/multiScaleR/reference/profile_sigma.md),
[`summary.multiScaleR()`](https://wpeterman.github.io/multiScaleR/reference/summary.multiScaleR.md).

## Examples

``` r
# \donttest{
data("landscape_counts")
data("surv_pts")
pts <- terra::vect(surv_pts)
land_rast <- terra::rast(system.file("extdata", "landscape.tif",
                                    package = "multiScaleR"))
kernel_inputs <- kernel_prep(pts = pts, raster_stack = land_rast,
                             max_D = 1700, kernel = "gaussian",
                             verbose = FALSE)
df <- data.frame(landscape_counts, kernel_inputs$kernel_dat)
mod <- glm(counts ~ site + land1 + land2, family = poisson(), data = df)
opt <- multiScale_optim(mod, kernel_inputs, n_cores = 1, verbose = FALSE)

# 8 values per axis plus the estimates: 81 refits
pp <- profile_sigma_pair(opt, n_pts = 8, verbose = FALSE)
head(pp$surface)   # sigma of each layer (m), log-likelihood, support
#>       land1 land2        LL  status supported
#> 1  20.00000    20 -202.3943 profile     FALSE
#> 2  37.72778    20 -201.2725 profile     FALSE
#> 3  71.16928    20 -198.8057 profile     FALSE
#> 4 134.25294    20 -192.9065 profile     FALSE
#> 5 238.48310    20 -191.2294 profile     FALSE
#> 6 253.25329    20 -191.8551 profile     FALSE
plot(pp)           # supported region of (land1, land2) and the ridges

# }
```
