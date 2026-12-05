# Plot a Two-Scale Profile

Draws the log-likelihood surface from
[`profile_sigma_pair()`](https://wpeterman.github.io/multiScaleR/reference/profile_sigma_pair.md)
as shaded cells, with the joint region, both ridges, and the estimate.

## Usage

``` r
# S3 method for class 'sigma_profile_pair'
plot(x, ...)
```

## Arguments

- x:

  A `sigma_profile_pair` object from
  [`profile_sigma_pair()`](https://wpeterman.github.io/multiScaleR/reference/profile_sigma_pair.md).

- ...:

  Not used.

## Value

A `ggplot` object, returned invisibly. It is printed as a side effect,
and it can be modified and printed again.

## Details

**How to read the plot.** Each axis is the sigma of one covariate in map
units, on a log scale when the grid is log-spaced. Cell shading shows
how far each cell's log-likelihood falls below the fitted maximum. The
darkest band is the joint region (within `qchisq(level, 2) / 2` units,
3.00 for a 95% region). The solid line traces, for each sigma on the
horizontal axis, the vertical sigma with the highest log-likelihood, and
the dashed line does the same the other way. Where the two lines run
together, the scales are well identified; where they separate or jump,
the scales trade off. The red point marks the estimate. See
[`profile_sigma_pair()`](https://wpeterman.github.io/multiScaleR/reference/profile_sigma_pair.md)
for shapes to look for.

## See also

[`profile_sigma_pair()`](https://wpeterman.github.io/multiScaleR/reference/profile_sigma_pair.md)
