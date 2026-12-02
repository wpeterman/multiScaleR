# Simulation-based calibration of `multiScale_bayes()`

These scripts check whether a `multiScale_bayes()` computation returns
calibrated posteriors, by simulation-based calibration (SBC; Talts et al.
2018; Modrák et al. 2025). They are developer tools. `tools/validation` is in
`.Rbuildignore`, so nothing here is built, installed, or exported.

Each simulation draws every parameter from the priors with
`simulate_bayes_prior(return_parameters = TRUE)`, simulates a response from
those parameters, refits the simulated data with the same priors and
computation, and ranks each true value among thinned posterior draws. When
the computation is correct, the ranks are uniform. SBC checks the computation
over the data sets the priors imply. It says nothing about whether a model
fits real data.

| File | Contents |
|:-----|:---------|
| `sbc_stats.R` | Rank statistics in base R: the ECDF uniformity test with a simultaneous band (Säilynoja et al. 2022), a chi-square test on rank bins, the mean and variance of the ranks, interval coverage, and the power of the ECDF test |
| `sbc_bayes.R` | `sbc_bayes()` runs the simulations and fits; `summary()` and `plot()` methods; `sbc_collect()` combines runs split across processes |
| `run_sbc.R` | Command-line driver with the configurations, methods, and seeds of the 2026-11-30 evaluation |

## Quick start

From the package root, with the build under test loaded:

```r
library(multiScaleR)          # or pkgload::load_all()
source("tools/validation/sbc/sbc_stats.R")
source("tools/validation/sbc/sbc_bayes.R")

ex <- readRDS(system.file("extdata", "bayesian-annual-example.rds",
                          package = "multiScaleR"))
out <- sbc_bayes(count ~ habitat, ex$inputs, ex$data, row_id = "site_year",
                 family = "poisson",
                 priors = list(scale_median = 250, beta_sd = 1),
                 method = "laplace", nsim = 50, thin = 99, seed = 3)
summary(out)                  # uniformity tests and coverage per quantity
summary(out, passed_only = TRUE)
plot(out)                     # ECDF differences with a simultaneous 95% band
```

Joint Laplace fits of this model take well under a second each. NUTS fits
take about 20 seconds (one shared scale) to 70 seconds (the annual model with
site effects), so a run of 200 NUTS fits takes hours. Use `out_dir` to keep
one file per simulation, and `simulations` to split a run across processes:

```r
sbc_bayes(..., nsim = 200, simulations = 1:100, out_dir = "sbc-nuts")    # process 1
sbc_bayes(..., nsim = 200, simulations = 101:200, out_dir = "sbc-nuts")  # process 2
out <- sbc_collect("sbc-nuts", settings = list(method = "sample"))
```

An interrupted run resumes from the files that already exist. Seeds depend
only on `seed` and the simulation index, so split runs combine exactly. Set
`OMP_NUM_THREADS=1` in each process when several run at once.

## Long runs from the command line

```text
Rscript tools/validation/sbc/run_sbc.R run S2_nb2 nuts_default 1 100 sbc-results
Rscript tools/validation/sbc/run_sbc.R summarize sbc-results
```

`run_sbc.R` loads the installed multiScaleR, so install the build under test
first, for example into a private library named by `R_LIBS`. Configurations
`S1_pois`, `S1_binom`, and `S2_nb2` and methods `nuts_default`,
`slice_default`, `laplace`, `marginal`, and `marginal_is` are described at the
top of the file. Simulation `d` of configuration `c` uses seed `1e6 * c + d`,
as in the 2026-11-30 evaluation, so every method fits the same data sets.

## Read the output

`sbc_bayes()` returns a list of class `multiScaleR_sbc`:

- `ranks`: one row per simulation and test quantity, with the true value, its
  rank among `thin` draws, whether the central 50% and 95% intervals held it,
  and the posterior mean and SD. Test quantities are every response
  coefficient (`beta:`), every scale coefficient in internal log-distance
  units (`scale_beta:`), each log group SD (`log_scale_sd:`,
  `log_response_sd:`), the log dispersion, the log scale of each group
  (`log_sigma:`), the standardized group effects (`scale_z:`, and the first
  three `response_z:`), and the joint log likelihood of the simulated data
  (`loglik`), which reacts when a computation ignores part of the data
  (Modrák et al. 2025).
- `fits`: one row per simulation with its seeds, run time, any error, the
  number of warnings, the fit's own diagnostic status, and a summary of the
  simulated response.
- `warnings`: the distinct warning messages of each fit.
- `settings`: the model, method, priors, `thin`, base seed, further fitting
  arguments, and package version.

In `summary()`, `p_ecdf` tests rank uniformity (Monte Carlo p-value from
4,000 simulated uniform rank sets), `mean_u` is the mean of rank / `thin`
(0.5 when calibrated; above 0.5 means the posterior sits low), `var_ratio` is
the rank variance over its uniform value (above 1 means a posterior too
narrow, below 1 too wide), and `cover50` and `cover95` are interval coverage
with binomial standard errors. `flag_bonferroni` marks `p_ecdf` below 0.05
divided by the number of quantities. Conditioning on fits that returned
draws can bias the check when failures depend on the data, so report the
error count in `outcome` with every result.

Passing rules out large errors only. With 90 simulations, the ECDF test
catches a posterior shifted by half of its SD 99% of the time, but one whose
SD is 10% too small only 16% of the time; with 600, the second case is caught
67% of the time. `sbc_power()` computes these rates for other designs.

## The 2026-11-30 evaluation

The evidence reported in `vignette("v15-bayesian-computation")` (section
"Check that a computation is calibrated") and in the help for
`multiScale_bayes()` came from the research versions of these scripts, run on
development version 1.1.0.9011 with the slice-sampler start correction
applied (it is part of the package from 1.1.0.9015). Briefly: NUTS showed no
detectable miscalibration in either design (90 and 198 simulations); the
corrected slice sampler passed with one shared scale (59); joint Laplace and
uncorrected marginal Laplace failed for the group SDs of the annual model
(95% coverage of the site-effect SD 0.03 with either method, against 0.93 for
NUTS); and the importance-corrected marginal method was the only
approximation that passed in the annual model (83 simulations).

Full results, moved from the vignette on 2026-12-02. Every check used the
annual example design (100 site-year rows, one habitat layer prepared with
`min_D` of 100 m and `max_D` of 1,200 m), with `scale_median = 250`,
`beta_sd = 1`, and the other priors at their defaults.

| Model | Computation | Simulated data sets | Quantities that failed | 95% interval coverage |
|:------|:------------|--------------------:|:-----------------------|:----------------------|
| One shared scale, Poisson | NUTS (`"sample"`) | 90 | 0 of 4 | 0.92 to 0.97 |
| One shared scale, Poisson | Slice | 59 | 0 of 4 | 0.90 to 0.97 |
| One shared scale, Poisson | Joint Laplace | 600 | 3 of 4 | Sigma 0.90, habitat coefficient 0.91 |
| One shared scale, binary | Joint Laplace | 400 | 1 of 4 | Habitat coefficient 0.89, sigma 0.93 |
| Annual scales, NB2 with site effects | NUTS | 198 | 0 of 24 | 0.91 to 0.97 |
| Annual scales, NB2 with site effects | Joint Laplace | 198 | 15 of 24 | Site-effect SD 0.03, NB2 size 0.42, between-year SD 0.69, typical scale 0.81 |
| Annual scales, NB2 with site effects | Marginal Laplace | 198 | 8 of 24 | Site-effect SD 0.03, NB2 size 0.44, between-year SD 0.88, typical scale 0.94 |
| Annual scales, NB2 with site effects | Marginal Laplace, importance-corrected | 83 | 0 of 24 | 0.89 to 0.99 |

**How to read the table:** Each row is one SBC run. The annual model is the
annual example of `vignette("v15-bayesian-computation")`, with a scale for each year, a between-year SD, and a
random intercept for each site. A quantity failed when the uniformity test of
its ranks gave p < 0.05 after a Bonferroni correction across the run's
quantities. With one shared scale there are 4 quantities (the two
coefficients, the log scale, and the log likelihood). The annual model adds
year effects, each year's scale, the group SDs, the NB2 size, and some
standardized group effects, for 24. The last column is the share of simulated
data sets whose central 95% interval held the true value, which should be near
0.95. It shows the range over all quantities for rows that passed and selected
quantities for rows that failed. Near 0.95, its Monte Carlo standard error is
about 0.01 with 400 or 600 data sets and 0.02 to 0.03 with 59 to 198.

A pass shows only that the check found nothing, and small runs find only
large errors. With 90 data sets, the uniformity test would catch a posterior
shifted by half of its SD 99% of the time and one shifted by 0.3 SD 62% of the
time, but a posterior 20% too narrow only 45% of the time and one 10% too
narrow 16% of the time. With 83 data sets the chances are slightly lower, and
with 600 a posterior 10% too narrow is caught 67% of the time.

The approximations miss the group SDs for a structural reason. Each site's
effect is stored as the site SD times a standard-normal value. A larger SD
lets all 25 of those values shrink toward zero at once, which raises the
posterior density, so the peak of the joint posterior sits at a larger SD than
most of the posterior mass. A Gaussian curve centered at that peak inherits
the shift, and the posterior of the site-effect SD sat above the true value in
nearly every simulated data set. A larger site SD then absorbs variation that
the NB2 size would otherwise describe, so the size is overstated too. The
marginal method integrates the between-year SD on a grid but treats the site
SD as joint Laplace does, so it fails the same way for the site SD.

## References

Modrák, M., Moon, A. H., Kim, S., Bürkner, P., Huurre, N., Faltejsková, K.,
Gelman, A., & Vehtari, A. (2025). Simulation-based calibration checking for
Bayesian computation: The choice of test quantities shapes sensitivity.
*Bayesian Analysis*, 20(2), 461–488. https://doi.org/10.1214/23-BA1404

Säilynoja, T., Bürkner, P.-C., & Vehtari, A. (2022). Graphical test for
discrete uniformity and its applications in goodness-of-fit evaluation and
multiple sample comparison. *Statistics and Computing*, 32(2), 32.
https://doi.org/10.1007/s11222-022-10090-6

Talts, S., Betancourt, M., Simpson, D., Vehtari, A., & Gelman, A. (2018).
Validating Bayesian inference algorithms with simulation-based calibration.
arXiv preprint arXiv:1804.06788, not peer reviewed.
https://doi.org/10.48550/arXiv.1804.06788
