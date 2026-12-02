# Command-line driver for long simulation-based calibration (SBC) runs of
# multiScale_bayes(), with the configurations and seeds of the 2026-11-30
# evaluation (README.md). Developer script, not part of the package.
#
# Run from the package root with the build under test installed, for example
# in a private library named by R_LIBS:
#
#   Rscript tools/validation/sbc/run_sbc.R run <config> <method> <first> <last> <out_dir>
#   Rscript tools/validation/sbc/run_sbc.R summarize <out_dir>
#
# `run` fits simulations <first> to <last> of one configuration and method
# and writes one file per simulation to <out_dir>/<config>__<method>/. Files
# that already exist are skipped, so a stopped run resumes, and several
# processes can share one configuration by taking disjoint ranges.
# `summarize` writes uniformity tables (all ranked fits, and fits that passed
# their own checks) and ECDF figures for every run folder in <out_dir>.
#
# Configurations (all on the bundled annual example, 100 site-year rows; the
# priors are the same for simulation and fitting, as SBC requires):
#   S1_pois   count ~ habitat, one shared scale, Poisson
#   S1_binom  count ~ habitat (0/1 response), one shared scale, binomial
#   S2_nb2    count ~ habitat + factor(year) + (1 | site),
#             scales habitat = ~1 + (1 | year), NB2
# Methods: nuts_default, slice_default, laplace, marginal, marginal_is.
# Seeds: simulation d of configuration c uses 1e6 * c + d to simulate,
# 100000 + d to fit, and 300000 + d to break rank ties, so every method sees
# the same simulated data sets.

library(multiScaleR)
Sys.setenv(OMP_NUM_THREADS = 1)   # one numerical thread per process
source(file.path("tools", "validation", "sbc", "sbc_stats.R"))
source(file.path("tools", "validation", "sbc", "sbc_bayes.R"))

configs <- list(
  S1_pois = list(formula = count ~ habitat, scales = list(habitat = ~1),
                 family = "poisson"),
  S1_binom = list(formula = count ~ habitat, scales = list(habitat = ~1),
                  family = "binomial"),
  S2_nb2 = list(formula = count ~ habitat + factor(year) + (1 | site),
                scales = list(habitat = ~1 + (1 | year)), family = "nbinom2"))
# beta_sd = 1 replaces the default 2.5 so that prior draws give plausible
# counts; every other prior stays at its default.
priors <- list(scale_median = 250, beta_sd = 1)
methods <- list(
  nuts_default = list(method = "sample"),
  slice_default = list(method = "slice"),
  laplace = list(method = "laplace", laplace_draws = 2000L),
  marginal = list(method = "marginal", laplace_draws = 2000L),
  marginal_is = list(method = "marginal", laplace_draws = 2000L,
                     control = list(correction = "importance")))

args <- commandArgs(trailingOnly = TRUE)
if (!length(args) || !args[1] %in% c("run", "summarize"))
  stop("Usage: run_sbc.R run <config> <method> <first> <last> <out_dir> | summarize <out_dir>",
       call. = FALSE)
cat("multiScaleR", as.character(packageVersion("multiScaleR")), "| PID", Sys.getpid(), "\n")

if (args[1] == "run") {
  cfg_name <- args[2]
  method_key <- args[3]
  stopifnot(cfg_name %in% names(configs), method_key %in% names(methods))
  cfg <- configs[[cfg_name]]
  m <- methods[[method_key]]
  cfg_index <- match(cfg_name, names(configs))
  example <- readRDS(system.file("extdata", "bayesian-annual-example.rds",
                                 package = "multiScaleR"))
  dat <- example$data
  # The template response only fixes the design; binary models need 0/1
  # values to be prepared.
  if (cfg$family == "binomial")
    dat$count <- as.integer(dat$count > stats::median(dat$count))
  out <- do.call(sbc_bayes, c(list(formula = cfg$formula, inputs = example$inputs,
    data = dat, scales = cfg$scales, family = cfg$family, row_id = "site_year",
    priors = priors, thin = 99L, simulations = seq.int(as.integer(args[4]), as.integer(args[5])),
    seeds = function(d) c(simulate = 1000000L * cfg_index + d, fit = 100000L + d,
                          rank = 300000L + d),
    out_dir = file.path(args[6], paste0(cfg_name, "__", method_key))), m))
  print(out$fits[c("simulation", "seconds", "passed", "n_warnings")], row.names = FALSE)
}

if (args[1] == "summarize") {
  runs <- list.dirs(args[2], recursive = FALSE)
  runs <- runs[grepl("__", basename(runs))]
  for (run in runs) {
    out <- sbc_collect(run, settings = list(method = basename(run)))
    for (passed_only in c(FALSE, TRUE)) {
      s <- summary(out, passed_only = passed_only)
      utils::write.csv(cbind(run = basename(run), s$outcome, s$uniformity),
        file.path(run, if (passed_only) "uniformity_passed.csv" else "uniformity_all.csv"),
        row.names = FALSE)
    }
    print(summary(out))
    grDevices::png(file.path(run, "ecdf.png"), width = 1200, height = 900, res = 110)
    plot(out, type = "ecdf")
    grDevices::dev.off()
  }
}
