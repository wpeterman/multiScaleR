#' Retrieve diagnostics from multiScaleR objects
#'
#' Returns structured warning/diagnostic information stored on fitted
#' \code{multiScaleR} objects. Diagnostics are populated automatically during
#' \code{\link{multiScale_optim}} and flag potential issues with the
#' optimization result.
#'
#' @param object An object to inspect. Must be of class \code{multiScaleR}.
#'   A Bayesian fit from \code{\link{multiScale_bayes}} stops with a pointer
#'   to \code{\link{diagnose_bayes_scales}}, and other objects stop with an
#'   error.
#' @param ... Additional arguments passed to methods.
#'
#' @return A named list with the following elements:
#' \describe{
#'   \item{\code{max_distance}}{A list describing whether the estimated scale of
#'     effect is more than half of \code{max_D}. Fields include:
#'     \code{triggered} (logical), \code{variables} (names of affected
#'     covariates), \code{effective_distance} (estimated 90\% one-dimensional
#'     kernel distance per covariate, named by covariate; see
#'     \code{\link{kernel_dist}}), \code{max_D} (the limit used), \code{ratio}
#'     (\code{max_D / effective_distance}), and \code{suggested_max_D} (a
#'     recommended minimum \code{max_D} value). Triggered when
#'     \code{max_D / effective_distance < 2}.}
#'   \item{\code{sigma_precision}}{A list describing whether sigma estimates are
#'     imprecise. Fields include: \code{triggered} (logical), \code{variables}
#'     (names of affected covariates), \code{estimate} (sigma means),
#'     \code{se} (standard errors), and \code{se_to_mean} (ratio of SE to
#'     mean). Triggered when \code{SE / Mean >= 0.5} for any covariate. \code{NULL}
#'     when no precision concern was flagged.}
#'   \item{\code{shape_precision}}{Identical structure to \code{sigma_precision}
#'     but for the shape parameter of the exponential power kernel.  \code{NULL}
#'     unless \code{kernel = "expow"} was used and a precision concern arose.}
#'   \item{\code{sample_size}}{A list with \code{fitted_n}, the number of
#'     observations in the final model, and \code{prepared_n}, the number of
#'     observations in the preparation object, or model rows for repeated-site
#'     \code{unmarked} data. For \code{unmarked} fits, \code{prepared_sites}
#'     is the number of distinct spatial sites in the preparation object.
#'     \code{triggered} is \code{TRUE}
#'     when the fitted model uses fewer observations. Candidate scales that
#'     change the initial model's sample are rejected during optimization.}
#'   \item{\code{start_stall}}{For the default refit backend, present only when
#'     the optimizer returned its starting values, so the reported scales are
#'     those starts. A search from the default start of
#'     \code{start_strategy = "single"} is flagged whenever it returns that
#'     start. A user-supplied, screened, or grid start may already be an
#'     optimum, so it is flagged only when the search stopped after one
#'     evaluation, when a refit next to the start failed, or when the search
#'     ended with a nonzero \code{optim()} code and no usable curvature at the
#'     start. Fields include \code{reason}, \code{screened}
#'     (whether the start came from \code{start_strategy = "screen"} or
#'     \code{"grid"}),
#'     \code{start} (starting sigma values in map units),
#'     \code{function_evaluations}, and \code{message}, which names the remedy.
#'     \code{reason} is \code{"hard_radius"} when every optimized scale is a
#'     hard radius, as under \code{kernel = "fixed"}. Its likelihood changes in
#'     steps, so the gradient is zero almost everywhere. \code{reason} is
#'     \code{"refit_failed"} when no refitted model gave a finite
#'     log-likelihood at the start. A glmmTMB model with a
#'     non-positive-definite Hessian reports none. \code{reason} is
#'     \code{"refit_failed_near_start"} when the start refit but a refit next
#'     to it failed, so the search could not take a step. This usually means a
#'     variance component or a dispersion parameter sits at its boundary.
#'     \code{reason} is \code{"no_progress"} otherwise. A warning gives the same message when
#'     the fit is made, and \code{print()} and \code{summary()} repeat it.}
#'   \item{\code{start_grid}}{For the default refit backend, present when the
#'     search started from \code{start_strategy = "grid"} (the default when
#'     every optimized scale is a smooth kernel bandwidth and no \code{par} is
#'     supplied). \code{method} is
#'     \code{"grid"} for a coarse grid of sigma values (one, two, or three
#'     optimized scales) or \code{"scan"} for 7-value scans of each sigma in
#'     turn (four or more). \code{points} is the number of refits used to
#'     choose the start, and \code{start} holds the chosen starting sigma
#'     values in map units. For a grid, \code{grid} is a data frame with one
#'     column of sigma values (map units) per optimized covariate and the
#'     \code{log_likelihood} at each point; a failed refit scores
#'     \code{-Inf}. Points far from the estimate with log-likelihoods close
#'     to the fitted one suggest a flat or multimodal likelihood surface.
#'     \code{triggered} is always \code{FALSE}.}
#'   \item{\code{refit_hessian}}{For the default refit backend, retains
#'     the outer curvature status and active smooth-parameter mask. A bound table
#'     records estimates, lower/upper bounds in reporting units, and bound flags.
#'     An active parameter within \code{1e-5} log units of a positive bound
#'     loses its outer Wald SE. The other active parameters keep Wald SEs from
#'     their own Hessian block, holding the bounded parameters fixed;
#'     \code{conditional_on} names the bounded parameters when that happens.
#'     A zero lower bound is flagged
#'     only when reached. The original curvature status is retained separately.
#'     A status of \code{"hessian_includes_failed_refit"} means a refit failed
#'     at one of the finite-difference points used for the Hessian, so its
#'     curvature reflects the failure penalty; Wald SEs are withheld and a
#'     warning is given.
#'     This is a numerical support flag, not a test of identification or a
#'     calibrated confidence limit. Native coefficient covariance and parameter
#'     counts are unchanged.}
#'   \item{\code{radius_profile}}{For a declared radius grid, one row per
#'     combination. \code{radius}, or one \code{radius:<predictor>} column per
#'     hard radius, uses map units. Any \code{sigma:<predictor>} and
#'     \code{shape:<predictor>} columns hold the reoptimized smooth bandwidths
#'     in map units and unitless shapes, respectively. The table also reports
#'     native \code{log_likelihood}, \code{status} (scored or failed), any
#'     failure \code{message}, and a logical \code{selected} flag. With smooth
#'     predictors, \code{smooth_starts} holds a table of optimizer and
#'     convergence diagnostics for each combination that reached the
#'     smooth search. An all-failed search carries the profile table on the
#'     error condition.}
#'   \item{\code{profile_glm}}{Present for both opt-in analytic GLM backends.
#'     Includes \code{uncertainty_available}, explanatory \code{reasons},
#'     \code{weak_identifiability}, \code{boundary}, \code{condition_number},
#'     log-kernel standard errors, competing-mode flags, and attempted/eligible
#'     start counts. \code{scale_se_conditional_on} names kernel parameters at
#'     a search bound that the reported scale SEs hold fixed.
#'     \code{joint_conditional_on} names the bounded kernel parameters that
#'     joint covariance and joint prediction uncertainty hold fixed. When it
#'     is not empty, \code{vcov()} and
#'     \code{predict(uncertainty = "joint")} are available even though
#'     \code{uncertainty_available} is \code{FALSE}.
#'     \code{poisson_limit} marks negligible fitted NB2 extra variance; \code{poisson_compatible} and \code{poisson_deviance} compare
#'     the NB2 fit with a Poisson fit at the selected kernel scales. See
#'     \code{\link{multiScale_optim}} for thresholds and limitations.}
#'   \item{\code{joint_mixed}}{Present for \code{backend = "joint_mixed"}.
#'     \code{triggered} is \code{TRUE} when any scale SE is withheld.
#'     Includes attempted and eligible start counts and a \code{boundary} flag.
#'     \code{scale_se_status} is \code{"available"}, \code{"partial"},
#'     \code{"withheld"}, or the reason every scale SE is missing, such as
#'     \code{"hessian_not_positive_definite"} or \code{"all_scales_at_bound"}.
#'     \code{pd_hessian} records whether the selected start's joint Hessian was
#'     positive definite. \code{log_scale_se} holds the reported log-scale
#'     SEs, \code{scale_se_reasons} gives \code{"available"} or the reason for
#'     each scale, and \code{scale_se_conditional_on} names scales at a search
#'     bound that the other SEs hold fixed. \code{uncertainty_available} is
#'     \code{FALSE} because coefficient and prediction uncertainty condition on
#'     the selected scales.}
#' }
#'
#' @details
#' These diagnostics are evaluated automatically at the end of
#' \code{\link{multiScale_optim}}. Console warnings are printed when any
#' diagnostic is triggered and \code{verbose = TRUE}. \code{diagnostics()} provides programmatic access
#' to the same information without re-running the model.
#' These stored diagnostics retain the historical 1D 90\% distance and
#' threshold, independently of the new 2D reporting default in plots and
#' summaries. Changing \code{dimension} when reporting a fit does not
#' recompute its stored diagnostics. Use \code{kernel_dist(object)} to inspect
#' the ideal planar radius separately.
#'
#' When \code{max_distance} is triggered, consider re-running
#' \code{\link{kernel_prep}} with a larger \code{max_D} value. The suggested
#' minimum is stored in \code{suggested_max_D}.
#'
#' When \code{sigma_precision} is triggered, the variable may not have a
#' meaningful scale of effect, or the data may be insufficient to estimate it
#' precisely. Interpret affected covariates with caution.
#'
#' @seealso \code{\link{multiScale_optim}}, \code{\link{kernel_prep}}
#'
#' @examples
#' \donttest{
#' data('pts')
#' data('count_data')
#' hab <- terra::rast(system.file('extdata', 'hab.tif', package = 'multiScaleR'))
#'
#' kernel_inputs <- kernel_prep(pts = pts,
#'                              raster_stack = hab,
#'                              max_D = 250,
#'                              kernel = 'gaussian')
#'
#' mod <- glm(y ~ hab, family = poisson, data = count_data)
#' opt <- multiScale_optim(fitted_mod = mod, kernel_inputs = kernel_inputs)
#'
#' ## Access diagnostics
#' diag <- diagnostics(opt)
#' diag$max_distance$triggered
#' diag$sigma_precision
#' }
#'
#' @export
#' @noMd
diagnostics <- function(object, ...) {
  UseMethod("diagnostics")
}


#' @rdname diagnostics
#' @export
diagnostics.multiScaleR <- function(object, ...) {
  if (!is.null(object$diagnostics)) {
    return(object$diagnostics)
  }

  list(
    max_distance = NULL,
    sigma_precision = NULL,
    shape_precision = NULL,
    sample_size = NULL
  )
}


# Bayesian fits keep their own convergence and sampling checks.
#' @rdname diagnostics
#' @export
diagnostics.multiScaleR_bayes <- function(object, ...) {
  stop("diagnostics() reads fits from multiScale_optim(). For a Bayesian fit ",
       "from multiScale_bayes(), use diagnose_bayes_scales() for the scale ",
       "chains and summary() for the posterior.", call. = FALSE)
}


#' @rdname diagnostics
#' @export
diagnostics.default <- function(object, ...) {
  stop("diagnostics() needs a multiScaleR fit from multiScale_optim(), not an ",
       "object of class `", class(object)[1L], "`.", call. = FALSE)
}
