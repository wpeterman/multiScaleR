#' Fitted Distance-Removal Model with a Fixed-Range Abundance Field
#'
#' The class of object returned by [fit_gdr_response_field()]. It extends the
#' `unmarkedFitGDR` class of `unmarked` with one slot, `response_field`, which
#' holds the field geometry, the covariance retained from the fit and its
#' diagnostics. Most `unmarked` methods work as usual. The methods listed
#' below are replaced or stopped because the inherited versions do not handle
#' the correlated field.
#'
#' @slot response_field A named list. The elements you are most likely to
#'   read are:
#'   * `definition`: the field definition, with `covariance`
#'     (`"exponential"`), the supplied `range`, `range_estimated` (always
#'     `FALSE`), the linear `units` of the CRS, `state_count` (the number of
#'     blocks) and `survey_count`.
#'   * `coords`: the survey coordinates supplied to [fit_gdr_response_field()],
#'     one row per survey. `block` gives each survey's block number, and `crs`
#'     holds the CRS as WKT text.
#'   * `point`: the complete parameter vector at the optimum, named by TMB
#'     block. It holds the fixed coefficients (`beta_*`, link scale), the log
#'     SDs (`lsigma_*`) and the block deviations in their internal whitened
#'     form (`b_lambda`).
#'   * `joint_covariance`: the covariance matrix of `point`, the inverse of the
#'     joint precision returned by `TMB::sdreport()`.
#'   * `lower`: the lower Cholesky factor of the block correlation matrix.
#'     Multiplying the whitened deviations by `lower` gives the physical field
#'     values reported by `coef()`.
#'   * `diagnostics`: the checks of the selected start, such as `pdHess`,
#'     `maximum_absolute_gradient`, `conditional_latent_maximum_absolute_gradient`
#'     and `conditional_latent_Newton_decrement`.
#'   * `settings`: the evaluated `tmb_settings`. `audit_file` is the path of the
#'     final audit record, and `max_memory_mb` is the planning budget used by
#'     `predict()`.
#'
#'   The remaining elements are frozen design recipes and SHA-256 fingerprints.
#'   Every method checks them before use and stops if any has changed, so do
#'   not edit this slot.
#' @param object,fitted A fitted `unmarkedFitGDRField` object.
#' @param nsim,seed Not used. `simulate()` stops for this class.
#' @param ... Not used. The stopped methods ignore extra arguments.
#' @details
#' # Methods for this class
#'
#' | Method | Behavior |
#' |:---|:---|
#' | `coef()`, `logLik()`, `unmarked::sigma()`, `summary()` | Inherited from `unmarked`. Field values reported by `coef(fixedOnly = FALSE)` are physical deviations on the log density scale |
#' | `predict()` | Replaced. See [predict,unmarkedFitGDRField-method] |
#' | `vcov()` | Replaced. See [vcov,unmarkedFitGDRField-method] |
#' | `confint()` | Normal (Wald) intervals from the retained covariance. `method = "profile"` stops |
#' | `update()` | Stops. Refit through [make_gdr_refitter()], which keeps the field |
#' | `simulate()`, `profile()`, `ranef()` | Stop. They are not available for this class |
#'
#' See [fit_gdr_response_field()] for a table that locates each parameter and
#' its scale, and `vignette("v12-distance-removal", package = "multiScaleR")`
#' for a worked example.
#' @seealso [fit_gdr_response_field()], [make_gdr_refitter()],
#'   [response_field_geometry()]
#' @examples
#' # The class extends unmarkedFitGDR, and through it unmarkedFit, with one
#' # slot, response_field
#' methods::showClass("unmarkedFitGDRField")
#'
#' # Fitting a field takes several seconds, so the examples of
#' # fit_gdr_response_field() call the methods of this class on one fit:
#' # example("fit_gdr_response_field", package = "multiScaleR")
#' @importClassesFrom unmarked unmarkedFit
#' @md
#' @exportClass unmarkedFitGDRField
#' @name unmarkedFitGDRField-class
methods::setClass("unmarkedFitGDRField", contains = "unmarkedFitGDR",
  slots = c(response_field = "list"))

