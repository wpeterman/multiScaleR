#' Covariance Matrix for a Distance-Removal Model with a Fixed-Range Field
#'
#' Return the covariance matrix of the coefficients of a model fitted by
#' [fit_gdr_response_field()]. The matrix is retained from the fit, so this
#' method does not rerun TMB. It matches `coef()` on the link scale and keeps
#' the covariances between components and between the fixed coefficients and
#' the field values.
#'
#' @param object An [unmarkedFitGDRField][unmarkedFitGDRField-class] returned
#'   by [fit_gdr_response_field()].
#' @param type Optional character naming one component: `"lambda"`
#'   (abundance), `"dist"` (distance) or `"rem"` (removal). If omitted, all
#'   components are returned together, in the order of `coef(object)`.
#' @param altNames Logical, default `TRUE`. `TRUE` labels rows and columns
#'   with component prefixes, such as `lambda(Int)`, as `coef()` does.
#' @param method Character. Only `"hessian"`, the default, is available. It
#'   returns the covariance computed from the curvature of the likelihood
#'   during fitting. Bootstrap covariance is not available for this model.
#' @param fixedOnly Logical, default `TRUE`. `TRUE` returns the fixed
#'   regression coefficients only. `FALSE` adds the field value of every block
#'   (labeled `lambda(b_lambda)`) and any observer intercepts in the distance
#'   component.
#' @param ... Not used. Unrecognized arguments stop the call.
#' @return A square numeric matrix with row and column names matching
#'   `coef(object, type, altNames = altNames, fixedOnly = fixedOnly)`. Entries
#'   are on the link scale of each coefficient: log for abundance and
#'   distance, logit for removal. Block field values are physical deviations
#'   on the log density scale, not TMB's internal whitened values. The square
#'   roots of the diagonal are the standard errors.
#' @details
#' The log SDs of the random effects are estimated parameters, but they are
#' not rows of this matrix. Use `unmarked::sigma(object)` to see the field SD
#' with its confidence limits.
#'
#' The matrix treats the ecological scales of effect and the correlation
#' range as known, and it contains no observation noise. `confint()` uses it
#' for normal (Wald) intervals, and
#' [predict()][predict,unmarkedFitGDRField-method] uses it for standard
#' errors.
#' @seealso [fit_gdr_response_field()], [unmarkedFitGDRField-class],
#'   [predict,unmarkedFitGDRField-method]
#' @examples
#' # Fitting a field takes several seconds, so the examples of
#' # fit_gdr_response_field() call vcov() on a fitted field:
#' # example("fit_gdr_response_field", package = "multiScaleR")
#' @importMethodsFrom unmarked vcov
#' @md
#' @export
methods::setMethod("vcov", "unmarkedFitGDRField", function(object, type,
    altNames = TRUE, method = "hessian", fixedOnly = TRUE, ...) {
  field <- .msr_gdr_field_guard(object)
  validate_scalar_logical(altNames, "altNames")
  validate_scalar_logical(fixedOnly, "fixedOnly")
  if (!identical(method, "hessian") || length(list(...)))
    stop("Only retained joint GDR field covariance is qualified; field bootstrap needs separate validation.", call. = FALSE)
  components <- if (missing(type)) names(field$bases) else type
  if ((!missing(type) && length(type) != 1L) || !is.character(components) || anyNA(components) ||
      any(!components %in% names(field$bases)) || anyDuplicated(components))
    stop("Supply one active GDR regression component or omit type.", call. = FALSE)
  point <- field$point
  indices <- unlist(lapply(components, function(name)
    c(which(names(point) == paste0("beta_", name)),
      if (!fixedOnly) which(names(point) == paste0("b_", name)))), use.names = FALSE)
  labels <- if (missing(type)) names(unmarked::coef(object, altNames = altNames, fixedOnly = fixedOnly)) else
    names(unmarked::coef(object, type = type, altNames = altNames, fixedOnly = fixedOnly))
  if (length(indices) != length(labels)) stop("Native coefficient covariance labels changed.", call. = FALSE)
  G <- matrix(0, length(indices), length(point))
  G[cbind(seq_along(indices), indices)] <- 1
  lambda <- which(names(point) == "b_lambda")
  rows <- match(lambda, indices)
  if (any(!is.na(rows))) G[rows[!is.na(rows)], lambda] <- field$lower[!is.na(rows), , drop = FALSE]
  covariance <- G %*% field$joint_covariance %*% t(G)
  dimnames(covariance) <- list(labels, labels)
  covariance
})

#' @rdname unmarkedFitGDRField-class
#' @param parm,type,level,method Arguments of `confint()`. `type` names the
#'   component (`"lambda"`, `"dist"` or `"rem"`), `parm` optionally selects
#'   coefficients within it, and `level` is the confidence level (default
#'   0.95). `method = "normal"` (the default) gives Wald intervals from the
#'   retained covariance. `method = "profile"` stops for this class.
#' @importMethodsFrom unmarked confint
#' @export
methods::setMethod("confint", "unmarkedFitGDRField", function(object, parm,
    level = .95, type, method = c("normal", "profile")) {
  .msr_gdr_field_guard(object)
  method <- match.arg(method)
  if (method != "normal")
    stop("Spatial GDR profile intervals require separate field qualification.", call. = FALSE)
  methods::callNextMethod()
})
