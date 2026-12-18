.analysis_model <- function(model) {
  if (inherits(model, "fit_clogit") &&
      is.list(model) &&
      !is.null(model$model)) {
    return(model$model)
  }

  model
}


.has_nested_analysis_model <- function(model) {
  !identical(.analysis_model(model), model)
}


.model_predictors <- function(model) {
  # The combined native GAM terms include inputs from every linear predictor.
  if (inherits(model, "gam") && is.list(model$pterms) &&
      !inherits(model$pterms, "terms"))
    return(.msr_active_formula_variables(stats::terms(model)))
  vars <- tryCatch(
    unname(unlist(find_predictors(model))),
    error = function(e) character()
  )

  if (class(model)[1L] %in% c("lm", "glm", "negbin", "coxph", "clogit")) {
    # Native terms decide membership; retain the existing recognized order so
    # predictor discovery does not reorder established spatial parameter blocks.
    tt <- tryCatch(stats::terms(model), error = function(e) NULL)
    if (inherits(tt, "terms")) {
      active <- .msr_active_formula_variables(tt)
      return(unique(c(intersect(vars, active), setdiff(active, vars))))
    }
  }
  if (length(vars) > 0) {
    # A variable shared by two linear predictors (for example the count and
    # zero parts of pscl::zeroinfl()) is one data column and takes one scale.
    return(unique(vars))
  }

  formula <- try(stats::formula(model), silent = TRUE)
  if (inherits(formula, "try-error") || length(formula) < 2) {
    return(character())
  }

  response_vars <- if (length(formula) >= 3) {
    all.vars(formula[[2]])
  } else {
    character()
  }
  setdiff(all.vars(formula), response_vars)
}


# unmarked fits differ in whether they retain one formula or a list of
# component formulas. Only variables in the fitted formulas can be optimized.
.unmarked_model_formulas <- function(model) {
  if (methods::is(model, "unmarkedFitGDR")) return(.msr_gdr_active_formulas(model))
  collect_formulas <- function(x) {
    if (inherits(x, "formula")) return(list(x))
    if (is.list(x)) return(do.call(c, lapply(x, collect_formulas)))
    list()
  }
  formulas <- list()
  slots <- methods::slotNames(model)
  if ("formula" %in% slots) formulas <- c(formulas, list(model@formula))
  if ("formlist" %in% slots) formulas <- c(formulas, model@formlist)
  formulas <- collect_formulas(formulas)
  if (length(formulas) == 0L) {
    stop("Could not recover formulas from this unmarked model class: ",
         class(model)[1], call. = FALSE)
  }
  formulas
}

.unmarked_model_predictors <- function(model) {
  if (methods::is(model, "unmarkedFitGDR")) return(.msr_gdr_model_predictors(model))
  unique(unlist(lapply(.unmarked_model_formulas(model), all.vars), use.names = FALSE))
}

# Resolve every model row to exactly one prepared spatial site. The model may
# repeat site keys (for example, once per year); prepared keys must be unique.
.unmarked_site_map <- function(site_covs, join_by, n_sites,
                               prepared_ids = NULL) {
  if (is.null(join_by)) {
    if (nrow(site_covs) != n_sites) {
      stop("The unmarked model has ", nrow(site_covs), " site-covariate rows but ",
           n_sites, " prepared spatial sites. Supply `join_by` with one key row per prepared site and matching key columns in `siteCovs`.",
           call. = FALSE)
    }
    model_ids <- row.names(site_covs)
    if (length(prepared_ids) == n_sites && !anyNA(prepared_ids) &&
        !anyDuplicated(prepared_ids) &&
        setequal(as.character(prepared_ids), model_ids) &&
        !identical(as.character(prepared_ids), model_ids)) {
      stop("Unmarked site-covariate row IDs do not match the prepared spatial site order. Supply `join_by` with explicit site keys.",
           call. = FALSE)
    }
    return(seq_len(n_sites))
  }
  if (!is.data.frame(join_by) || ncol(join_by) == 0L || nrow(join_by) != n_sites ||
      anyDuplicated(names(join_by))) {
    stop("`join_by` must be a data frame with one or more named key columns and exactly one row per prepared spatial site.",
         call. = FALSE)
  }
  keys <- names(join_by)
  if (any(!nzchar(keys)) || !all(keys %in% names(site_covs))) {
    stop("Columns in `join_by` must also be present in the unmarked site covariates.",
         call. = FALSE)
  }
  if (anyNA(join_by) || anyNA(site_covs[keys])) {
    stop("`join_by` and matching unmarked site-covariate keys cannot contain missing values.",
         call. = FALSE)
  }
  if (anyDuplicated(join_by)) {
    stop("Each prepared spatial site must have a unique key row in `join_by`.",
         call. = FALSE)
  }
  # merge is used only to calculate indices. It never replaces siteCovs or
  # changes the row order that must stay paired with the response matrix.
  temporary <- make.unique(c(keys, ".msr_model_row", ".msr_prepared_row"))
  model_col <- temporary[length(keys) + 1L]
  prepared_col <- temporary[length(keys) + 2L]
  left <- site_covs[keys]
  left[[model_col]] <- seq_len(nrow(left))
  right <- join_by
  right[[prepared_col]] <- seq_len(nrow(right))
  matched <- merge(left, right, by = keys, sort = FALSE, all.x = TRUE)
  if (nrow(matched) != nrow(site_covs) || anyNA(matched[[prepared_col]])) {
    stop("Every unmarked site-covariate key must match exactly one row of `join_by`.",
         call. = FALSE)
  }
  matched[[prepared_col]][order(matched[[model_col]])]
}


.model_data <- function(model, ...) {
  dat <- suppressWarnings(tryCatch(
    get_data(model, ...),
    error = function(e) NULL
  ))
  # A call whose data argument names an object that no longer exists can make
  # data recovery return whatever that name now refers to, for example the
  # utils::data() function. Only a data frame is model data.
  if (!is.null(dat) && !is.data.frame(dat)) dat <- NULL
  # Some insight/survival combinations rename a saved conditional-logistic
  # response to `x`. Reconstruct its original name from the retained frame
  # before accepting data that cannot be used to refit the model.
  if (inherits(model, "coxph")) {
    formula <- stats::formula(model)
    response <- formula[[2L]]
    # Limit recovery to the constant-time, direct-response contract used by
    # clogit. Do not invert transformed event times or response expressions.
    direct_response <- is.call(response) && length(all.vars(response)) == 1L &&
      is.symbol(response[[length(response)]])
    required <- all.vars(formula)
    if (direct_response && (is.null(dat) || !all(required %in% names(dat)))) {
      # A recovery attempt; failure keeps the data found above.
      recovered <- suppressWarnings(extract_model_data(model))
      if (!is.null(recovered) && all(required %in% names(recovered))) {
        dat <- recovered
      }
    }
  }
  .msr_fitted_kernel_data(model, .msr_complete_training_data(model, dat))
}


# Models built by the analytic backends (.msr_profile_conditional_model())
# keep the starting model's call, so the data recovered through that call
# hold the kernel covariates at the kernel_prep() starting sigma. Replace those
# columns with the values the model was fitted to, matched by row name, or by
# position when the recovered rows are the model rows under other names.
# Rows that cannot be aligned give NULL, so callers fall back to the model
# frame instead of silently using the starting values.
.msr_fitted_kernel_data <- function(model, dat) {
  kernel <- attr(model, "msr_kernel_data", exact = TRUE)
  # Fits saved before these values were stored (multiScaleR 1.2.0 and
  # earlier): their retained model frame holds the fitted values of every
  # covariate that enters the formula by name. Other numeric columns of the
  # frame equal the recovered data, so replacing them changes nothing.
  if (is.null(kernel) && inherits(model, "msr_conditional_glm") &&
      is.data.frame(model$model) && is.data.frame(dat)) {
    plain <- vapply(model$model, function(v) is.numeric(v) && is.null(dim(v)), logical(1))
    kernel <- model$model[intersect(names(model$model)[plain], names(dat))]
  }
  if (!is.data.frame(kernel) || !ncol(kernel) || !is.data.frame(dat)) return(dat)
  rows <- match(row.names(dat), row.names(kernel))
  if (anyNA(rows)) {
    if (nrow(dat) != nrow(kernel)) return(NULL)
    rows <- seq_len(nrow(dat))
  }
  dat[names(kernel)] <- kernel[rows, , drop = FALSE]
  dat
}


# Raw formula inputs of a native (non-unmarked) model: response, predictors,
# strata and offset inputs. Used to decide which training columns a refitted
# model must keep so that effect curves and maps can rebuild its predictors.
.msr_raw_formula_variables <- function(model) {
  vars <- tryCatch(all.vars(stats::formula(model)), error = function(e) character())
  call <- tryCatch(stats::getCall(model), error = function(e) NULL)
  # Some fitters drop special terms from the stored formula (survival moves
  # cluster(id) out of it), but a refit replays the call's own formula.
  call_formula <- if (is.call(call)) call$formula else NULL
  if (inherits(call_formula, "formula") ||
      (is.call(call_formula) && identical(call_formula[[1L]], as.name("~"))))
    vars <- c(vars, all.vars(call_formula))
  # Arguments that model.frame() evaluates in the data, including survival's
  # cluster(id), which coxph() rewrites from the formula into `cluster = id`.
  if (is.call(call))
    for (arg in c("offset", "weights", "subset", "cluster", "id", "istate"))
      if (!is.null(call[[arg]])) vars <- c(vars, all.vars(call[[arg]]))
  unique(vars)
}


# Add retained raw training columns to recovered model data. A refitted
# model's call names internal data (for example `data = data`), and some
# classes keep only evaluated expressions such as cos(ta_), so a few raw
# inputs can be unrecoverable from the model itself. multiScaleR stores only
# those columns (see .msr_retain_training_data()) and restores them here,
# matched by row name.
.msr_complete_training_data <- function(model, dat) {
  stored <- attr(model, "msr_training_data", exact = TRUE)
  if (!is.data.frame(stored) || !ncol(stored)) return(dat)
  if (is.null(dat)) return(stored)
  extra <- setdiff(names(stored), names(dat))
  if (!length(extra)) return(dat)
  rows <- match(row.names(dat), row.names(stored))
  if (anyNA(rows)) {
    if (nrow(dat) != nrow(stored)) return(dat)
    rows <- seq_len(nrow(dat))
  }
  dat[extra] <- stored[rows, extra, drop = FALSE]
  dat
}


# Keep the raw training columns a refitted native model cannot return. Nothing
# is stored when model data recovery already finds every raw formula input,
# so ordinary lm/glm/mixed-model fits are unchanged. A model with no
# recoverable data (for example nlme::gls, whose call names internal data)
# keeps the whole training data frame.
.msr_retain_training_data <- function(model, data) {
  analysis <- .analysis_model(model)
  if (!is.data.frame(data) || !is.list(analysis) ||
      methods::is(analysis, "unmarkedFit")) return(model)
  recovered <- suppressWarnings(.model_data(analysis))
  keep <- if (is.null(recovered)) names(data) else
    setdiff(intersect(.msr_raw_formula_variables(analysis), names(data)),
            names(recovered))
  if (!length(keep)) return(model)
  attr(analysis, "msr_training_data") <- data[, keep, drop = FALSE]
  if (.has_nested_analysis_model(model)) {
    model$model <- analysis
    return(model)
  }
  analysis
}


# `new_formula`, when given, replaces the call's formula, as
# update(formula. = ) does; .msr_joint_offset_model() uses it.
.refit_from_call <- function(model, data, replay_environment = NULL,
                             new_formula = NULL) {
  refit_call <- try(stats::getCall(model), silent = TRUE)
  if (inherits(refit_call, "try-error") || is.null(refit_call)) {
    refit_call <- model$call
  }

  if (is.null(refit_call) || !is.call(refit_call)) {
    stop("The model does not contain a reusable fitting call.", call. = FALSE)
  }

  # Bind the new data as `data` even when the call has no data argument, as
  # update() does. A call replayed without it would refit the original
  # variables at every candidate scale.
  refit_call$data <- quote(data)

  fit_fun <- refit_call[[1]]
  if (is.symbol(fit_fun)) {
    fun_name <- as.character(fit_fun)
    pkg <- extract_call_function_package(model)
    if (is.null(pkg) && inherits(model, c("coxph", "clogit"))) {
      pkg <- "survival"
    }

    if (!is.null(pkg) &&
        requireNamespace(pkg, quietly = TRUE) &&
        exists(fun_name, envir = asNamespace(pkg), mode = "function",
               inherits = FALSE)) {
      refit_call[[1]] <- as.call(
        list(as.name("::"), as.name(pkg), as.name(fun_name))
      )
    }
  }

  if (!is.environment(replay_environment)) {
    replay_environment <- parent.frame()
    if (identical(class(model)[1L], "glmmTMB")) {
      # A reusable native call can contain locally bound family/start/map/control
      # objects. Resolve them where the retained formula was created, while the
      # replacement data argument remains bound explicitly for this refit.
      replay_environment <- environment(stats::formula(model))
      if (!is.environment(replay_environment))
        stop("Native glmmTMB refitting requires its retained formula environment.", call. = FALSE)
    }
  }
  if (is.null(new_formula)) {
    refit_call <- .msr_fill_call_formula(refit_call, model, replay_environment)
  } else {
    refit_call$formula <- new_formula
  }
  eval(refit_call, envir = list(data = data), enclos = replay_environment)
}


# A formula given to the fitting function in a variable or an expression is
# stored in the call as that name or expression. glm(formula, ...) inside a
# helper whose argument is `formula` stores `formula = formula`. Where the
# call is replayed, the name can find nothing (the helper's frame is gone), a
# function (stats::formula()), or a different formula of the same name.
# Replay such calls with the model's own formula, the value the argument had
# when the model was fitted. A formula written in the call replays as it is.
.msr_fill_call_formula <- function(call, model, env) {
  given <- call$formula
  if (is.null(given) || inherits(given, "formula") ||
      (is.call(given) && identical(given[[1L]], as.name("~"))))
    return(call)
  form <- tryCatch(stats::formula(model), error = function(e) NULL)
  if (!inherits(form, "formula")) return(call)
  if (!is.environment(environment(form))) environment(form) <- env
  call$formula <- form
  call
}


# The environment in which a model's call was evaluated: the workspace for a
# model fitted at top level, or the frame of the function that fitted it
# (including lapply()). The model's formula keeps that environment. Returns
# NULL for glmmTMB fits, for calls without a data argument, and for models
# fitted by package code, which are refitted through update() first.
.msr_call_environment <- function(model) {
  if (identical(class(model)[1L], "glmmTMB")) return(NULL)
  call <- tryCatch(stats::getCall(model), error = function(e) NULL)
  if (!is.call(call) || is.null(call$data)) return(NULL)
  env <- tryCatch(environment(stats::formula(model)), error = function(e) NULL)
  if (!is.environment(env) || isNamespace(env) ||
      identical(env, baseenv()) || identical(env, emptyenv()))
    return(NULL)
  env
}


# Refit `model` to `data`, optionally with a replacement formula (whose
# environment should be the model's own; see .msr_joint_offset_model()).
# Local names here stay clear of `formula`: the fallback replay below looks
# up the call's names in this frame.
.update_model_data <- function(model, data, new_formula = NULL) {
  # Replay the model's call where the model was fitted, with the new data
  # bound explicitly as `data`. update() evaluates the call in this
  # function's frame, whose names run through the package namespace, its
  # imports, and base before they reach the workspace. A workspace object
  # with the name of a base or imported function then loses to it (`nAGQ = q`
  # finds base::q()), and a model fitted inside a function cannot see the
  # local objects its call names.
  call_env <- .msr_call_environment(model)
  replay_error <- NULL
  if (!is.null(call_env)) {
    replayed <- try(.refit_from_call(model, data, replay_environment = call_env,
                                     new_formula = new_formula),
                    silent = TRUE)
    if (!inherits(replayed, "try-error")) return(replayed)
    replay_error <- conditionMessage(attr(replayed, "condition"))
  }

  # lme4's update() method evaluates the call in the formula environment and
  # in the outermost frame before this one. `data` there is the user's own
  # object (or utils::data()), never the new data, so a workspace data frame
  # named `data` would refit the original covariates at every candidate
  # scale. The replay below binds the new data instead.
  update_error <- NULL
  if (!inherits(model, "merMod")) {
    refit <- try(if (is.null(new_formula)) stats::update(model, data = data) else
                   stats::update(model, formula. = new_formula, data = data),
                 silent = TRUE)
    if (!inherits(refit, "try-error")) return(refit)
    update_error <- conditionMessage(attr(refit, "condition"))
  }

  call_refit <- try(.refit_from_call(model, data, new_formula = new_formula),
                    silent = TRUE)
  if (!inherits(call_refit, "try-error")) {
    if (identical(class(model)[1L], "glmmTMB"))
      attr(call_refit, "msr_refit_call") <- list(
        evaluation_scope = "retained_native_formula_environment",
        initial_update_error = update_error)
    return(call_refit)
  }

  # Report the first failure: the replay where the model was fitted, when
  # there was one, is the refit that should have worked.
  stop(c(replay_error, update_error,
         conditionMessage(attr(call_refit, "condition")))[1L], call. = FALSE)
}


# TRUE when an unmarked fit came from an unmarked fitting function that has an
# `se` argument (occu(), pcount(), gdistremoval(), and most others). A fit
# from a user wrapper or a function without `se` returns FALSE.
.msr_unmarked_accepts_se <- function(model) {
  fun <- tryCatch(model@call[[1L]], error = function(e) NULL)
  # Accept both `pcount(...)` and `unmarked::pcount(...)` calls.
  if (is.call(fun) && length(fun) == 3L &&
      as.character(fun[[1L]]) %in% c("::", ":::") &&
      identical(as.character(fun[[2L]]), "unmarked"))
    fun <- fun[[3L]]
  if (!is.name(fun)) return(FALSE)
  ns <- asNamespace("unmarked")
  name <- as.character(fun)
  if (!exists(name, envir = ns, inherits = FALSE)) return(FALSE)
  fitter <- get(name, envir = ns, inherits = FALSE)
  is.function(fitter) && "se" %in% names(formals(fitter))
}

.refit_model <- function(model, data, opt_context) {
  if (!is.null(opt_context$refit_fn)) {
    refit <- opt_context$refit_fn(model = model,
                                  data = data,
                                  context = opt_context)
    if (is.null(refit)) {
      stop("`refit_fn` must return a fitted model object, not NULL.", call. = FALSE)
    }
    return(refit)
  }

  if (identical(opt_context$mod_class, "unmarked")) {
    # A scalar objective evaluation needs only the log-likelihood. unmarked
    # computes its coefficient Hessian after the optimizer has converged, so
    # se = FALSE returns the same estimates and log-likelihood and skips that
    # step (about a quarter of the refit time for N-mixture and
    # distance-removal fits). A returned model, including the final refit at
    # the selected scales, keeps the original model's se setting.
    if (isFALSE(opt_context$return_model) && .msr_unmarked_accepts_se(model))
      return(unmarked::update(model, data = data, se = FALSE))
    return(unmarked::update(model, data = data))
  }

  if (.has_nested_analysis_model(model)) {
    model$model <- .update_model_data(.analysis_model(model), data = data)
    return(model)
  }

  .update_model_data(model, data = data)
}


# TRUE for refit errors that mean the fitting call cannot be evaluated at all,
# rather than a numerical failure at one candidate scale. Besides names that
# cannot be found, this covers a name that finds only a function of the same
# name, which R reports as an error about a closure or about a comparison
# that "is possible only for atomic and list types" (`nAGQ = q` without the
# user's `q` finds base::q()).
.msr_lookup_error <- function(message) {
  is.character(message) && length(message) == 1L && !is.na(message) &&
    grepl(paste0("object '.*' not found|could not find function|",
                 "argument \".*\" is missing|type '(closure|builtin|special)'|",
                 "only for atomic and list types"),
          message)
}


# Advice appended to a refit error when the fitting call names an object that
# cannot be found. Shared by kernel_scale_fn() and the parallel worker check
# (.msr_check_worker_probe()), so both give the same remedy.
.msr_lookup_error_hint <- function() {
  paste0(" The model's fitting call names an object that multiScaleR cannot ",
         "find when it refits the model, or finds only as a function of the ",
         "same name, such as q() or formula(). Keep every model variable in ",
         "the `data` argument, and pass other inputs (family, start values, ",
         "offsets) as values or data columns rather than local objects.")
}


.neg_loglik_model <- function(model, mod_class) {
  -.msr_model_loglik(model)
}


# Build the raw (unscaled) kernel-weighted covariate matrix that `kernel_scale_fn()`
# refits on. Extracted from `kernel_scale_fn()` so that callers which vary one
# covariate at a time (notably `profile_sigma()`) can recompute a single column and
# reuse the rest. `covariates = NULL` computes every model covariate, reproducing
# the original in-line behavior exactly; a character subset computes only those
# columns (same rows, same values).
.msr_kernel_cov_w <- function(par,
                              d_list,
                              cov_df,
                              kernel,
                              opt_context,
                              covariates = NULL) {
  binned <- opt_context$binned

  n_total <- if (!is.null(d_list)) {
    length(d_list)
  } else if (!is.null(binned)) {
    binned$n_points
  } else {
    0L
  }

  eval_idx <- NULL
  if (!is.null(opt_context$complete_idx)) {
    eval_idx <- opt_context$complete_idx
    if (length(eval_idx) == 0 ||
        anyNA(eval_idx) ||
        any(eval_idx < 1) ||
        any(eval_idx > n_total)) {
      eval_idx <- opt_context$data_idx
    }

    if (!is.null(eval_idx) && length(eval_idx) > 0 &&
        !anyNA(eval_idx) &&
        all(eval_idx >= 1) &&
        all(eval_idx <= n_total)) {
      if (!is.null(d_list)) d_list <- d_list[eval_idx]
      if (!is.null(cov_df)) cov_df <- cov_df[eval_idx]
    } else {
      eval_idx <- NULL
    }
  }

  n_ind <- if (!is.null(d_list)) {
    length(d_list)
  } else if (!is.null(eval_idx)) {
    length(eval_idx)
  } else {
    n_total
  }

  covs <- opt_context$covs
  n_covs <- opt_context$n_covs
  scale_vars <- opt_context$scale_vars

  sigma <- par[seq_len(n_covs)]
  if (kernel == 'expow') {
    shape <- par[n_covs + seq_len(n_covs)]
  } else {
    shape <- NULL
  }

  target_covs <- if (is.null(covariates)) covs else covariates

  cov.w <- matrix(NA_real_, nrow = n_ind, ncol = length(target_covs))
  colnames(cov.w) <- target_covs

  # Resolve point/row identifiers, preferring the cell-level names and falling
  # back to the binned point ids (or the complete-case indices) in lean mode.
  row_ids <- if (!is.null(d_list)) {
    names(d_list)
  } else if (!is.null(binned) && !is.null(binned$point_ids)) {
    if (!is.null(eval_idx)) binned$point_ids[eval_idx] else binned$point_ids
  } else {
    NULL
  }
  if (is.null(row_ids) || length(row_ids) != n_ind ||
      anyNA(row_ids) || any(!nzchar(row_ids)) || anyDuplicated(row_ids)) {
    if (!is.null(eval_idx) && length(eval_idx) == n_ind) {
      row_ids <- as.character(eval_idx)
    } else {
      row_ids <- as.character(seq_len(n_ind))
    }
  }
  rownames(cov.w) <- row_ids

  # Kernel covariates that have precomputed binned summaries use the O(nbins)
  # fast path; everything else (landscape metrics, or legacy objects without
  # binned data) uses the exact per-cell evaluation.
  binned_covs <- if (!is.null(binned)) intersect(target_covs, binned$covariates) else character(0)
  opt_vars <- .msr_optimized_scale_vars(scale_vars)
  param_covariates <- if (is.null(opt_vars)) covs else covs[covs %in% opt_vars$covariate]

  # Weighted surface moments with linearly binned power sums also skip the
  # per-cell loop (see `.msr_build_surface_bins()`). Their rows are matched by
  # point ID, so subsets and reorderings stay aligned; points that cannot be
  # matched fall back to the exact per-cell evaluation.
  surface_binned <- opt_context$surface_binned
  surface_covs <- character(0)
  surface_rows <- NULL
  if (!is.null(surface_binned) && !is.null(scale_vars)) {
    candidates <- intersect(setdiff(target_covs, binned_covs),
                            intersect(surface_binned$covariates, param_covariates))
    if (length(candidates)) {
      ids <- if (!is.null(d_list)) names(d_list) else NULL
      surface_rows <- if (is.null(ids) && !is.null(eval_idx)) {
        if (all(eval_idx <= surface_binned$n_points)) eval_idx else NULL
      } else {
        .msr_surface_bin_rows(surface_binned, ids, n_ind)
      }
      if (!is.null(surface_rows)) surface_covs <- candidates
    }
  }
  fill_surface <- function() .msr_binned_surface_metrics(surface_binned,
    surface_covs, param_covariates, sigma, shape, kernel, surface_rows)
  fast_covs <- c(binned_covs, surface_covs)

  if (length(fast_covs) == length(target_covs) && length(target_covs) > 0) {
    # Every requested covariate has a binned summary: pure fast path.
    if (length(binned_covs)) cov.w[, binned_covs] <- .msr_binned_kernel_means(
      binned = binned,
      covs = binned_covs,
      param_covariates = param_covariates,
      sigma = sigma,
      shape = shape,
      kernel = kernel,
      eval_idx = eval_idx
    )
    if (length(surface_covs)) cov.w[, surface_covs] <- fill_surface()
  } else {
    if (is.null(d_list) || is.null(cov_df)) {
      stop(
        "Cell-level data are required to evaluate one or more covariates but were not stored. Re-run `kernel_prep()` with `store_cell_data = TRUE`.",
        call. = FALSE
      )
    }

    # Binned kernel columns are filled below. Evaluate only the remaining
    # transforms here, retaining their requested order and parameter mapping.
    # Legacy inputs without scale_vars keep their existing exact path.
    exact_covs <- if (is.null(scale_vars)) target_covs else
      setdiff(target_covs, fast_covs)
    exact_params <- if (is.null(scale_vars)) exact_covs else
      exact_covs[exact_covs %in% param_covariates]
    sig_idx <- match(exact_params, covs)
    prepared_adjacency <- opt_context$adjacency_neighbors
    prepared_edges <- opt_context$edge_neighbors
    if (!is.null(prepared_edges) && !is.null(eval_idx))
      prepared_edges <- prepared_edges[eval_idx]
    if (!is.null(prepared_adjacency) && !is.null(eval_idx))
      prepared_adjacency <- prepared_adjacency[eval_idx]
    prepared_neighbors <- opt_context$surface_neighbors
    if (!is.null(prepared_neighbors) && !is.null(eval_idx))
      prepared_neighbors <- prepared_neighbors[eval_idx]
    for (i in seq_len(n_ind)) {
      if (is.null(scale_vars)) {
        cov.w[i, exact_covs] <-
          scale_type(d_list[[i]],
                     kernel = kernel,
                     sigma = sigma[sig_idx],
                     shape = if (is.null(shape)) NULL else shape[sig_idx],
                     r_stack.df = cov_df[[i]][, exact_covs, drop = FALSE])
      } else {
        # Fixed-radius metrics have no parameter; pass only optimized scales
        # and shapes in the order expected by the remaining transforms.
        cov.w[i, exact_covs] <- .msr_eval_scale_vars(
          d = d_list[[i]],
          cov_df = cov_df[[i]],
          scale_vars = scale_vars,
          sigma = sigma[sig_idx],
          shape = if (is.null(shape)) NULL else shape[sig_idx],
          kernel = kernel,
          unit_conv = opt_context$unit_conv,
          resolution = opt_context$resolution,
          n_cols = opt_context$n_cols,
          covariates = exact_covs,
          validate = FALSE,
          prepared_neighbors = prepared_neighbors[[i]],
          prepared_adjacency = prepared_adjacency[[i]],
          prepared_edges = prepared_edges[[i]]
        )
      }
    } ## End for loop

    # Fill kernel columns once from the same binned summaries as before.
    if (length(binned_covs) > 0 && !is.null(scale_vars)) {
      cov.w[, binned_covs] <- .msr_binned_kernel_means(
        binned = binned,
        covs = binned_covs,
        param_covariates = param_covariates,
        sigma = sigma,
        shape = shape,
        kernel = kernel,
        eval_idx = eval_idx
      )
    }
    if (length(surface_covs)) cov.w[, surface_covs] <- fill_surface()
  }

  cov.w
}


#' @title Kernel scaling function
#' @description Function for internal use with optim
#' @param par list of parameters
#' @param d_list List of distance vectors
#' @param cov_df List of data frames with values extracted from rasters
#' @param kernel Kernel used
#' @param fitted_mod fitted model object
#' @param join_by Optional data frame of site keys used to map prepared spatial
#'   covariates to the unmarked frame without changing its row order.
#' @param mod_return Default: NULL
#' @param opt_context Cached optimization context created internally by `multiScale_optim()`
#' @param cov_w Optional precomputed (unscaled) kernel-weighted covariate matrix.
#'   When supplied, the per-covariate weighting step is skipped and this matrix is
#'   scaled and refit directly. Used by `profile_sigma()` to reuse the columns of
#'   covariates that are held at their optimum. Default: NULL (compute internally).
#' @return Either estimated parameters or the fitted model using provided parameters
#' @details For internal use. Native glmmTMB call replay resolves local
#'   constructor arguments in the retained formula environment when ordinary
#'   updating fails. The replacement data stay explicit. Constructor arguments
#'   and defaults are not replaced; the initial update error is retained in the
#'   returned model's \code{msr_refit_call} attribute.
#' @rdname kernel_scale_fn
#' @noRd
#' @importFrom insight get_data get_loglikelihood find_predictors
#' @importFrom stats formula logLik model.frame
#' @useDynLib multiScaleR, .registration=TRUE
#' @importFrom Rcpp evalCpp
#' @importFrom methods is
kernel_scale_fn <- function(par,
                            d_list,
                            cov_df,
                            kernel,
                            fitted_mod,
                            join_by = NULL,
                            mod_return = NULL,
                            opt_context = NULL,
                            cov_w = NULL){

  if(is.null(opt_context)){
    opt_context <- build_opt_context(fitted_mod = fitted_mod,
                                     cov_df = cov_df,
                                     join_by = join_by)
  }

  mod <- opt_context$fitted_mod
  # Tell custom refitters when model metadata/uncertainty must be retained.
  # This local list copy does not mutate the shared optimization context.
  opt_context$return_model <- !is.null(mod_return)
  mod_class <- opt_context$mod_class
  n_covs <- opt_context$n_covs

  sigma <- par[1:n_covs]
  if (any(sigma < 0)) {
    return(1e6^10)
  }

  if (is.null(cov_w)) {
    cov.w <- .msr_kernel_cov_w(par = par,
                               d_list = d_list,
                               cov_df = cov_df,
                               kernel = kernel,
                               opt_context = opt_context)
  } else {
    cov.w <- cov_w
  }

  scale_validation_error <- tryCatch(
    {
      validate_covariates_before_scale(cov.w,
                                       context = "optimized covariates",
                                       scale_vars = opt_context$scale_vars)
      NULL
    },
    error = function(e) conditionMessage(e)
  )
  if (!is.null(scale_validation_error)) {
    if (is.null(mod_return)) {
      return(1e6^10)
    }
    stop(scale_validation_error, call. = FALSE)
  }

  # A candidate scale must not change which observations contribute to the
  # likelihood. In particular, an undefined landscape metric must not improve
  # the objective merely by causing the model refit to drop its site.
  if (anyNA(cov.w)) {
    if (is.null(mod_return)) return(1e6^10)
    stop("An optimized covariate is missing for an observation in the fitted sample. Choose a scale with defined covariates for every modeled observation.",
         call. = FALSE)
  }

  if (identical(opt_context$covariate_transform, "raw")) {
    # Keep the metric's units and a reusable identity transform. Upstream
    # surface normalization and fixed-covariate transforms are unchanged.
    scl_df <- as.matrix(cov.w)
    attr(scl_df, "scaled:center") <- stats::setNames(rep(0, ncol(scl_df)), colnames(scl_df))
    attr(scl_df, "scaled:scale") <- stats::setNames(rep(1, ncol(scl_df)), colnames(scl_df))
  } else {
    scl_df <- scale(cov.w)
  }
  # The zero-effect check (.msr_refit_zero_effect()) refits the model with a
  # covariate set to zero after scaling, which removes every term that depends
  # on it. .msr_zero_effect_ok() confirms that first.
  zero_covs <- intersect(opt_context$zero_covariates, colnames(scl_df))
  if (length(zero_covs)) scl_df[, zero_covs] <- 0
  refit_error <- NULL

  if(mod_class == 'unmarked'){
    umf <- opt_context$umf_template

    mod_u <- tryCatch({
      umf@siteCovs[opt_context$covs] <-
        as.data.frame(scl_df[opt_context$unmarked_site_idx, , drop = FALSE])
      .refit_model(mod, data = umf, opt_context = opt_context)
    }, error = function(e) {
      if (inherits(e, "msr_gdr_audit_error")) stop(e)
      refit_error <<- conditionMessage(e)
      NULL
    })

  } else {
    dat <- opt_context$data_template
    scl_df_dat <- align_scaled_covariates(scl_df = scl_df,
                                          dat = dat,
                                          opt_context = opt_context)
    mod_u <- tryCatch({
      dat[opt_context$covs] <- as.data.frame(scl_df_dat)
      .refit_model(mod, data = dat, opt_context = opt_context)
    }, error = function(e) {
      if (inherits(e, "msr_gdr_audit_error")) stop(e)
      refit_error <<- conditionMessage(e)
      NULL
    })

    ## For DEBUGGING
    # mod_u <- try(update(mod, data = dat))
    # if(class(mod_u)[[1]] == 'try-error'){
    #   browser()
    # }
    # browser()

  }

  if (is.null(mod_u)) {
    # The pre-search probe in multiScale_optim() stops at once when the call
    # cannot be replayed at all (a name it uses cannot be found), instead of
    # letting every candidate fail and reporting it after the whole search.
    probe_failure <- isTRUE(opt_context$stop_on_lookup_error) &&
      .msr_lookup_error(refit_error)
    if (is.null(mod_return) && !probe_failure) {
      return(1e6^10)
    }

    stop(
      paste0(
        "Failed to refit the model with the optimized covariates. ",
        "Make sure the fitted model can be updated with a modified data argument. ",
        "Original error: ", refit_error,
        if (.msr_lookup_error(refit_error)) .msr_lookup_error_hint()
      ),
      call. = FALSE
    )
  }

  if (identical(mod_class, "unmarked") &&
      !identical(mod@sitesRemoved, mod_u@sitesRemoved)) {
    if (is.null(mod_return)) return(1e6^10)
    stop("The final unmarked refit changed which sites contribute to the likelihood.",
         call. = FALSE)
  }
  starting_n <- tryCatch(.msr_model_nobs(.analysis_model(mod)),
                         error = function(e) NA_integer_)
  candidate_n <- tryCatch(.msr_model_nobs(.analysis_model(mod_u)),
                          error = function(e) NA_integer_)
  if (length(starting_n) == 1L && length(candidate_n) == 1L &&
      is.finite(starting_n) && is.finite(candidate_n) &&
      candidate_n != starting_n) {
    if (is.null(mod_return)) return(1e6^10)
    stop("The final refit changed the number of observations relative to the starting model.",
         call. = FALSE)
  }

  if(is.null(mod_return)){
    obj <- try(.neg_loglik_model(mod_u, mod_class), silent = TRUE)
    if(inherits(obj, "try-error") || !is.finite(obj)){
      return(1e6^10)
    }
  } else {
    analysis <- .analysis_model(mod_u)
    if (mod_class != "unmarked" && is.null(opt_context$refit_fn) &&
        inherits(analysis, "coxph")) {
      # A Cox fit made without model = TRUE rebuilds its model frame from its
      # call when it predicts, and that call names this function's local data.
      # Keep the training frame now, as model = TRUE would have.
      if (is.null(analysis$model)) {
        frame <- tryCatch(stats::model.frame(analysis, data = dat),
                          error = function(e) NULL)
        if (is.data.frame(frame)) analysis$model <- frame
      }
      # The final raw training rows are still available here. Freeze any
      # original fixed recipes before the native call's local binding expires.
      repaired <- .msr_native_fixed_metadata(analysis, training = dat)
      # Optional nested recovery must preserve the fit when an expression's
      # attributes cannot identify its training recipe. Prediction can then
      # report the existing error for that expression.
      repaired <- tryCatch(.msr_native_fixed_metadata(repaired, nested = TRUE,
        training = dat), error = function(e) repaired)
      if (.has_nested_analysis_model(mod_u)) mod_u$model <- repaired else mod_u <- repaired
    }
    # The returned model's call names this function's local `dat`. Keep any
    # raw training columns that post-fit tools cannot otherwise recover.
    if (mod_class != "unmarked" && is.null(opt_context$refit_fn))
      mod_u <- .msr_retain_training_data(mod_u, dat)
    obj <- list(mod = mod_u,
                scl_params = list(mean = attr(scl_df, "scaled:center"),
                                  sd = attr(scl_df, "scaled:scale")))
    # obj <- list(mod = mod,
    #             scl_params = NULL)
  }
  return(obj)
}


align_scaled_covariates <- function(scl_df, dat, opt_context) {
  dat_rows <- row.names(dat)
  scl_rows <- row.names(scl_df)

  if (length(dat_rows) == nrow(dat) && length(scl_rows) == nrow(scl_df) &&
      all(dat_rows %in% scl_rows)) {
    return(scl_df[dat_rows, , drop = FALSE])
  }

  idx <- opt_context$complete_idx
  if (!is.null(idx) && length(idx) == nrow(dat) &&
      all(!is.na(idx)) && all(idx >= 1) && all(idx <= nrow(scl_df))) {
    return(scl_df[idx, , drop = FALSE])
  }

  if (nrow(scl_df) == nrow(dat)) {
    return(scl_df)
  }

  stop(
    paste0(
      "Could not align kernel-weighted covariates with the fitted model data. ",
      "Make sure the model data rows correspond to the rows of `kernel_inputs`."
    ),
    call. = FALSE
  )
}


build_opt_context <- function(fitted_mod,
                              cov_df,
                              join_by = NULL,
                              refit_fn = NULL,
                              scale_vars = NULL,
                              unit_conv = 1,
                              resolution = NULL,
                              n_cols = NULL,
                              binned = NULL,
                              d_list = NULL,
                              surface_binned = NULL) {
  mod <- fitted_mod
  analysis_mod <- .analysis_model(mod)
  .msr_gdr_native_guard(analysis_mod)
  if (methods::is(analysis_mod, "unmarkedFitGDRField") && is.null(refit_fn))
    stop("Supply make_gdr_refitter() for this audited GDR response field.", call. = FALSE)
  cov_names <- .msr_optimized_covariates(scale_vars, cov_df = cov_df)

  if(any(class(mod) == 'gls')){
    mod_class <- 'gls'
    mod_vars <- .model_predictors(analysis_mod)
    dat <- .model_data(analysis_mod)
  } else if(any(grepl("^unmarked", class(mod)))) {
    mod_class <- 'unmarked'
    mod_vars <- .unmarked_model_predictors(mod)
    dat <- mod@data@siteCovs
  } else if(any(class(mod) == 'glm')) {
    mod_class <- 'glm'
    mod_vars <- .model_predictors(analysis_mod)
    dat <- .model_data(analysis_mod)
  } else {
    mod_class <- 'other'
    mod_vars <- .model_predictors(analysis_mod)
    dat <- .model_data(analysis_mod, effects = 'all')
    if(is.null(dat)){
      # A NULL result stops below with the remedy, so the extractor's own
      # warning would only repeat the failure.
      dat <- suppressWarnings(extract_model_data(mod))
    }
  }

  if (mod_class != "unmarked" && !is.null(dat))
    dat <- .msr_add_call_data_columns(analysis_mod, dat)

  if(is.null(dat)){
    stop(
      paste0(
        "Could not recover the original model data needed to refit the model during optimization. ",
        "Refit the model with an explicit `data = ...` argument and try again.",
        if (inherits(analysis_mod, "coxph"))
          " For survival::clogit(), survival::coxph(), and amt::fit_clogit() or fit_issf() fits, also set `model = TRUE` so the fit keeps its data."
      ),
      call. = FALSE
    )
  }

  if (mod_class != "unmarked") {
    # Every raw formula input must be in the recovered data or visible from
    # the formula environment; otherwise every refit fails. Stop before the
    # search with the variables and the usual cause. A wrapper such as
    # amt::fit_issf() keeps only evaluated terms, so an input used inside
    # cos(ta_) or log(sl_) cannot be recovered from the fit.
    needed <- .msr_raw_formula_variables(analysis_mod)
    formula_env <- tryCatch(environment(stats::formula(analysis_mod)),
                            error = function(e) NULL)
    unresolved <- needed[!needed %in% names(dat) & !vapply(needed, function(v)
      is.environment(formula_env) && exists(v, envir = formula_env), logical(1))]
    if (length(unresolved))
      stop("Could not recover the raw values of ", paste(unresolved, collapse = ", "),
           " from the fitted model, so it cannot be refitted with new covariate values. ",
           "Fit the model with `data =` naming a data frame that holds every model variable",
           if (inherits(analysis_mod, "coxph"))
             paste0(" and `model = TRUE`. amt::fit_clogit() and fit_issf() do not keep their ",
                    "input data: add transformed terms such as cos(ta_) as data columns first, ",
                    "or fit with survival::clogit(..., data = <your data>, model = TRUE)") else "",
           ".", call. = FALSE)
  }

  covs <- unname(mod_vars[which(mod_vars %in% cov_names)])
  n_covs <- length(covs)
  if (n_covs == 0) {
    stop(
      "No raster covariates from `cov_df` were found in the fitted model. Check that raster layer names match the model terms.",
      call. = FALSE
    )
  }

  out <- list(fitted_mod = mod,
              mod_class = mod_class,
              covs = covs,
              n_covs = n_covs,
              refit_fn = refit_fn,
              scale_vars = scale_vars,
              unit_conv = unit_conv,
              resolution = resolution,
              n_cols = n_cols,
              binned = .msr_subset_binned(binned, covs),
              surface_binned = .msr_subset_surface_bins(surface_binned, covs))
  out$surface_neighbors <- .msr_prepare_surface_neighbors(
    d_list, cov_df, if (is.null(scale_vars)) NULL else
      scale_vars[scale_vars$covariate %in% covs, , drop = FALSE],
    resolution, n_cols)

  out$adjacency_neighbors <- .msr_prepare_adjacency(
    d_list, cov_df, if (is.null(scale_vars)) NULL else
      scale_vars[scale_vars$covariate %in% covs, , drop = FALSE], n_cols)

  out$edge_neighbors <- .msr_prepare_edge_neighbors(
    d_list, cov_df, if (is.null(scale_vars)) NULL else
      scale_vars[scale_vars$covariate %in% covs, , drop = FALSE], resolution, n_cols)

  n_sites <- if (!is.null(cov_df)) {
    length(cov_df)
  } else if (!is.null(binned)) {
    binned$n_points
  } else {
    nrow(dat)
  }
  point_ids <- if (!is.null(cov_df)) names(cov_df) else binned$point_ids
  complete_cases <- .model_complete_indices(dat = dat,
                                            n_sites = n_sites, point_ids = point_ids)
  data_idx <- complete_cases$data_idx
  complete_idx <- complete_cases$complete_idx

  if(mod_class == 'unmarked'){
    .msr_gdr_spatial_guard(mod, covs)
    umf_template <- mod@data
    missing_site_covs <- setdiff(covs, names(umf_template@siteCovs))
    if (length(missing_site_covs) > 0L) {
      stop("Optimized unmarked covariates must be static `siteCovs`: ",
           paste(missing_site_covs, collapse = ", "), call. = FALSE)
    }
    if (!is.null(join_by) && any(covs %in% names(join_by))) {
      stop("`join_by` key columns cannot be optimized covariates.",
           call. = FALSE)
    }
    prepared_ids <- if (!is.null(cov_df)) names(cov_df) else binned$point_ids
    out$unmarked_site_idx <- .unmarked_site_map(umf_template@siteCovs,
                                                join_by, n_sites,
                                                prepared_ids)
    if (!is.null(join_by)) out$join_cols <- names(join_by)
    out$site_cov_idx <- match(covs, names(umf_template@siteCovs))
    # Compute all prepared sites so the index map remains valid even when the
    # model has repeated rows or missing values in unrelated site covariates.
    out$complete_idx <- NULL
    out$umf_template <- umf_template
  } else {
    out$data_template <- dat[data_idx, , drop = FALSE]
    out$complete_idx <- complete_idx
    out$data_idx <- data_idx
    out$cov_idx <- match(covs, colnames(dat))
  }

  return(out)
}


# Recovered model data can omit inputs of special terms, for example the
# animal ID in survival's cluster(animal). When the fitting call's `data`
# argument still evaluates to a data frame that holds the same rows and the
# missing raw inputs, add those columns, matched by row name.
.msr_add_call_data_columns <- function(model, dat) {
  missing <- setdiff(.msr_raw_formula_variables(model), names(dat))
  if (!length(missing)) return(dat)
  call_data <- tryCatch({
    expr <- stats::getCall(model)$data
    env <- environment(stats::formula(model))
    if (is.symbol(expr) && is.environment(env)) eval(expr, env) else NULL
  }, error = function(e) NULL)
  if (!is.data.frame(call_data)) return(dat)
  found <- intersect(missing, names(call_data))
  rows <- match(row.names(dat), row.names(call_data))
  if (!length(found) || anyNA(rows)) return(dat)
  dat[found] <- call_data[rows, found, drop = FALSE]
  dat
}


.model_complete_indices <- function(dat, n_sites, point_ids = NULL) {
  data_idx <- which(stats::complete.cases(dat))
  complete_idx <- data_idx

  row_ids <- row.names(dat)
  has_numeric_row_ids <- length(row_ids) == nrow(dat) &&
    all(grepl("^[0-9]+$", row_ids))

  # Explicit named raw-cell IDs take precedence over numeric row-name
  # guesses. This matters when CV subsets or permutes complete training rows.
  if (.msr_valid_observation_ids(point_ids, n_sites) &&
      .msr_valid_observation_ids(row_ids, nrow(dat)) && all(row_ids %in% point_ids)) {
    complete_idx <- match(row_ids, point_ids)[data_idx]
  } else if (isTRUE(has_numeric_row_ids)) {
    row_idx <- suppressWarnings(as.integer(row_ids))
    valid_row_idx <- !anyNA(row_idx) &&
      !anyDuplicated(row_idx) &&
      all(row_idx >= 1) &&
      all(row_idx <= n_sites)

    if (isTRUE(valid_row_idx)) {
      complete_idx <- row_idx[data_idx]
    }
  }

  list(data_idx = data_idx, complete_idx = complete_idx)
}


.recover_surv_data <- function(response, response_vars) {
  if (!inherits(response, "Surv") || length(response_vars) == 0) {
    return(list())
  }

  response <- as.matrix(response)
  response_data <- list()

  if (length(response_vars) == 1) {
    response_data[[response_vars[[1]]]] <- response[, ncol(response)]
  } else if (length(response_vars) == 2) {
    response_data[[response_vars[[1]]]] <- response[, 1]
    response_data[[response_vars[[2]]]] <- response[, ncol(response)]
  } else if (length(response_vars) >= 3 && ncol(response) >= 3) {
    response_data[[response_vars[[1]]]] <- response[, 1]
    response_data[[response_vars[[2]]]] <- response[, 2]
    response_data[[response_vars[[3]]]] <- response[, ncol(response)]
  }

  response_data
}


.model_frame_to_data <- function(model, mf) {
  if (is.null(mf) || !is.data.frame(mf)) {
    return(NULL)
  }

  formula <- try(stats::formula(model), silent = TRUE)
  if (inherits(formula, "try-error") || length(formula) < 2) {
    return(mf)
  }

  vars <- all.vars(formula)
  if (length(vars) == 0) {
    return(mf)
  }

  response_vars <- character()
  response_data <- list()
  terms <- try(stats::terms(model), silent = TRUE)
  response_idx <- 0
  if (!inherits(terms, "try-error")) {
    response_idx <- attr(terms, "response")
  }

  if (length(formula) >= 3 && isTRUE(response_idx > 0)) {
    response_vars <- all.vars(formula[[2]])
    response <- mf[[response_idx]]
    response_data <- .recover_surv_data(response, response_vars)
  }

  out <- data.frame(row.names = row.names(mf), check.names = FALSE)
  for (var in vars) {
    if (var %in% names(mf)) {
      out[[var]] <- mf[[var]]
    } else if (var %in% names(response_data)) {
      out[[var]] <- response_data[[var]]
    } else {
      # Survival specials keep a bare variable under the special's name.
      for (special in c("strata", "cluster")) {
        special_col <- paste0(special, "(", var, ")")
        if (special_col %in% names(mf)) {
          out[[var]] <- mf[[special_col]]
          break
        }
      }
    }
  }

  if (all(vars %in% names(out))) {
    return(out)
  }

  mf
}


## Custom data extraction
extract_model_data <- function(model) {
  # Try common extraction methods
  data <- tryCatch({
    analysis_mod <- .analysis_model(model)

    # Method 1: model.frame() (works for most stats models)
    mf_error <- NULL
    mf <- tryCatch(
      model.frame(analysis_mod),
      error = function(e) {
        mf_error <<- conditionMessage(e)
        NULL
      }
    )
    if (!is.null(mf)) {
      return(.model_frame_to_data(analysis_mod, mf))
    }

    # Some wrapped survival fits retain the original model frame here when
    # model.frame() cannot be reconstructed cleanly outside the fitting call.
    if (is.data.frame(analysis_mod$model)) {
      return(.model_frame_to_data(analysis_mod, analysis_mod$model))
    }

    # Method 2: Check for @frame (lme4, glmmTMB)
    if (is(analysis_mod, "merMod") && !is.null(analysis_mod@frame)) {
      return(analysis_mod@frame)
    }
    if (inherits(analysis_mod, "glmmTMB") && !is.null(analysis_mod$frame)) {
      return(analysis_mod$frame)
    }

    # Method 3: Check for $data (some packages store it here)
    if (!is.null(analysis_mod$data)) {
      return(analysis_mod$data)
    }

    # Method 4: Try eval(model$call$data) (if data was passed in the call).
    # The name can now refer to something else, such as utils::data() when a
    # wrapper passed its own `data` argument, so accept only a data frame.
    if (!is.null(analysis_mod$call$data)) {
      data_name <- as.character(analysis_mod$call$data)
      if (exists(data_name, envir = parent.frame())) {
        candidate <- get(data_name, envir = parent.frame())
        if (is.data.frame(candidate)) return(candidate)
      }
    }

    # Method 5: For spaMM models (specific checks)
    if (inherits(analysis_mod, "HLfit")) {
      if (!is.null(analysis_mod$data)) return(analysis_mod$data)
      # Alternative for spaMM: model$fr
      if (!is.null(analysis_mod$fr)) return(analysis_mod$fr)
    }

    # Fallback: Return NULL if no method worked
    if (!is.null(mf_error)) {
      warning(
        paste0(
          "Failed to extract model data needed for refitting: ",
          mf_error
        )
      )
    } else {
      warning(
        "Could not extract data from the model object; optimization may fail unless the model was fit with an explicit `data = ...` argument."
      )
    }
    NULL
  }, error = function(e) {
    warning(
      paste0(
        "Failed to extract model data needed for refitting: ",
        e$message
      )
    )
    NULL
  })

  return(data)
}
