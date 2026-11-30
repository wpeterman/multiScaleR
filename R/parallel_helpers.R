#' Identify the originating package of an S3 or S4 model object
#' and load it on a PSOCK cluster
#'
#' @param model An R model object (S3 or S4)
#' @param cl A PSOCK cluster (created with parallel::makeCluster)
#'
#' @return Invisibly returns the package name loaded
#' @details For internal use
#' @rdname cluster_prep
#' @noRd
#' @importFrom utils getS3method
#' @importFrom methods getClassDef
cluster_prep <- function(model, cl) {

  pkg <- extract_namespace(model)
  analysis_mod <- .analysis_model(model)
  if (is.null(pkg) && !identical(analysis_mod, model)) {
    pkg <- extract_namespace(analysis_mod)
  }
  if(is.null(pkg)){
    pkg <- extract_call_function_package(model)
  }
  if (is.null(pkg) && !identical(analysis_mod, model)) {
    pkg <- extract_call_function_package(analysis_mod)
  }

  msr_path <- normalizePath(getNamespaceInfo("multiScaleR", "path"),
                            winslash = "/", mustWork = FALSE)
  msr_system_path <- normalizePath(system.file(package = "multiScaleR"),
                                   winslash = "/", mustWork = FALSE)
  msr_version <- as.character(utils::packageVersion("multiScaleR"))
  msr_load_all <- nzchar(msr_system_path) && !identical(msr_path, msr_system_path)
  lib_paths <- .libPaths()
  r_libs_user <- Sys.getenv("R_LIBS_USER", unset = "")
  r_libs <- Sys.getenv("R_LIBS", unset = "")

  if(is.null(pkg)){
    model_classes <- class(model)

    # Try S3 generic method (e.g., predict.lm)
    pkg <- NULL
    for (cls in model_classes) {
      method <- tryCatch(
        getS3method("predict", cls, optional = TRUE),
        error = function(e) NULL
      )
      if (!is.null(method)) {
        env <- environment(method)
        if (!is.null(env) && !is.null(pkgname <- environmentName(env)) &&
            pkgname %in% loadedNamespaces()) {
          pkg <- pkgname
          break
        }
      }
    }

    # Try S4 class definition
    if (is.null(pkg) && isS4(model)) {
      for (cls in model_classes) {
        s4class <- tryCatch(getClassDef(cls), error = function(e) NULL)
        if (!is.null(s4class) && !is.null(pkgname <- s4class@package)) {
          pkg <- pkgname
          break
        }
      }
    }

    if (is.null(pkg)) {
      stop("Could not determine the package for the model object.")
    }
  }

  # Export package metadata to workers
  clusterExport(cl,
                varlist = c("pkg", "msr_path", "msr_version", "msr_load_all",
                            "lib_paths", "r_libs_user", "r_libs"),
                envir = environment())

  # Load required packages on each worker. In development sessions, the master
  # process may be using pkgload/devtools from a source tree; PSOCK workers must
  # use that same source tree rather than silently loading an older installed
  # multiScaleR from .libPaths().
  worker_info <- clusterEvalQ(cl, {
    attach_pkg_quietly <- function(pkg) {
      suppressWarnings(
        suppressPackageStartupMessages(
          library(pkg, character.only = TRUE)
        )
      )
    }

    if (nzchar(r_libs_user)) {
      Sys.setenv(R_LIBS_USER = r_libs_user)
    }
    if (nzchar(r_libs)) {
      Sys.setenv(R_LIBS = r_libs)
    }
    .libPaths(unique(c(lib_paths, .libPaths())))

    if (!is.null(pkg) && !identical(pkg, "multiScaleR")) {
      attach_pkg_quietly(pkg)
    }

    if (isTRUE(msr_load_all)) {
      if (!requireNamespace("pkgload", quietly = TRUE)) {
        stop(
          paste0(
            "PSOCK workers need the `pkgload` package to load the same ",
            "development copy of multiScaleR as the main R session. ",
            "Install `pkgload`, reinstall multiScaleR, or use `n_cores = 1`."
          ),
          call. = FALSE
        )
      }
      pkgload::load_all(msr_path, quiet = TRUE)
    } else {
      attach_pkg_quietly("multiScaleR")
    }

    list(
      version = as.character(utils::packageVersion("multiScaleR")),
      path = normalizePath(getNamespaceInfo("multiScaleR", "path"),
                           winslash = "/", mustWork = FALSE)
    )
  })

  worker_versions <- vapply(worker_info, `[[`, character(1), "version")
  if (any(worker_versions != msr_version)) {
    stop(
      paste0(
        "PSOCK workers loaded multiScaleR version(s) ",
        paste(unique(worker_versions), collapse = ", "),
        " but the main R session is using version ", msr_version, ". ",
        "Reinstall multiScaleR or use `n_cores = 1`."
      ),
      call. = FALSE
    )
  }

  if (isTRUE(msr_load_all)) {
    worker_paths <- vapply(worker_info, `[[`, character(1), "path")
    if (any(worker_paths != msr_path)) {
      stop(
        paste0(
          "PSOCK workers did not load the same development copy of multiScaleR ",
          "as the main R session. Use `n_cores = 1` or reinstall/load the ",
          "package consistently before running in parallel."
        ),
        call. = FALSE
      )
    }
  }

  invisible(pkg)
}




#' Extract the Namespace from a Model Call
#'
#' This function attempts to extract the package namespace from the call
#' used to fit a model object, when the fitting function was called using
#' `pkg::fun()` or `pkg:::fun()` syntax. Qualifiers inside a formula or another
#' argument do not identify the fitting package.
#'
#' @param x A fitted model object.
#'
#' @return A character string with the namespace (package name), or `NULL`
#'   if the namespace cannot be determined.
#'
#' @details For internal use
#' @rdname extract_namespace
#' @noRd
#' @importFrom insight get_call
extract_namespace <- function(x) {
  fc <- tryCatch(
    get_call(x),
    error = function(e) NULL
  )
  # A qualifier in the formula or data is unrelated to the fitting function.
  if (is.null(fc) || !is.call(fc)) return(NULL)
  fun <- fc[[1L]]
  if (is.call(fun) && length(fun) == 3L &&
      as.character(fun[[1L]]) %in% c("::", ":::"))
    as.character(fun[[2L]]) else NULL
}


extract_call_function_package <- function(x) {
  fc <- tryCatch(
    get_call(x),
    error = function(e) NULL
  )

  if (is.null(fc) || !is.call(fc)) {
    return(NULL)
  }

  fit_fun <- fc[[1]]
  if (is.call(fit_fun) && identical(fit_fun[[1]], as.name("::"))) {
    return(as.character(fit_fun[[2]]))
  }

  if (!is.symbol(fit_fun)) {
    return(NULL)
  }

  fit_fun <- as.character(fit_fun)

  # Search-path entries that hold a function of this name, as
  # utils::find(fit_fun, mode = "function") reports them. find() lists every
  # attached environment with ls() first, which costs milliseconds per call;
  # this runs on every refit, so test each entry with exists() directly.
  attached <- tryCatch({
    sp <- search()
    sp[vapply(seq_along(sp), function(i)
      exists(fit_fun, where = i, mode = "function", inherits = FALSE),
      logical(1))]
  }, error = function(e) character())
  attached <- attached[grepl("^package:", attached)]
  attached <- sub("^package:", "", attached)
  attached <- attached[attached %in% loadedNamespaces()]
  if (length(attached) > 0) {
    return(attached[[1]])
  }

  loaded <- loadedNamespaces()
  has_fun <- vapply(
    loaded,
    function(ns) {
      exists(fit_fun, envir = asNamespace(ns), mode = "function",
             inherits = FALSE)
    },
    logical(1)
  )
  loaded <- loaded[has_fun]
  if (length(loaded) > 0) {
    return(loaded[[1]])
  }

  NULL
}

#' Drop source references from a closure kept in a returned object
#'
#' When multiScaleR is loaded with `keep.source = TRUE` (as covr does, and as
#' `pkgload::load_all()` does in interactive sessions), every closure defined
#' inside a package function carries a source reference to its whole source
#' file. That text then travels with each serialized copy sent to a worker or
#' saved with `saveRDS()`, and it enters the digests that guard stored
#' contexts. Ordinary installs keep no source, so the closure comes back
#' unchanged. `utils::removeSource()` keeps the environment and attributes.
#'
#' @param fn A closure.
#' @return `fn` without source references.
#' @noRd
.msr_drop_srcref <- function(fn) {
  if (is.null(attr(fn, "srcref"))) return(fn)
  utils::removeSource(fn)
}

#' Stop every worker in a cluster, tolerating workers that already died
#'
#' `parallel::stopCluster()` stops the workers in turn and gives up at the
#' first one it cannot reach, so a single worker that died earlier leaves the
#' remaining workers running. Stopping each worker separately shuts down every
#' reachable worker. Cleanup errors are ignored because the caller has either
#' finished its work or is already reporting the error that ended it.
#'
#' @param cl A cluster from `parallel::makeCluster()` or
#'   `parallel::makeForkCluster()`.
#' @return `NULL`, invisibly.
#' @noRd
.msr_stop_cluster <- function(cl) {
  for (i in seq_along(cl)) try(stopCluster(cl[i]), silent = TRUE)
  invisible(NULL)
}


# Parallel refit searches ------------------------------------------------------
#
# A parallel search in multiScale_optim() sends each worker the data its refits
# need once, keeps it in the worker's copy of the namespace, and afterwards
# sends only candidate parameter values. Passing the data as extra arguments to
# optimParallel() sent much more: optimParallel 1.0.3 exports its `...` inside
# an environment whose enclosure is its own frame, and that frame holds the
# same arguments twice more (the forced `...` promises and a `dots` list). Each
# worker therefore unserialized three copies of every argument, and six of the
# model, which was passed both on its own and inside `opt_context`. The
# functions that run on the workers are defined here, at namespace level,
# because a closure created inside multiScale_optim() would carry that
# function's whole frame to every worker.

# Worker-side store for the objective's data. It lives in the namespace rather
# than in each worker's global environment. The main R session never writes to
# it; a cluster's workers are stopped when the search that filled it ends.
.msr_worker_state <- new.env(parent = emptyenv())


#' Data a worker needs to evaluate the refit objective
#'
#' Holds only what `kernel_scale_fn()` reads on a worker. The model travels
#' once, inside `opt_context`: `kernel_scale_fn()` reads
#' `opt_context$fitted_mod` and ignores its separate `fitted_mod` argument
#' whenever a context is supplied. Other fields of `kernel_inputs`, such as the
#' bins of covariates outside the model or `kernel_dat`, stay in the main
#' session.
#'
#' @param kernel_inputs A `multiScaleR_data` object.
#' @param join_by `NULL` or the site-key data frame passed to
#'   `multiScale_optim()`.
#' @param opt_context The optimization context from `build_opt_context()`.
#' @return A list with `d_list`, `cov_df`, `kernel`, `join_by`, and
#'   `opt_context`.
#' @noRd
.msr_worker_payload <- function(kernel_inputs, join_by, opt_context) {
  list(d_list = kernel_inputs$d_list,
       cov_df = kernel_inputs$raw_cov,
       kernel = kernel_inputs$kernel,
       join_by = join_by,
       opt_context = opt_context)
}


# Runs on a worker: keep the payload for the objective calls that follow.
.msr_set_worker_payload <- function(payload) {
  assign("payload", payload, envir = .msr_worker_state)
  invisible(NULL)
}


# Runs on a worker: the stored payload, or an error when none was sent.
.msr_get_worker_payload <- function() {
  payload <- get0("payload", envir = .msr_worker_state, inherits = FALSE)
  if (is.null(payload))
    stop("This parallel worker has not received the optimization data.",
         call. = FALSE)
  payload
}


#' Refit objective evaluated on a parallel worker
#'
#' The function `optimParallel()` sends to the workers in place of
#' `kernel_scale_fn()`. It takes only the candidate parameters and reads
#' everything else from the payload stored by `.msr_prepare_workers()`, so
#' each evaluation sends a few hundred bytes. It returns exactly what
#' `kernel_scale_fn()` returns for the same inputs.
#'
#' @param par Candidate parameters on the optimizer's scale.
#' @return The negative log-likelihood, or the `1e6^10` failure value.
#' @noRd
.msr_worker_objective <- function(par) {
  p <- .msr_get_worker_payload()
  kernel_scale_fn(par = par, d_list = p$d_list, cov_df = p$cov_df,
                  kernel = p$kernel, fitted_mod = NULL, join_by = p$join_by,
                  opt_context = p$opt_context)
}


# Runs on a worker: one short screening search from `par`, reading the stored
# payload. Returns what .msr_screen_run() returns.
.msr_worker_screen <- function(par, lwr, uppr, screen_maxit) {
  p <- .msr_get_worker_payload()
  .msr_screen_run(par = par, lwr = lwr, uppr = uppr, fitted_mod = NULL,
                  kernel_inputs = list(d_list = p$d_list, raw_cov = p$cov_df,
                                       kernel = p$kernel),
                  join_by = p$join_by, opt_context = p$opt_context,
                  screen_maxit = screen_maxit)
}


# Runs on a worker: evaluate the objective once at `par` and report the value
# or the error. A refit that cannot find an object named in the model's call
# stops instead of returning the failure value.
.msr_worker_probe <- function(par) {
  tryCatch({
    p <- .msr_get_worker_payload()
    context <- p$opt_context
    context$stop_on_lookup_error <- TRUE
    value <- kernel_scale_fn(par = par, d_list = p$d_list, cov_df = p$cov_df,
                             kernel = p$kernel, fitted_mod = NULL,
                             join_by = p$join_by, opt_context = context)
    list(value = as.numeric(value), error = NA_character_)
  }, error = function(e) list(value = NA_real_, error = conditionMessage(e)))
}


#' Send the optimization data to every worker once and check the workers
#'
#' Stores `payload` on each worker, then evaluates the objective once on every
#' worker at `probe_par` and compares each value with the main session's.
#' PSOCK workers start without the user's workspace, so a model whose fitting
#' call names an object that exists only there (for example
#' `glmmTMB(fml, data = md, family = fam)` run at top level) cannot be refitted
#' on them. Without this check every worker refit returns the failure value and
#' the search stops at its start, which the start-stall diagnostic then blames
#' on the starting model.
#'
#' @param cl A cluster that `cluster_prep()` has prepared.
#' @param payload The list from `.msr_worker_payload()`.
#' @param probe_par Parameters at which to evaluate the objective.
#' @param probe_value The main session's objective value at `probe_par`, from
#'   the probe in `multiScale_optim()`. `NULL` computes it here.
#' @return The workers' objective values, invisibly. Stops when a worker fails
#'   or disagrees with the main session (see `.msr_check_worker_probe()`).
#' @noRd
.msr_prepare_workers <- function(cl, payload, probe_par, probe_value = NULL) {
  if (is.null(probe_value)) {
    context <- payload$opt_context
    context$stop_on_lookup_error <- TRUE
    probe_value <- kernel_scale_fn(par = probe_par, d_list = payload$d_list,
                                   cov_df = payload$cov_df,
                                   kernel = payload$kernel, fitted_mod = NULL,
                                   join_by = payload$join_by,
                                   opt_context = context)
  }
  parallel::clusterCall(cl, .msr_set_worker_payload, payload)
  results <- parallel::clusterCall(cl, .msr_worker_probe, probe_par)
  .msr_check_worker_probe(results, probe_value)
}


#' Compare the workers' probe values with the main session's
#'
#' A worker fails the check when it reports an error, when it returns the
#' failure value (or a non-finite value) although the main session found a
#' finite value, or when its value differs from the main session's by more
#' than `tolerance` relative to the larger of 1 and the main value. When the
#' main session's own value is the failure value, only errors count, because
#' the workers may share the same numerical failure at that one scale.
#'
#' @param results List of `list(value, error)` from `.msr_worker_probe()`, one
#'   per worker.
#' @param main_value The main session's objective value at the same
#'   parameters.
#' @param penalty The objective's failure value.
#' @param tolerance Relative tolerance for agreement.
#' @return The workers' values, invisibly.
#' @noRd
.msr_check_worker_probe <- function(results, main_value, penalty = 1e6^10,
                                    tolerance = 1e-6) {
  errors <- vapply(results, function(x) {
    e <- if (is.list(x)) x$error else NULL
    if (is.character(e) && length(e) == 1L) e else
      "The worker returned no probe result."
  }, character(1))
  values <- vapply(results, function(x) {
    v <- if (is.list(x)) x$value else NULL
    if (is.numeric(v) && length(v) == 1L) as.numeric(v) else NA_real_
  }, numeric(1))
  main_ok <- is.numeric(main_value) && length(main_value) == 1L &&
    is.finite(main_value) && main_value < penalty
  lead <- paste0(
    "The parallel workers could not refit the model at the starting scales",
    if (main_ok) ", although the main R session could", ". PSOCK workers ",
    "(always used on Windows) start without the objects in your R session, ",
    "so a fitting call that names one of them fails there. ")
  remedy <- " Use `n_cores = 1` to search in the main R session instead."

  failed <- which(!is.na(errors))
  if (length(failed)) {
    stop(lead, "Worker ", failed[1L], " reported: ", errors[failed[1L]],
         remedy, call. = FALSE)
  }
  if (!main_ok) return(invisible(values))

  failed <- which(!is.finite(values) | values >= penalty)
  if (length(failed)) {
    stop(lead, "Worker ", failed[1L], " found no finite log-likelihood.",
         .msr_lookup_error_hint(), remedy, call. = FALSE)
  }
  off <- which(abs(values - main_value) > tolerance * max(1, abs(main_value)))
  if (length(off)) {
    stop("The parallel workers do not reproduce the main R session's ",
         "log-likelihood at the starting scales (",
         format(-main_value, digits = 10), " in the main session, ",
         format(-values[off[1L]], digits = 10), " on worker ", off[1L], "). ",
         "A name in the model's fitting call may refer to a different object ",
         "on the workers, or the workers may have loaded different package ",
         "versions.", remedy, call. = FALSE)
  }
  invisible(values)
}
