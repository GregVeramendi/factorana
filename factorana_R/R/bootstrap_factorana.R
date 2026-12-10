# Bootstrap inference for factorana, designed for the "estimate one stage at a
# time, across many bootstrap samples, on a compute cluster" workflow used by
# the legacy backend. The pieces are deliberately small and restartable:
#
#   generate_bootstrap_samples()  -- draw and persist the resampling weights once
#   bootstrap_fit_sample()        -- estimate ONE stage for ONE sample (idempotent)
#   collect_bootstrap()           -- read finished samples -> SE + percentile CIs
#   bootstrap_simulate_sample()   -- simulate ONE sample, its units drawn from that sample
#   bootstrap_factorana()         -- single-node convenience driver over the above
#
# The samples are one object in one file (bootstrap_samples.rds): an integer matrix with one
# row per observation and one column per bootstrap sample, each cell the number of times the
# observation was drawn.
#
# Resampling uses integer frequency weights (cluster or row multiplicities)
# rather than physically duplicating rows. Estimating with these weights is
# numerically identical to estimating on the expanded data, and it reuses the
# existing per-observation weight machinery (model_system$weights). A cluster
# drawn k times simply gets weight k on its rows, which sidesteps any
# duplicate-id bookkeeping.
#
# A model with a weight variable of its own (define_model_system(weights = )) keeps it:
# the weight of a row in the fit of a sample is its frequency times that variable, and the
# simulation of the sample draws a row in proportion to the same product.

#' Generate and persist bootstrap resampling weights
#'
#' Draws `R` bootstrap replicates by resampling clusters (or rows) with
#' replacement and records, for each replicate, the integer frequency weight of
#' every row (the number of times its cluster was drawn). The weights are saved
#' once so that the same replicate is reproducible across nodes and across
#' restarts.
#'
#' All samples are held in one table, saved as one file: `weights` has one row
#' per row of `data` and one column per bootstrap sample (named `"1"` to
#' `"R"`), and a cell is the number of times that observation enters that
#' sample. With `id_var` the object also stores the identifier of each row, and
#' [bootstrap_fit_sample()] stops when the data it receives have other
#' identifiers or another row order.
#'
#' @param data Data frame used for estimation.
#' @param R Number of bootstrap replicates.
#' @param cluster Optional cluster id: a column name in `data` or a vector of
#'   length `nrow(data)`. If `NULL`, an ordinary row (nonparametric) bootstrap
#'   is used (each row is its own cluster).
#' @param dir Optional directory to write the samples object to (as
#'   `bootstrap_samples.rds`). Created if it does not exist.
#' @param seed Optional integer seed for reproducibility.
#' @param overwrite If `FALSE` (default), the call stops when `dir` already
#'   holds a `bootstrap_samples.rds`, so that fits already estimated keep the
#'   samples they were drawn from. `TRUE` draws new samples and replaces the file.
#' @param id_var Optional name of a column of `data` that identifies its rows
#'   (no missing and no repeated value). Stored in the object as `ids`.
#' @return A `factorana_boot_samples` list with `weights` (an integer
#'   `nrow(data)` x `R` matrix, columns named by sample number), `ids` and
#'   `id_var` (`NULL` without `id_var`), and metadata (`R`, `nobs`,
#'   `n_clusters`, `cluster`, `seed`).
#'   Invisibly returns the same object when `dir` is supplied.
#' @seealso [bootstrap_fit_sample()], [collect_bootstrap()], [bootstrap_factorana()]
#' @export
generate_bootstrap_samples <- function(data, R, cluster = NULL, dir = NULL,
                                       seed = NULL, overwrite = FALSE, id_var = NULL) {
  nobs <- nrow(data)
  ids <- NULL
  if (!is.null(id_var)) {
    if (!is.character(id_var) || length(id_var) != 1L || !id_var %in% colnames(data)) {
      stop("`id_var` must be the name of a column of `data`.")
    }
    ids <- data[[id_var]]
    if (anyNA(ids) || anyDuplicated(ids) > 0L) {
      stop("`id_var` ('", id_var, "') must identify the rows of `data`: it has missing or repeated values.")
    }
  }
  if (!is.numeric(R) || length(R) != 1L || R < 1) stop("`R` must be a positive integer.")
  R <- as.integer(R)
  if (!is.null(dir)) {
    samples_file <- file.path(dir, "bootstrap_samples.rds")
    if (file.exists(samples_file) && !isTRUE(overwrite)) {
      stop("'", samples_file, "' already exists. The samples are drawn once, and every fit ",
           "reads them from this file. Pass the file to bootstrap_fit_sample(), or set ",
           "overwrite = TRUE to draw new samples.")
    }
  }
  if (!is.null(seed)) set.seed(seed)

  if (is.null(cluster)) {
    cl <- seq_len(nobs)  # row bootstrap: every row its own cluster
  } else if (length(cluster) == 1L && is.character(cluster)) {
    if (!cluster %in% colnames(data)) stop("cluster column '", cluster, "' not found in `data`.")
    cl <- data[[cluster]]
  } else {
    if (length(cluster) != nobs) stop("`cluster` length must equal nrow(data).")
    cl <- cluster
  }
  if (anyNA(cl)) stop("`cluster` must not contain NA.")

  uniq <- unique(cl)
  G <- length(uniq)
  if (G < 2L) stop("Need at least 2 clusters to bootstrap; found ", G, ".")
  cl_idx <- match(cl, uniq)
  rows_by_cluster <- split(seq_len(nobs), cl_idx)

  W <- matrix(0L, nobs, R)
  for (b in seq_len(R)) {
    mult <- tabulate(sample.int(G, G, replace = TRUE), nbins = G)
    w <- integer(nobs)
    for (g in which(mult > 0L)) w[rows_by_cluster[[g]]] <- mult[g]
    W[, b] <- w
  }

  colnames(W) <- as.character(seq_len(R))
  samples <- list(weights = W, R = R, nobs = nobs, n_clusters = G,
                  cluster = if (is.null(cluster)) NULL else cluster, seed = seed,
                  id_var = id_var, ids = ids)
  class(samples) <- "factorana_boot_samples"

  if (!is.null(dir)) {
    if (!dir.exists(dir)) dir.create(dir, recursive = TRUE)
    saveRDS(samples, file.path(dir, "bootstrap_samples.rds"))
    return(invisible(samples))
  }
  samples
}

# The samples of a bootstrap directory: the saved file when the directory has one, a new draw
# otherwise. A saved file that does not fit the call stops the run.
bootstrap_samples_of_dir <- function(data, R, cluster, dir, seed, id_var = NULL) {
  samples_file <- file.path(dir, "bootstrap_samples.rds")
  if (!file.exists(samples_file)) {
    return(generate_bootstrap_samples(data, R = R, cluster = cluster, dir = dir, seed = seed,
                                      id_var = id_var))
  }
  samples <- readRDS(samples_file)
  if (!inherits(samples, "factorana_boot_samples")) {
    stop("'", samples_file, "' is not a factorana_boot_samples object.")
  }
  differs <- c(
    if (samples$nobs != nrow(data)) sprintf("%d rows (the data have %d)", samples$nobs, nrow(data)),
    if (samples$R != as.integer(R)) sprintf("%d samples (the call asks for %d)", samples$R, as.integer(R)),
    if (!identical(samples$cluster, cluster)) "another cluster variable",
    if (!is.null(id_var) && !identical(samples$id_var, id_var)) "another id_var",
    if (!is.null(seed) && !is.null(samples$seed) && !identical(as.numeric(seed), as.numeric(samples$seed)))
      sprintf("seed %s (the call gives %s)", format(samples$seed), format(seed))
  )
  if (length(differs) > 0L) {
    stop("'", samples_file, "' holds samples drawn with ", paste(differs, collapse = ", "),
         ". Use another directory, or delete the file and the fits estimated from it.")
  }
  message("Using the bootstrap samples saved in '", samples_file, "'")
  samples
}

#' Estimate one stage for one bootstrap sample (restartable)
#'
#' Fits `model_system` to the data reweighted by bootstrap sample `sample_id`
#' and writes the result to `stage_dir/sample_<id>.rds`. If that file already
#' exists it returns immediately, so an interrupted run (or a rebooted node)
#' simply re-runs the missing samples. This is the unit of work to scatter
#' across a compute cluster (one array-job task per `sample_id`).
#'
#' Rows whose bootstrap weight is zero are dropped, and each remaining row is
#' weighted by its integer frequency. When the model has a weight variable
#' (`define_model_system(weights = )`), the weight of a row is its frequency
#' times that variable, as in the legacy likelihood, which multiplies the
#' contribution of an observation by both. For a
#' multi-stage workflow, set `model_system$previous_stage` (built from this
#' sample's previous-stage fit) before calling, so each replicate chains on its
#' own earlier stage.
#'
#' The saved fit carries `bootstrap_sample_id` and `bootstrap_model_weights`,
#' the name of the weight variable of the model (`NA` for a model without one).
#' Its `model_system$weights` names the temporary column `weight_col`.
#'
#' A factor-mean covariate or an SE covariate is centered at its mean over the
#' units of the sample (a row counts as often as it was drawn), which is the
#' centering of the fit on the expanded data. The weight variable of the model
#' does not enter this mean.
#'
#' @param model_system A `model_system` (already carrying `previous_stage` for
#'   this sample if estimating a later stage).
#' @param data The full data frame used to generate the samples.
#' @param samples A `factorana_boot_samples` object or a path to a
#'   `bootstrap_samples.rds` file.
#' @param sample_id Integer replicate index (1..R).
#' @param stage_dir Directory for this stage's per-sample result files.
#' @param control Estimation control (see [define_estimation_control()]).
#' @param ... Passed to [estimate_model_rcpp()] (e.g. `optimizer`, `parallel`,
#'   `init_params`). `factor_scores`, `factor_ses` and `init_factor_scores` hold
#'   one row per row of `data`, and the function keeps the rows of the drawn
#'   observations. `use_hessian = "never"` estimates the sample without any
#'   Hessian. The fit then has no standard errors of its own, which
#'   [collect_bootstrap()] does not use.
#' @param weight_col Name of the temporary weight column added to the data.
#' @param overwrite If `TRUE`, re-estimate even if the output file exists.
#' @return Invisibly, the path to the written result file.
#' @seealso [generate_bootstrap_samples()], [collect_bootstrap()]
#' @export
bootstrap_fit_sample <- function(model_system, data, samples, sample_id,
                                 stage_dir, control = NULL, ...,
                                 weight_col = ".bootw", overwrite = FALSE) {
  if (is.character(samples)) samples <- readRDS(samples)
  if (!inherits(samples, "factorana_boot_samples")) {
    stop("`samples` must be a factorana_boot_samples object or a path to one.")
  }
  if (!dir.exists(stage_dir)) dir.create(stage_dir, recursive = TRUE)
  out_file <- file.path(stage_dir, sprintf("sample_%d.rds", as.integer(sample_id)))
  if (file.exists(out_file) && !overwrite) return(invisible(out_file))

  sample_id <- as.integer(sample_id)
  if (weight_col %in% colnames(data)) {
    stop("`weight_col` ('", weight_col, "') already exists in `data`; choose another.")
  }
  w <- bootstrap_sample_frequencies(samples, sample_id, data)
  keep <- w > 0L
  data_b <- data[keep, , drop = FALSE]
  # The weight of a row is its frequency in the sample, times the weight variable of the
  # model when it has one.
  model_weights <- model_system$weights
  w_b <- w[keep]
  if (!is.null(model_weights)) {
    if (!model_weights %in% colnames(data)) {
      stop("bootstrap_fit_sample: the weight variable '", model_weights,
           "' of the model is not a column of `data`.")
    }
    w_b <- w_b * data_b[[model_weights]]
  }
  data_b[[weight_col]] <- w_b

  ms_b <- model_system
  ms_b$weights <- weight_col

  # Arguments with one row per observation follow the rows kept
  dots <- list(...)
  for (nm in intersect(names(dots), c("factor_scores", "factor_ses", "init_factor_scores"))) {
    v <- dots[[nm]]
    if (is.null(v)) next
    n_v <- if (is.null(dim(v))) length(v) else nrow(v)
    if (n_v == nrow(data)) {
      dots[[nm]] <- if (is.null(dim(v))) v[keep] else v[keep, , drop = FALSE]
    } else if (n_v != sum(keep)) {
      stop(sprintf("`%s` has %d rows. It needs one row per row of `data` (%d).",
                   nm, n_v, nrow(data)))
    }
  }

  # The factor-mean and SE covariates are centered at their mean over the units of the
  # sample, which counts a row as often as it was drawn. That is the centering of the fit on
  # the expanded data. An earlier stage of the sample hands down the same values.
  center_names <- .covariate_center_names(model_system)
  if (!is.null(center_names) && is.null(dots$covariate_centers)) {
    absent <- setdiff(center_names, colnames(data_b))
    if (length(absent) > 0L) {
      stop("bootstrap_fit_sample: covariate(s) ", paste(sQuote(absent), collapse = ", "),
           " of the factor model are not columns of `data`.")
    }
    freq_b <- w[keep]
    dots$covariate_centers <- vapply(center_names, function(nm)
      sum(freq_b * data_b[[nm]]) / sum(freq_b), numeric(1))
  }

  fit <- do.call(estimate_model_rcpp, c(list(ms_b, data_b, control = control), dots))
  fit$bootstrap_sample_id <- sample_id
  # `fit$model_system$weights` names the temporary column. The weight variable of the
  # model is kept here, for the simulation of the sample.
  fit$bootstrap_model_weights <- if (is.null(model_weights)) NA_character_ else model_weights
  saveRDS(fit, out_file)
  invisible(out_file)
}

# The frequencies of one bootstrap sample, one per row of `data`, after checking that `data`
# are the rows the samples were drawn for.
bootstrap_sample_frequencies <- function(samples, sample_id, data) {
  if (length(sample_id) != 1L || is.na(sample_id) || sample_id < 1L || sample_id > samples$R) {
    stop("`sample_id` (", sample_id, ") out of range 1..", samples$R, ".")
  }
  if (nrow(data) != samples$nobs) {
    stop("nrow(data) (", nrow(data), ") does not match the sampled nobs (",
         samples$nobs, ").")
  }
  if (!is.null(samples$id_var)) {
    if (!samples$id_var %in% colnames(data)) {
      stop("The samples were drawn with id_var = '", samples$id_var, "', which is not a column of `data`.")
    }
    if (!identical(as.character(data[[samples$id_var]]), as.character(samples$ids))) {
      stop("The rows of `data` are not the rows the samples were drawn for: '", samples$id_var,
           "' has other values or another order.")
    }
  }
  samples$weights[, sample_id]
}

#' Simulate one bootstrap sample, its units drawn from that sample
#'
#' Calls [simulate_factor_model()] with the frequencies of bootstrap sample
#' `sample_id` as resampling weights. A simulated unit takes its covariates
#' from a row of `data` drawn with probability proportional to the number of
#' times the row enters the sample, so a row the sample leaves out is never
#' drawn. The simulated data of a sample then reflect its estimates and its
#' observations, as every other step of the bootstrap does.
#'
#' When the model has a weight variable (`define_model_system(weights = )`),
#' the probability of a row is proportional to its frequency times that
#' variable. These are the weights [bootstrap_fit_sample()] gives the rows in
#' the estimation of the sample, and `data` must hold the variable.
#'
#' With the same `seed` for every sample, unit `i` has the same factor, type
#' and shock draws in every sample and in the simulation of the full sample
#' (a call of [simulate_factor_model()] without `weights`). Only the row that
#' supplies its covariates differs.
#'
#' @param object The fit of this sample (the `factorana_result` saved by
#'   [bootstrap_fit_sample()]), or a `model_system` with `params` in `...`.
#'   The function stops when a fit belongs to another sample.
#' @param data The full data frame the samples were drawn for, one row per
#'   observation. It can be a copy prepared for the simulation (recoded
#'   missing values, for example) with the same rows in the same order.
#' @param samples A `factorana_boot_samples` object or a path to a
#'   `bootstrap_samples.rds` file.
#' @param sample_id Integer replicate index (1..R).
#' @param ... Passed to [simulate_factor_model()] (`n`, `seed`, `layout`,
#'   `detail`, `csv_file`, `rds_file` and the others). `weights` is set by this
#'   function.
#' @return The simulated table of [simulate_factor_model()].
#' @seealso [simulate_factor_model()], [bootstrap_fit_sample()],
#'   [generate_bootstrap_samples()]
#' @export
bootstrap_simulate_sample <- function(object, data, samples, sample_id, ...) {
  if (is.character(samples)) samples <- readRDS(samples)
  if (!inherits(samples, "factorana_boot_samples")) {
    stop("`samples` must be a factorana_boot_samples object or a path to one.")
  }
  if ("weights" %in% names(list(...))) {
    stop("bootstrap_simulate_sample() sets `weights` to the frequencies of the sample. ",
         "Call simulate_factor_model() to give other weights.")
  }
  if (!inherits(object, "factorana_result") && !inherits(object, "model_system")) {
    stop("`object` must be a 'factorana_result' or a 'model_system'.")
  }
  sample_id <- as.integer(sample_id)
  w <- bootstrap_sample_frequencies(samples, sample_id, data)
  fit_id <- if (inherits(object, "factorana_result")) object$bootstrap_sample_id else NULL
  if (!is.null(fit_id) && !identical(as.integer(fit_id), sample_id)) {
    stop("`object` is the fit of bootstrap sample ", fit_id, ", and `sample_id` is ", sample_id, ".")
  }
  # A row is drawn in proportion to its frequency, times the weight variable of the model
  # when it has one: the weights of the rows in the estimation of the sample.
  model_weight <- .sim_model_weight_var(object)
  if (!is.null(model_weight)) {
    w <- w * .sim_model_weight_values(data, model_weight, "bootstrap_simulate_sample")
  }
  simulate_factor_model(object, data, weights = w, ...)
}

#' Collect finished bootstrap samples into standard errors and intervals
#'
#' Reads every `sample_<id>.rds` in `stage_dir`, stacks the estimates, and
#' returns the bootstrap covariance, bootstrap standard errors, and percentile
#' confidence intervals. Non-converged replicates are dropped by default.
#'
#' @param stage_dir Directory of per-sample result files.
#' @param conf_level Confidence level for percentile intervals.
#' @param require_convergence Drop replicates with `convergence != 0`.
#' @return A `factorana_bootstrap` list with `boot_se`, `boot_cov`, `ci`
#'   (a data frame of percentile intervals and bootstrap SEs), the stacked
#'   `estimates`, and counts (`n_total`, `n_converged`, `n_used`).
#' @seealso [generate_bootstrap_samples()], [bootstrap_fit_sample()]
#' @export
collect_bootstrap <- function(stage_dir, conf_level = 0.95,
                              require_convergence = TRUE) {
  files <- list.files(stage_dir, pattern = "^sample_[0-9]+\\.rds$", full.names = TRUE)
  if (length(files) == 0L) stop("No sample_*.rds files found in '", stage_dir, "'.")
  ids <- as.integer(sub("^sample_([0-9]+)\\.rds$", "\\1", basename(files)))
  files <- files[order(ids)]; ids <- sort(ids)

  fits <- lapply(files, readRDS)
  conv <- vapply(fits, function(f) isTRUE(f$convergence == 0L), logical(1))
  pnames <- names(fits[[1]]$estimates)
  E <- do.call(rbind, lapply(fits, function(f) f$estimates[pnames]))
  rownames(E) <- ids
  colnames(E) <- pnames

  use <- if (require_convergence) conv else rep(TRUE, length(fits))
  if (sum(use) < 2L) {
    stop("Fewer than 2 usable bootstrap replicates (",
         sum(use), " of ", length(fits),
         if (require_convergence) " converged" else "", ").")
  }
  Ek <- E[use, , drop = FALSE]

  boot_cov <- stats::cov(Ek)
  boot_se  <- sqrt(diag(boot_cov))
  alpha <- 1 - conf_level
  qs <- t(apply(Ek, 2L, stats::quantile, probs = c(alpha / 2, 1 - alpha / 2),
                na.rm = TRUE))

  out <- list(
    boot_se = boot_se,
    boot_cov = boot_cov,
    ci = data.frame(parameter = pnames,
                    lower = unname(qs[, 1]), upper = unname(qs[, 2]),
                    boot_se = unname(boot_se), row.names = NULL),
    estimates = E,
    converged = setNames(conv, ids),
    n_total = length(fits),
    n_converged = sum(conv),
    n_used = nrow(Ek),
    conf_level = conf_level
  )
  class(out) <- "factorana_bootstrap"
  out
}

#' Single-node bootstrap driver (convenience over the primitives)
#'
#' Generates `R` bootstrap samples, fits every replicate in a local loop (each
#' fit is restartable via `stage_dir/sample_<id>.rds`), and collects the
#' results. A later call on the same `stage_dir` reads the samples saved there
#' and draws none, and it stops when the saved samples do not fit the call
#' (number of rows, `R`, `cluster` or `seed`). For a single estimation stage on
#' one machine. For multi-stage,
#' distributed, or restart-heavy workflows, use the primitives
#' ([generate_bootstrap_samples()], [bootstrap_fit_sample()],
#' [collect_bootstrap()]) directly so each stage and sample is an independent,
#' resumable job.
#'
#' @inheritParams generate_bootstrap_samples
#' @param model_system A `model_system`.
#' @param control Estimation control.
#' @param stage_dir Directory for per-sample result files (and the samples object).
#' @param conf_level Confidence level for percentile intervals.
#' @param ... Passed to [estimate_model_rcpp()].
#' @return A `factorana_bootstrap` object (see [collect_bootstrap()]).
#' @seealso [generate_bootstrap_samples()], [bootstrap_fit_sample()], [collect_bootstrap()]
#' @export
bootstrap_factorana <- function(model_system, data, R, cluster = NULL,
                                stage_dir, control = NULL, seed = NULL,
                                conf_level = 0.95, ..., id_var = NULL) {
  samples <- bootstrap_samples_of_dir(data, R = R, cluster = cluster,
                                      dir = stage_dir, seed = seed, id_var = id_var)
  for (b in seq_len(samples$R)) {
    bootstrap_fit_sample(model_system, data, samples, sample_id = b,
                         stage_dir = stage_dir, control = control, ...)
  }
  collect_bootstrap(stage_dir, conf_level = conf_level)
}

#' Multi-stage single-node bootstrap driver
#'
#' Runs a multi-stage bootstrap on one machine: for each replicate, fits each
#' stage in turn, chaining every stage on that replicate's own earlier-stage
#' fits. Each (stage, sample) fit is written to `dir/stage_<k>/sample_<id>.rds`
#' and skipped if it already exists, so an interrupted run resumes where it
#' stopped. The samples are drawn in the first call and saved in `dir`, and a
#' later call reads that file, so every stage of a replicate uses one draw. If a
#' stage fails to converge for a replicate, its later stages are
#' skipped (so a bad earlier fit is not chained forward).
#'
#' For distributed (multi-node) runs, drive the same per-stage, per-sample work
#' with [bootstrap_fit_sample()] directly (one array-job task per sample), which
#' is what this driver does internally.
#'
#' @param stage_builders A list of functions, one per stage, each with the
#'   signature `function(prev_fits, data)` returning the `model_system` for that
#'   stage. For the first stage `prev_fits` is an empty list; for later stages
#'   `prev_fits[[k]]` is the fitted result of stage `k` for the current
#'   replicate (use it to construct the stage's `previous_stage`).
#' @param data Data frame.
#' @param R Number of bootstrap replicates.
#' @param cluster Optional cluster id (column name in `data` or a vector); see
#'   [generate_bootstrap_samples()].
#' @param dir Directory holding the samples object and the per-stage
#'   subdirectories (`stage_1/`, `stage_2/`, ...).
#' @param control Estimation control.
#' @param seed Optional seed for sample generation.
#' @param conf_level Confidence level for percentile intervals.
#' @param ... Passed to [estimate_model_rcpp()] for every stage fit.
#' @param id_var Optional name of a column of `data` that identifies its rows;
#'   see [generate_bootstrap_samples()].
#' @return A `factorana_bootstrap_multistage` list with a per-stage
#'   [collect_bootstrap()] summary in `stages` and `final` pointing at the last
#'   stage.
#' @seealso [bootstrap_factorana()], [bootstrap_fit_sample()], [collect_bootstrap()]
#' @export
bootstrap_factorana_multistage <- function(stage_builders, data, R, cluster = NULL,
                                           dir, control = NULL, seed = NULL,
                                           conf_level = 0.95, ..., id_var = NULL) {
  if (!is.list(stage_builders) || length(stage_builders) < 1L ||
      !all(vapply(stage_builders, is.function, logical(1)))) {
    stop("`stage_builders` must be a non-empty list of functions ",
         "with signature function(prev_fits, data).")
  }
  n_stages <- length(stage_builders)
  samples <- bootstrap_samples_of_dir(data, R = R, cluster = cluster,
                                      dir = dir, seed = seed, id_var = id_var)
  stage_dirs <- file.path(dir, sprintf("stage_%d", seq_len(n_stages)))

  for (b in seq_len(samples$R)) {
    prev_fits <- list()
    for (k in seq_len(n_stages)) {
      if (k > 1L && !isTRUE(prev_fits[[k - 1L]]$convergence == 0L)) {
        message(sprintf("Sample %d: stage %d did not converge; skipping later stages.",
                        b, k - 1L))
        break
      }
      ms_k <- stage_builders[[k]](prev_fits, data)
      f <- bootstrap_fit_sample(ms_k, data, samples, sample_id = b,
                                stage_dir = stage_dirs[k], control = control, ...)
      prev_fits[[k]] <- readRDS(f)
    }
  }

  stages <- lapply(stage_dirs, function(d) {
    if (length(list.files(d, pattern = "^sample_[0-9]+\\.rds$")) > 0L) {
      collect_bootstrap(d, conf_level = conf_level, require_convergence = TRUE)
    } else {
      NULL
    }
  })
  names(stages) <- sprintf("stage_%d", seq_len(n_stages))

  out <- list(stages = stages, final = stages[[n_stages]],
              n_stages = n_stages, n_replicates = samples$R)
  class(out) <- "factorana_bootstrap_multistage"
  out
}

#' @export
print.factorana_bootstrap_multistage <- function(x, ...) {
  cat("factorana multi-stage bootstrap:", x$n_stages, "stages,",
      x$n_replicates, "replicates\n\n")
  for (k in seq_len(x$n_stages)) {
    st <- x$stages[[k]]
    if (is.null(st)) {
      cat(sprintf("Stage %d: (no completed samples)\n", k))
    } else {
      cat(sprintf("Stage %d: %d of %d replicates used (%d converged)\n",
                  k, st$n_used, st$n_total, st$n_converged))
    }
  }
  cat("\nFinal-stage percentile intervals:\n")
  if (!is.null(x$final)) print(utils::head(x$final$ci, 20), row.names = FALSE)
  invisible(x)
}

#' @export
print.factorana_bootstrap <- function(x, ...) {
  cat("factorana bootstrap:", x$n_used, "of", x$n_total,
      "replicates used (", x$n_converged, "converged)\n")
  cat("Confidence level:", x$conf_level, "\n\n")
  print(utils::head(x$ci, 20), row.names = FALSE)
  if (nrow(x$ci) > 20) cat("... (", nrow(x$ci) - 20, "more parameters)\n")
  invisible(x)
}

#' @export
print.factorana_boot_samples <- function(x, ...) {
  cat(sprintf("factorana bootstrap samples: %d samples of %d observations", x$R, x$nobs))
  if (!is.null(x$cluster)) cat(sprintf(", %d clusters", x$n_clusters))
  if (!is.null(x$seed)) cat(sprintf(", seed %s", format(x$seed)))
  cat("\nweights: one row per observation, one column per sample, a cell is the frequency\n")
  r <- seq_len(min(6L, x$nobs)); k <- seq_len(min(8L, x$R))
  corner <- x$weights[r, k, drop = FALSE]
  rownames(corner) <- if (is.null(x$ids)) r else as.character(x$ids[r])
  print(corner)
  if (x$nobs > 6L || x$R > 8L) cat("...\n")
  invisible(x)
}
