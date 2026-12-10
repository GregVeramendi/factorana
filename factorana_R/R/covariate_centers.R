# Centering values of the factor-mean covariates (`factor_covariates`) and of the SE
# covariates (`se_covariates`).
#
# A covariate x enters the factor distribution as x - c. The value c is one number per
# covariate for the whole fit: the mean of x over the rows of the estimation data. It is
# computed once in R and passed to every C++ model built for the fit, because a model
# that holds a part of the sample (a block of rows on a parallel worker, a subset of rows
# for factor scores) cannot compute it from its own rows. The fit keeps the values in
# `covariate_centers`, and the standard errors, the factor scores and the simulation of
# that fit read them there.

# Names of the covariates that are centered, or NULL when the model has none.
.covariate_center_names <- function(model_system) {
  nms <- unique(c(model_system$factor$factor_covariates, model_system$factor$se_covariates))
  if (length(nms) == 0L) NULL else nms
}

# The centering values of a model on `data_mat`: a named numeric vector, or NULL for a
# model without such covariates. The value of a covariate is, in this order: the value in
# `given` (the `covariate_centers` argument of estimate_model_rcpp()), the value of the
# earlier stage the model is chained on (`previous_stage`), the mean over the rows of
# `data_mat`. With `check_variation`, a covariate that is constant over the rows stops, as
# its coefficient is then not identified.
.covariate_centers <- function(model_system, data_mat, given = NULL, check_variation = TRUE) {
  fac_cov <- model_system$factor$factor_covariates
  se_cov <- model_system$factor$se_covariates
  nms <- .covariate_center_names(model_system)

  if (!is.null(given)) {
    if (!is.numeric(given) || is.null(names(given)) || anyNA(given) ||
        anyDuplicated(names(given)) > 0L) {
      stop("`covariate_centers` must be a named numeric vector without missing values, ",
           "one value per covariate.")
    }
    unknown <- setdiff(names(given), nms)
    if (length(unknown) > 0L) {
      stop("`covariate_centers` names no factor-mean or SE covariate of the model: ",
           paste(sQuote(unknown), collapse = ", "), ".")
    }
  }
  if (is.null(nms)) return(NULL)

  label <- function(nm) if (nm %in% fac_cov) "Factor mean covariate" else "SE covariate"
  arg <- function(nm) if (nm %in% fac_cov) "factor_covariates" else "se_covariates"

  inherited <- model_system$previous_stage_info$covariate_centers
  centers <- stats::setNames(numeric(length(nms)), nms)
  for (nm in nms) {
    if (!nm %in% colnames(data_mat)) stop(label(nm), " '", nm, "' not found in data")
    x <- data_mat[, nm]
    if (anyNA(x)) {
      stop(label(nm), " '", nm, "' has missing values. Every observation needs a value, ",
           "because the covariate enters the factor distribution of every observation.")
    }
    if (check_variation) {
      v <- mean((x - mean(x))^2)
      if (v < 1e-10) {
        stop(label(nm), " '", nm, "' has near-zero variance (variance = ",
             format(v, digits = 6), "). This covariate is constant or near-constant and its ",
             "coefficient is not identified. Remove it from ", arg(nm), ".")
      }
    }
    centers[[nm]] <- if (nm %in% names(given)) {
      given[[nm]]
    } else if (nm %in% names(inherited)) {
      inherited[[nm]]
    } else {
      mean(x)
    }
  }
  centers
}
