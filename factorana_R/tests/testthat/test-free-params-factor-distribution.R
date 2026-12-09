# A parameter of the factor distribution freed in a later stage (free_params).
#
# The models of the earlier stage are held fixed, and a fixed model is evaluated for its
# likelihood only. A factor variance or correlation freed in the later stage still takes its
# derivatives from dL/df of every model, the fixed ones included, so those models must then be
# evaluated with their derivatives. Before 1.8.7 they were not, and the analytical gradient of
# the freed parameter was wrong.
#
# Every Hessian check below covers every element of the upper triangle (check_hessian_accuracy).

.fpd_constraints <- function(ms, dat, params) {
  init <- initialize_parameters(ms, dat, verbose = FALSE)
  pm <- factorana:::build_parameter_metadata(ms)
  factorana:::setup_parameter_constraints(ms, params, pm, init$factor_variance_fixed, verbose = FALSE)
}

# One factor: three linear indicators in stage 1, a linear outcome in stage 2
.fpd_one_factor <- function(n = 400, seed = 5) {
  set.seed(seed)
  f <- rnorm(n, 0, 1.2); x <- rnorm(n)
  dat <- data.frame(intercept = 1, x = x,
                    y1 = 0.2 + f + rnorm(n, 0, 0.6),
                    y2 = -0.1 + 0.8 * f + rnorm(n, 0, 0.7),
                    y3 = 0.3 + 0.6 * f + rnorm(n, 0, 0.5),
                    w = 0.5 + 0.4 * x + 0.7 * f + rnorm(n, 0, 0.8))
  fm <- define_factor_model(n_factors = 1)
  ind <- function(nm, norm) define_model_component(nm, dat, nm, fm, covariates = "intercept",
                                                   model_type = "linear", loading_normalization = norm)
  ctrl <- define_estimation_control(n_quad_points = 8, num_cores = 1)
  ms1 <- define_model_system(components = list(ind("y1", 1), ind("y2", NA_real_), ind("y3", NA_real_)), factor = fm)
  stage1 <- estimate_model_rcpp(ms1, dat, control = ctrl, optimizer = "nlminb", parallel = FALSE, verbose = FALSE)
  out <- define_model_component("w", dat, "w", fm, covariates = c("intercept", "x"), model_type = "linear",
                                loading_normalization = NA_real_)
  list(dat = dat, fm = fm, ctrl = ctrl, stage1 = stage1, out = out)
}

test_that("a factor variance freed after a fixed stage: gradient and Hessian match finite differences", {
  skip_on_cran()
  s <- .fpd_one_factor()
  expect_equal(s$stage1$convergence, 0)
  ms2 <- suppressMessages(define_model_system(components = list(s$out), factor = s$fm, previous_stage = s$stage1,
                                              free_params = "factor_var_1"))
  params <- initialize_parameters(ms2, s$dat, verbose = FALSE)$init_params
  params["factor_var_1"] <- 1.1 * params[["factor_var_1"]]
  params["w_loading_1"] <- 0.5; params["w_x"] <- 0.2; params["w_sigma"] <- 0.9
  pc <- .fpd_constraints(ms2, s$dat, params)
  expect_identical(names(params)[pc$free_idx], c("factor_var_1", "w_intercept", "w_x", "w_loading_1", "w_sigma"))

  grad <- check_gradient_accuracy(ms2, s$dat, params, param_fixed = pc$param_fixed, tol = 1e-4, verbose = FALSE, n_quad = 8)
  expect_true(grad$pass, info = sprintf("gradient, largest relative error %.2e", grad$max_error))
  hess <- check_hessian_accuracy(ms2, s$dat, params, param_fixed = pc$param_fixed, tol = 1e-3, verbose = FALSE, n_quad = 8)
  expect_true(hess$pass, info = sprintf("Hessian, largest relative error %.2e", hess$max_error))
})

test_that("the fit with a freed factor variance is the maximum of the likelihood", {
  skip_on_cran()
  s <- .fpd_one_factor()
  expect_equal(s$stage1$convergence, 0)
  ms2 <- suppressMessages(define_model_system(components = list(s$out), factor = s$fm, previous_stage = s$stage1,
                                              free_params = "factor_var_1"))
  fit <- estimate_model_rcpp(ms2, s$dat, control = s$ctrl, optimizer = "nlminb", parallel = FALSE, verbose = FALSE)
  expect_equal(fit$convergence, 0)
  free <- fit$free_idx
  expect_identical(names(fit$estimates)[free], c("factor_var_1", "w_intercept", "w_x", "w_loading_1", "w_sigma"))
  expect_true(all(is.finite(fit$std_errors[free])))
  expect_true(all(fit$std_errors[free] < 10))
  # the earlier stage's other parameters keep their values
  kept <- setdiff(names(s$stage1$estimates), "factor_var_1")
  expect_equal(fit$estimates[kept], s$stage1$estimates[kept], tolerance = 1e-12)

  # Reference: the same likelihood maximized by nlminb without any analytical derivative
  init <- initialize_parameters(ms2, s$dat, verbose = FALSE)$init_params
  pc <- .fpd_constraints(ms2, s$dat, init)
  fm_ptr <- initialize_factor_model_cpp(ms2, as.matrix(s$dat), 8L, init)
  ref <- stats::nlminb(start = unname(init[pc$free_idx]),
                       objective = function(x) -evaluate_loglik_only_cpp(fm_ptr, x),
                       lower = pc$lower_bounds_free, upper = pc$upper_bounds_free)
  expect_equal(ref$convergence, 0)
  expect_lt(abs(fit$loglik - (-ref$objective)), 1e-6)
  expect_lt(max(abs(fit$estimates[free] - ref$par) / fit$std_errors[free]), 0.01)
  # the freed variance moved: the outcome is informative of it
  expect_gt(abs(fit$estimates[["factor_var_1"]] - s$stage1$estimates[["factor_var_1"]]), 1e-4)
})

test_that("variances and correlation of two factors freed after a fixed stage: gradient and Hessian match finite differences", {
  skip_on_cran()
  set.seed(9)
  n <- 400
  f1 <- rnorm(n); f2 <- 0.5 * f1 + sqrt(0.75) * rnorm(n)
  dat <- data.frame(intercept = 1, x = rnorm(n))
  for (j in 1:3) {
    dat[[paste0("a", j)]] <- c(1, 0.8, 0.7)[j] * f1 + rnorm(n, 0, 0.6)
    dat[[paste0("b", j)]] <- c(1, 0.9, 0.6)[j] * f2 + rnorm(n, 0, 0.6)
  }
  dat$w <- 0.3 + 0.4 * dat$x + 0.6 * f1 - 0.5 * f2 + rnorm(n, 0, 0.8)
  fm <- define_factor_model(n_factors = 2, n_types = 1, factor_structure = "correlation")
  ind <- function(nm, norm) define_model_component(nm, dat, nm, fm, covariates = "intercept",
                                                   model_type = "linear", loading_normalization = norm)
  comps <- list(ind("a1", c(1, 0)), ind("a2", c(NA, 0)), ind("a3", c(NA, 0)),
                ind("b1", c(0, 1)), ind("b2", c(0, NA)), ind("b3", c(0, NA)))
  ctrl <- define_estimation_control(n_quad_points = 8, num_cores = 1)
  stage1 <- estimate_model_rcpp(define_model_system(components = comps, factor = fm), dat, control = ctrl,
                                optimizer = "nlminb", parallel = FALSE, verbose = FALSE)
  expect_equal(stage1$convergence, 0)
  out <- define_model_component("w", dat, "w", fm, covariates = c("intercept", "x"), model_type = "linear",
                                loading_normalization = c(NA_real_, NA_real_))
  freed <- c("factor_var_1", "factor_var_2", "factor_corr_1_2")
  ms2 <- suppressMessages(define_model_system(components = list(out), factor = fm, previous_stage = stage1,
                                              free_params = freed))
  params <- initialize_parameters(ms2, dat, verbose = FALSE)$init_params
  params["factor_var_1"] <- 1.1 * params[["factor_var_1"]]
  params["factor_var_2"] <- 0.9 * params[["factor_var_2"]]
  params["factor_corr_1_2"] <- params[["factor_corr_1_2"]] - 0.1
  params["w_loading_1"] <- 0.4; params["w_loading_2"] <- -0.3; params["w_sigma"] <- 0.9
  pc <- .fpd_constraints(ms2, dat, params)
  expect_true(all(freed %in% names(params)[pc$free_idx]))
  expect_equal(length(pc$free_idx), 8)

  grad <- check_gradient_accuracy(ms2, dat, params, param_fixed = pc$param_fixed, tol = 1e-4, verbose = FALSE, n_quad = 8)
  expect_true(grad$pass, info = sprintf("gradient, largest relative error %.2e", grad$max_error))
  hess <- check_hessian_accuracy(ms2, dat, params, param_fixed = pc$param_fixed, tol = 1e-3, verbose = FALSE, n_quad = 8)
  expect_true(hess$pass, info = sprintf("Hessian, largest relative error %.2e", hess$max_error))
})

test_that("a later stage without freed parameters has the same derivatives as before: gradient and Hessian match finite differences", {
  skip_on_cran()
  # The fixed models are evaluated for their likelihood only here, and nothing of theirs is
  # accumulated. The derivatives of the free parameters must be unaffected.
  s <- .fpd_one_factor()
  expect_equal(s$stage1$convergence, 0)
  ms2 <- suppressMessages(define_model_system(components = list(s$out), factor = s$fm, previous_stage = s$stage1))
  params <- initialize_parameters(ms2, s$dat, verbose = FALSE)$init_params
  params["w_loading_1"] <- 0.5; params["w_x"] <- 0.2; params["w_sigma"] <- 0.9
  pc <- .fpd_constraints(ms2, s$dat, params)
  expect_identical(names(params)[pc$free_idx], c("w_intercept", "w_x", "w_loading_1", "w_sigma"))
  grad <- check_gradient_accuracy(ms2, s$dat, params, param_fixed = pc$param_fixed, tol = 1e-4, verbose = FALSE, n_quad = 8)
  expect_true(grad$pass, info = sprintf("gradient, largest relative error %.2e", grad$max_error))
  hess <- check_hessian_accuracy(ms2, s$dat, params, param_fixed = pc$param_fixed, tol = 1e-3, verbose = FALSE, n_quad = 8)
  expect_true(hess$pass, info = sprintf("Hessian, largest relative error %.2e", hess$max_error))
})

test_that("free_params rejects a parameter of an earlier-stage component", {
  skip_on_cran()
  # The C++ model keeps every parameter of an earlier-stage component fixed. A component name
  # in free_params was free in R only, and the fit returned convergence 0 at a wrong value
  # (y2_loading_1 = 0.526 against 0.822 in stage 1 for this model).
  s <- .fpd_one_factor()
  expect_equal(s$stage1$convergence, 0)
  expect_error(define_model_system(components = list(s$out), factor = s$fm, previous_stage = s$stage1,
                                   free_params = "y2_loading_1"),
               "only parameters of the factor distribution.*y2_loading_1")
  expect_error(define_model_system(components = list(s$out), factor = s$fm, previous_stage = s$stage1,
                                   free_params = c("factor_var_1", "y3_sigma", "y1_intercept")),
               "y3_sigma, y1_intercept")
})

test_that("a freed factor variance is free in R and in the C++ model", {
  skip_on_cran()
  s <- .fpd_one_factor()
  expect_equal(s$stage1$convergence, 0)
  ms2 <- suppressMessages(define_model_system(components = list(s$out), factor = s$fm, previous_stage = s$stage1,
                                              free_params = "factor_var_1"))
  params <- initialize_parameters(ms2, s$dat, verbose = FALSE)$init_params
  pc <- .fpd_constraints(ms2, s$dat, params)
  # Each parameter gets its own value, so the free vector of the C++ model identifies its free set
  probe <- setNames(as.numeric(seq_along(params)), names(params))
  fm_ptr <- initialize_factor_model_cpp(ms2, s$dat, 8)
  cpp_free <- as.integer(extract_free_params_cpp(fm_ptr, probe))
  expect_identical(cpp_free, as.integer(pc$free_idx))
  expect_identical(names(params)[cpp_free], c("factor_var_1", "w_intercept", "w_x", "w_loading_1", "w_sigma"))
})
