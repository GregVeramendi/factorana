# A fixed parameter holds the value of its definition, whatever the starting values hold.
#
# The C++ model takes the value of a fixed parameter from the vector it is built with, and
# estimate_model_rcpp() builds it from init_params. A start vector with another value at a
# fixed position must therefore not reach the model: the value comes from fix_coefficient(),
# fix_type_intercepts(), fix_factor_param(), the estimates of previous_stage, or the
# normalization of a factor variance (1). The case that matters most is a later stage of a
# bootstrap sample, chained on the sample's own earlier fit and started from the full-sample
# estimates of that stage: it must keep the earlier stage of its own sample.

.fps_data <- function(n = 400, seed = 4) {
  set.seed(seed)
  f <- rnorm(n)
  x <- rnorm(n)
  d <- data.frame(intercept = rep(1, n), x = x)
  d$y1 <- 0.1 + f + rnorm(n, 0, 0.6)
  d$y2 <- -0.2 + 0.8 * f + rnorm(n, 0, 0.6)
  d$y3 <- 0.3 + 1.2 * f + rnorm(n, 0, 0.6)
  d$y4 <- 0.5 + 1.5 * x + 0.9 * f + rnorm(n, 0, 0.7)
  d$y5 <- 0.2 + 0.7 * f + rnorm(n, 0, 0.7)
  d$ym <- rep(1:3, length.out = n)
  d
}

.fps_comp <- function(d, fm, name, ln, cov = "intercept", type = "linear", ...) {
  define_model_component(name = name, data = d, outcome = name, factor = fm, covariates = cov,
                         model_type = type, loading_normalization = ln, ...)
}

.fps_control <- function(cores = 1) define_estimation_control(n_quad_points = 8, num_cores = cores)

# Log-likelihood and gradient at a start vector, from the functions the optimizer uses.
.fps_eval <- function(ms, d, p) {
  estimate_model_rcpp(ms, d, init_params = p, control = .fps_control(), optimizer = "nlminb",
                      parallel = FALSE, verbose = FALSE, evaluate_only = TRUE)
}

# The likelihood at `p`, and at `p` with other values at the fixed positions `other`: the same
# function value and gradient, the fixed parameters outside the free ones, `p` unchanged.
.fps_expect_held <- function(ms, d, p, other, label) {
  s <- p + 0   # a copy in other memory
  s[names(other)] <- other
  before <- s + 0
  a <- .fps_eval(ms, d, p)
  b <- .fps_eval(ms, d, s)
  expect_identical(s, before, label = paste(label, ": the caller's start vector"))
  expect_false(any(names(other) %in% names(b$par_free)), label = paste(label, ": fixed parameters among the free ones"))
  expect_equal(b$loglik, a$loglik, tolerance = 1e-13, label = paste(label, ": log-likelihood"))
  expect_equal(b$gradient, a$gradient, tolerance = 1e-10, label = paste(label, ": gradient"))
  # the free parameters of R are the free parameters of the C++ model
  ptr <- initialize_factor_model_cpp(ms, as.matrix(d), 8L, s)
  free <- which(names(p) %in% names(b$par_free))
  expect_equal(extract_free_params_cpp(ptr, as.numeric(seq_along(p))), as.numeric(free),
               label = paste(label, ": free positions of the C++ model"))
}

test_that("a start value does not change a coefficient fixed by fix_coefficient()", {
  d <- .fps_data()
  fm <- define_factor_model(n_factors = 1)
  m4 <- fix_coefficient(.fps_comp(d, fm, "y4", NA_real_, c("intercept", "x")), "x", 1.5)
  mm <- .fps_comp(d, fm, "ym", NA_real_, c("intercept", "x"), type = "logit", num_choices = 3)
  mm <- fix_coefficient(mm, "x", 0.5, choice = 2)
  mm <- fix_coefficient(mm, "intercept", -0.25, choice = 1)
  ms <- define_model_system(list(.fps_comp(d, fm, "y1", 1), .fps_comp(d, fm, "y2", NA_real_),
                                 .fps_comp(d, fm, "y3", NA_real_), m4, mm), fm)
  p <- initialize_parameters(ms, d, verbose = FALSE)$init_params
  expect_equal(unname(p[c("y4_x", "ym_c2_x", "ym_c1_intercept")]), c(1.5, 0.5, -0.25))
  .fps_expect_held(ms, d, p, c(y4_x = 0.9, ym_c2_x = -1, ym_c1_intercept = 0.6), "fix_coefficient()")

  # the model built directly holds the fixed values too
  s <- p + 0
  s[c("y4_x", "ym_c2_x", "ym_c1_intercept")] <- c(0.9, -1, 0.6)
  ll <- function(v) {
    ptr <- initialize_factor_model_cpp(ms, as.matrix(d), 8L, v)
    evaluate_loglik_only_cpp(ptr, extract_free_params_cpp(ptr, v))
  }
  expect_equal(ll(s), ll(p), tolerance = 1e-13)
  expect_equal(unname(s[c("y4_x", "ym_c2_x", "ym_c1_intercept")]), c(0.9, -1, 0.6))
})

test_that("a start value does not change a type intercept fixed by fix_type_intercepts()", {
  d <- .fps_data()
  fm <- define_factor_model(n_factors = 1, n_types = 3)
  m5 <- fix_type_intercepts(.fps_comp(d, fm, "y5", NA_real_, use_types = TRUE), types = 3)
  mm <- .fps_comp(d, fm, "ym", NA_real_, c("intercept", "x"), type = "logit", num_choices = 3, use_types = TRUE)
  mm <- fix_type_intercepts(mm, types = 2, choice = 2)
  ms <- define_model_system(list(.fps_comp(d, fm, "y1", 1), .fps_comp(d, fm, "y2", NA_real_),
                                 .fps_comp(d, fm, "y3", NA_real_),
                                 .fps_comp(d, fm, "y4", NA_real_, c("intercept", "x"), use_types = TRUE),
                                 m5, mm), fm)
  p <- initialize_parameters(ms, d, verbose = FALSE)$init_params
  # a point at which the types differ, so that a displaced intercept would change the likelihood
  p[c("typeprob_2_intercept", "typeprob_3_intercept", "y4_type_2_intercept", "y4_type_3_intercept",
      "y5_type_2_intercept", "ym_c1_type_2_intercept", "ym_c2_type_3_intercept")] <-
    c(0.2, -0.3, 0.7, -0.5, 0.4, 0.3, -0.4)
  fixed <- c("y5_type_3_intercept", "ym_c2_type_2_intercept")
  expect_equal(unname(p[fixed]), c(0, 0))
  .fps_expect_held(ms, d, p, c(y5_type_3_intercept = 0.8, ym_c2_type_2_intercept = -0.9), "fix_type_intercepts()")

  s <- p + 0
  s[fixed] <- c(0.8, -0.9)
  ll <- function(v) {
    ptr <- initialize_factor_model_cpp(ms, as.matrix(d), 8L, v)
    evaluate_loglik_only_cpp(ptr, extract_free_params_cpp(ptr, v))
  }
  expect_equal(ll(s), ll(p), tolerance = 1e-13)
})

test_that("a start value does not change a parameter of the factor distribution that is fixed", {
  d <- .fps_data()
  # fix_factor_param()
  fm <- fix_factor_param(define_factor_model(n_factors = 1, n_types = 2), c(type_2_loading_1 = 0.25))
  ms <- define_model_system(list(.fps_comp(d, fm, "y1", 1), .fps_comp(d, fm, "y2", NA_real_),
                                 .fps_comp(d, fm, "y3", NA_real_),
                                 .fps_comp(d, fm, "y4", NA_real_, c("intercept", "x"), use_types = TRUE)), fm)
  p <- initialize_parameters(ms, d, verbose = FALSE)$init_params
  p[c("typeprob_2_intercept", "y4_type_2_intercept")] <- c(0.2, 0.7)
  expect_equal(p[["type_2_loading_1"]], 0.25)
  .fps_expect_held(ms, d, p, c(type_2_loading_1 = 0.9), "fix_factor_param()")

  # a factor variance that no loading identifies is the normalization of the factor: 1
  fm <- define_factor_model(n_factors = 1)
  ms <- define_model_system(list(.fps_comp(d, fm, "y1", NA_real_), .fps_comp(d, fm, "y2", NA_real_),
                                 .fps_comp(d, fm, "y3", NA_real_)), fm)
  p <- initialize_parameters(ms, d, verbose = FALSE)$init_params
  expect_equal(p[["factor_var_1"]], 1)
  .fps_expect_held(ms, d, p, c(factor_var_1 = 2), "factor variance without a loading fixed at 1")
  # fix_factor_param() sets another normalization, and a start value does not change that one either
  fm2 <- fix_factor_param(define_factor_model(n_factors = 1), c(factor_var_1 = 0.5))
  ms2 <- define_model_system(list(.fps_comp(d, fm2, "y1", NA_real_), .fps_comp(d, fm2, "y2", NA_real_),
                                  .fps_comp(d, fm2, "y3", NA_real_)), fm2)
  p2 <- initialize_parameters(ms2, d, verbose = FALSE)$init_params
  expect_equal(p2[["factor_var_1"]], 0.5)
  .fps_expect_held(ms2, d, p2, c(factor_var_1 = 2), "factor variance fixed by fix_factor_param()")
  expect_false(isTRUE(all.equal(.fps_eval(ms2, d, p2)$loglik, .fps_eval(ms, d, p)$loglik)))

  # a parameter tied by an equality constraint follows its primary
  fm <- define_factor_model(n_factors = 1)
  ms <- define_model_system(list(.fps_comp(d, fm, "y1", 1), .fps_comp(d, fm, "y2", NA_real_),
                                 .fps_comp(d, fm, "y3", NA_real_)), fm,
                            equality_constraints = list(c("y2_sigma", "y3_sigma")))
  p <- initialize_parameters(ms, d, verbose = FALSE)$init_params
  p["y3_sigma"] <- p["y2_sigma"]
  .fps_expect_held(ms, d, p, c(y3_sigma = 1.4), "equality constraint")
})

test_that("a start value does not change a parameter held fixed through previous_stage", {
  d <- .fps_data()
  fm <- define_factor_model(n_factors = 1)
  ms1 <- define_model_system(list(.fps_comp(d, fm, "y1", 1), .fps_comp(d, fm, "y2", NA_real_),
                                  .fps_comp(d, fm, "y3", NA_real_)), fm)
  fit1 <- estimate_model_rcpp(ms1, d, control = .fps_control(), optimizer = "nlminb",
                              parallel = FALSE, verbose = FALSE)
  expect_equal(fit1$convergence, 0)
  ms2 <- define_model_system(list(.fps_comp(d, fm, "y4", NA_real_, c("intercept", "x"))), fm,
                             previous_stage = fit1)
  p <- initialize_parameters(ms2, d, verbose = FALSE)$init_params
  stage1 <- names(fit1$estimates)
  expect_equal(p[stage1], fit1$estimates)
  # every parameter of the earlier stage, one at a time and all together: an intercept, a
  # loading, a sigma (which has a lower bound of its own) and the factor variance
  for (nm in stage1) {
    .fps_expect_held(ms2, d, p, setNames(unname(p[nm]) + 0.3, nm), paste("previous_stage,", nm))
  }
  .fps_expect_held(ms2, d, p, p[stage1] + 0.3, "previous_stage, all parameters of the earlier stage")

  # the estimation: the fit started from other values at the fixed positions is the fit
  # started from the package's own values, and it reports the values of the earlier stage
  s <- p + 0
  s[stage1] <- s[stage1] + 0.3
  run <- function(start) {
    estimate_model_rcpp(ms2, d, init_params = start, control = .fps_control(), optimizer = "nlminb",
                        parallel = FALSE, verbose = FALSE)
  }
  r0 <- run(p)
  r1 <- run(s)
  expect_equal(r0$convergence, 0)
  expect_equal(r1$convergence, 0)
  expect_equal(r1$estimates[stage1], fit1$estimates, tolerance = 1e-14)
  expect_equal(r1$loglik, r0$loglik, tolerance = 1e-10)
  expect_lt(max(abs(r1$estimates - r0$estimates)), 1e-5)
  expect_lt(max(abs(r1$std_errors - r0$std_errors)), 1e-5)

  # with verbose = TRUE the replaced starting values are named
  msg <- testthat::capture_messages(
    estimate_model_rcpp(ms2, d, init_params = s, control = .fps_control(), optimizer = "nlminb",
                        parallel = FALSE, verbose = TRUE, evaluate_only = TRUE))
  expect_true(any(grepl(sprintf("^%d fixed parameter\\(s\\) take the value of their definition", length(stage1)), msg)))
  # and nothing is said when the starting values hold the fixed values
  msg0 <- testthat::capture_messages(
    estimate_model_rcpp(ms2, d, init_params = p, control = .fps_control(), optimizer = "nlminb",
                        parallel = FALSE, verbose = TRUE, evaluate_only = TRUE))
  expect_false(any(grepl("take the value of their definition", msg0)))
})

test_that("a loading fixed at a nonzero value other than 1 leaves the factor variance free", {
  # The scale of the factor is set by the loading, so the model is the one with the loading at
  # 1 in other units: a loading of 0.5 means a factor twice as large, a variance four times as
  # large and free loadings half as large. R and the C++ model must agree on the free parameters.
  d <- .fps_data()
  fm <- define_factor_model(n_factors = 1)
  system_with <- function(loading) {
    define_model_system(list(.fps_comp(d, fm, "y1", loading), .fps_comp(d, fm, "y2", NA_real_),
                             .fps_comp(d, fm, "y3", NA_real_)), fm)
  }
  ms_half <- system_with(0.5)
  ini <- initialize_parameters(ms_half, d, verbose = FALSE)
  expect_false(ini$param_fixed[match("factor_var_1", names(ini$init_params))])
  ptr <- initialize_factor_model_cpp(ms_half, as.matrix(d), 8L, ini$init_params)
  expect_equal(extract_free_params_cpp(ptr, as.numeric(seq_along(ini$init_params))),
               as.numeric(which(!ini$param_fixed)))

  fit <- function(ms) {
    estimate_model_rcpp(ms, d, control = .fps_control(), optimizer = "nlminb", parallel = FALSE, verbose = FALSE)
  }
  half <- fit(ms_half)
  one <- fit(system_with(1))
  expect_equal(half$convergence, 0)
  expect_equal(one$convergence, 0)
  expect_equal(half$loglik, one$loglik, tolerance = 1e-8)
  expect_equal(half$estimates[["factor_var_1"]], 4 * one$estimates[["factor_var_1"]], tolerance = 1e-4)
  expect_equal(half$estimates[["y2_loading_1"]], 0.5 * one$estimates[["y2_loading_1"]], tolerance = 1e-4)
  expect_equal(half$estimates[["y3_sigma"]], one$estimates[["y3_sigma"]], tolerance = 1e-4)
  expect_gt(half$std_errors[["factor_var_1"]], 0)
})

test_that("an estimation holds a fixed coefficient at its value from any start, with one core and with two", {
  skip_on_cran()
  d <- .fps_data()
  fm <- define_factor_model(n_factors = 1)
  m4 <- fix_coefficient(.fps_comp(d, fm, "y4", NA_real_, c("intercept", "x")), "x", 1.5)
  ms <- define_model_system(list(.fps_comp(d, fm, "y1", 1), .fps_comp(d, fm, "y2", NA_real_),
                                 .fps_comp(d, fm, "y3", NA_real_), m4), fm)
  p <- initialize_parameters(ms, d, verbose = FALSE)$init_params
  s <- p + 0
  s["y4_x"] <- 0.9
  before <- s + 0
  run <- function(start, cores) {
    estimate_model_rcpp(ms, d, init_params = start, control = .fps_control(cores), optimizer = "nlminb",
                        parallel = cores > 1, verbose = FALSE)
  }
  ref <- run(p, 1)
  expect_equal(ref$convergence, 0)
  for (cores in 1:2) {
    fit <- run(s, cores)
    expect_equal(fit$convergence, 0)
    expect_equal(fit$estimates[["y4_x"]], 1.5)
    expect_equal(fit$std_errors[["y4_x"]], 0)
    expect_equal(fit$loglik, ref$loglik, tolerance = 1e-10)
    expect_lt(max(abs(fit$estimates - ref$estimates)), 1e-5)
  }
  expect_identical(s, before)
})

test_that("a later stage of a bootstrap sample keeps the earlier stage of its own sample", {
  skip_on_cran()
  d <- .fps_data(n = 500)
  fm <- define_factor_model(n_factors = 1)
  ms1 <- define_model_system(list(.fps_comp(d, fm, "y1", 1), .fps_comp(d, fm, "y2", NA_real_),
                                  .fps_comp(d, fm, "y3", NA_real_)), fm)
  stage2 <- function(prev) {
    define_model_system(list(.fps_comp(d, fm, "y4", NA_real_, c("intercept", "x"))), fm, previous_stage = prev)
  }
  ctrl <- .fps_control()
  full1 <- estimate_model_rcpp(ms1, d, control = ctrl, optimizer = "nlminb", parallel = FALSE, verbose = FALSE)
  full2 <- estimate_model_rcpp(stage2(full1), d, control = ctrl, optimizer = "nlminb", parallel = FALSE,
                               verbose = FALSE)
  expect_equal(full1$convergence, 0)
  expect_equal(full2$convergence, 0)

  dir <- tempfile("fps_boot_")
  on.exit(unlink(dir, recursive = TRUE), add = TRUE)
  generate_bootstrap_samples(d, R = 3, dir = dir, seed = 1)
  samples <- file.path(dir, "bootstrap_samples.rds")
  stage1 <- names(full1$estimates)
  for (b in 1:3) {
    bootstrap_fit_sample(ms1, d, samples, sample_id = b, stage_dir = file.path(dir, "stage_1"), control = ctrl,
                         optimizer = "nlminb", parallel = FALSE, verbose = FALSE, init_params = full1$estimates)
    fit1_b <- readRDS(file.path(dir, "stage_1", sprintf("sample_%d.rds", b)))
    expect_equal(fit1_b$convergence, 0)
    # the sample's own earlier stage is another point than the full-sample one
    expect_gt(max(abs(fit1_b$estimates - full1$estimates)), 1e-3)

    fit2 <- list()
    for (start in c("package", "full_sample")) {
      args <- list(stage2(fit1_b), d, samples, sample_id = b, stage_dir = file.path(dir, paste0("stage_2_", start)),
                   control = ctrl, optimizer = "nlminb", parallel = FALSE, verbose = FALSE)
      if (start == "full_sample") args$init_params <- full2$estimates
      do.call(bootstrap_fit_sample, args)
      fit2[[start]] <- readRDS(file.path(args$stage_dir, sprintf("sample_%d.rds", b)))
      expect_equal(fit2[[start]]$convergence, 0)
    }
    # started from the full-sample estimates of the stage, the fit holds the earlier stage of
    # its own sample and is the fit started from the package's own values
    expect_equal(fit2$full_sample$estimates[stage1], fit1_b$estimates, tolerance = 1e-14)
    expect_equal(fit2$full_sample$loglik, fit2$package$loglik, tolerance = 1e-10)
    expect_lt(max(abs(fit2$full_sample$estimates - fit2$package$estimates)), 1e-5)
  }
})
