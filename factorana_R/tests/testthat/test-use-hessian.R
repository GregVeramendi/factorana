# use_hessian: when nlminb evaluates the analytical Hessian.
#   "always"              at every iteration (the default)
#   "after_quasi_newton"  after a quasi-Newton phase (quasi_newton_start = TRUE is the same)
#   "never"               the quasi-Newton run is the whole estimation: no Hessian, no standard errors
#
# test-quasi-newton-start.R covers the second option. The tests here cover the third against the
# first, the equivalence of the two spellings of the second, and the argument checks.
#
# Design: one factor measured by three linear indicators, with a linear and a probit outcome that
# load on the factor. In the staged version the three indicators are stage 1.

.uh_data <- function(n = 600, seed = 11) {
  set.seed(seed)
  f <- rnorm(n); x <- rnorm(n)
  data.frame(intercept = 1, x = x,
             y1 = 0.2 + 1.0 * f + rnorm(n, 0, 0.6),
             y2 = -0.1 + 0.8 * f + rnorm(n, 0, 0.7),
             y3 = 0.3 + 0.6 * f + rnorm(n, 0, 0.5),
             w = 0.5 + 0.4 * x + 0.7 * f + rnorm(n, 0, 0.8),
             d = as.integer(-0.2 + 0.5 * x + 0.9 * f + rnorm(n) > 0))
}

.uh_indicators <- function(dat, fm) {
  ind <- function(nm, norm) define_model_component(nm, dat, nm, fm, covariates = "intercept",
                                                   model_type = "linear", loading_normalization = norm)
  list(ind("y1", 1), ind("y2", NA_real_), ind("y3", NA_real_))
}

.uh_outcomes <- function(dat, fm) {
  out <- function(nm, type) define_model_component(nm, dat, nm, fm, covariates = c("intercept", "x"),
                                                   model_type = type, loading_normalization = NA_real_)
  list(out("w", "linear"), out("d", "probit"))
}

.uh_system <- function(dat) {
  fm <- define_factor_model(n_factors = 1)
  define_model_system(components = c(.uh_indicators(dat, fm), .uh_outcomes(dat, fm)), factor = fm)
}

.uh_run <- function(...) {
  log <- character(0)
  out <- capture.output(
    fit <- withCallingHandlers(estimate_model_rcpp(...),
                               message = function(m) {
                                 log <<- c(log, conditionMessage(m))
                                 invokeRestart("muffleMessage")
                               }))
  list(fit = fit, log = sub("\n$", "", log), out = out)
}

# Largest gap between a fit and the Newton fit, in standard errors of the Newton fit
.uh_gap_se <- function(newton, other) {
  free <- newton$free_idx
  max(abs(newton$estimates[free] - other$estimates[free]) / newton$std_errors[free])
}

test_that("use_hessian = 'never' reaches the optimum of nlminb without a Hessian", {
  skip_on_cran()
  dat <- .uh_data()
  ms <- .uh_system(dat)
  ctrl <- define_estimation_control(n_quad_points = 8, num_cores = 1)
  newton <- estimate_model_rcpp(ms, dat, control = ctrl, optimizer = "nlminb", parallel = FALSE, verbose = FALSE)
  never <- estimate_model_rcpp(ms, dat, control = ctrl, optimizer = "nlminb", parallel = FALSE, verbose = FALSE,
                               use_hessian = "never")
  expect_equal(newton$convergence, 0)
  expect_equal(never$convergence, 0)
  expect_true(all(newton$std_errors[newton$free_idx] < 10))
  expect_identical(newton$use_hessian, "always")
  expect_identical(never$use_hessian, "never")

  # same optimum
  expect_lt(abs(never$loglik - newton$loglik), 1e-4)
  expect_lt(.uh_gap_se(newton, never), 0.01)

  # no Hessian, so no standard errors and no covariance matrix
  expect_equal(never$hessian_evaluations, 0)
  expect_gt(newton$hessian_evaluations, 0)
  expect_true(all(is.na(never$std_errors[never$free_idx])))
  expect_null(never$cov_free)
  expect_identical(never$free_idx, newton$free_idx)
  expect_identical(names(never$estimates), names(newton$estimates))

  # the reported run is the quasi-Newton run
  expect_identical(never$iterations, never$quasi_newton$iterations)
  expect_identical(never$evaluations, never$quasi_newton$evaluations)
  expect_equal(never$quasi_newton$convergence, 0)
  expect_equal(never$quasi_newton$loglik, never$loglik, tolerance = 1e-12)

  # print, summary and the parameter table work without standard errors
  expect_output(print(never), "never evaluated")
  expect_output(print(summary(never)), "none \\(use_hessian = \"never\"")
  expect_true(all(is.na(never$param_table$std_error[never$free_idx])))
  expect_error(vcov_factorana(never, dat), "use_hessian = \"never\"")
})

test_that("the log of use_hessian = 'never' has the quasi-Newton iterations and no Hessian", {
  skip_on_cran()
  dat <- .uh_data()
  ms <- .uh_system(dat)
  ctrl <- define_estimation_control(n_quad_points = 8, num_cores = 1)
  run <- .uh_run(ms, dat, control = ctrl, optimizer = "nlminb", parallel = FALSE, verbose = TRUE,
                 use_hessian = "never")
  fit <- run$fit
  expect_equal(fit$convergence, 0)
  expect_equal(fit$hessian_evaluations, 0)

  expect_equal(sum(grepl("^  Hessian: +not evaluated", run$log)), 1)
  expect_false(any(grepl("^  Hessian: +[0-9.]+ sec", run$log)))
  expect_false(any(grepl("Computing Hessian for standard errors", run$log)))
  expect_false(any(grepl("Phase [12]", run$log)))
  expect_equal(sum(grepl("^  Quasi-Newton only:", run$log)), 1)
  expect_equal(sum(grepl("^  Quasi-Newton run ended after", run$log)), 1)
  expect_equal(sum(grepl("^No standard errors:", run$log)), 1)

  # one line per gradient evaluation, numbered from 0, and no Newton iteration line
  lines <- grep("^  Quasi-Newton iteration [0-9]+: loglik = ", run$log, value = TRUE)
  it <- as.integer(sub("^  Quasi-Newton iteration ([0-9]+):.*$", "\\1", lines))
  expect_identical(it, seq_along(it) - 1L)
  expect_equal(length(it), unname(fit$evaluations[["gradient"]]))
  expect_false(any(grepl("^  Iteration [0-9]+:", run$log)))

  quiet <- .uh_run(ms, dat, control = ctrl, optimizer = "nlminb", parallel = FALSE, verbose = FALSE,
                   use_hessian = "never")
  expect_length(quiet$log, 0)
  expect_length(quiet$out, 0)
  expect_equal(quiet$fit$estimates, fit$estimates)
})

test_that("use_hessian = 'after_quasi_newton' is quasi_newton_start = TRUE", {
  skip_on_cran()
  dat <- .uh_data()
  ms <- .uh_system(dat)
  ctrl <- define_estimation_control(n_quad_points = 8, num_cores = 1)
  est <- function(...) estimate_model_rcpp(ms, dat, control = ctrl, optimizer = "nlminb", parallel = FALSE,
                                           verbose = FALSE, ...)
  a <- est(use_hessian = "after_quasi_newton")
  b <- est(quasi_newton_start = TRUE)
  both <- est(use_hessian = "after_quasi_newton", quasi_newton_start = TRUE)
  expect_equal(a$convergence, 0)
  expect_equal(b$convergence, 0)
  expect_equal(both$convergence, 0)
  expect_identical(a$estimates, b$estimates)
  expect_identical(a$std_errors, b$std_errors)
  expect_identical(a$estimates, both$estimates)
  expect_identical(a$use_hessian, "after_quasi_newton")
  expect_identical(b$use_hessian, "after_quasi_newton")
  expect_identical(a$hessian_evaluations, b$hessian_evaluations)
  expect_identical(a$quasi_newton$iterations, b$quasi_newton$iterations)
  expect_true(all(is.finite(a$std_errors[a$free_idx])))
})

test_that("use_hessian = 'never' respects fixed parameters, an equality constraint and parallel workers", {
  skip_on_cran()
  dat <- .uh_data()
  fm <- define_factor_model(n_factors = 1)
  ctrl <- define_estimation_control(n_quad_points = 8, num_cores = 1)
  stage1 <- estimate_model_rcpp(define_model_system(components = .uh_indicators(dat, fm), factor = fm), dat,
                                control = ctrl, optimizer = "nlminb", parallel = FALSE, verbose = FALSE)
  expect_equal(stage1$convergence, 0)

  outcomes <- .uh_outcomes(dat, fm)
  outcomes[[2]] <- fix_coefficient(outcomes[[2]], "x", 0.5)
  ms2 <- define_model_system(components = outcomes, factor = fm, previous_stage = stage1,
                             equality_constraints = list(c("w_loading_1", "d_loading_1")))
  ctrl2 <- define_estimation_control(n_quad_points = 8, num_cores = 2)
  newton <- estimate_model_rcpp(ms2, dat, control = ctrl2, optimizer = "nlminb", parallel = TRUE, verbose = FALSE)
  never <- estimate_model_rcpp(ms2, dat, control = ctrl2, optimizer = "nlminb", parallel = TRUE, verbose = FALSE,
                               use_hessian = "never")
  expect_equal(newton$convergence, 0)
  expect_equal(never$convergence, 0)
  expect_true(all(newton$std_errors[newton$free_idx] < 10))
  expect_equal(never$hessian_evaluations, 0)
  expect_lt(abs(never$loglik - newton$loglik), 1e-4)
  expect_lt(.uh_gap_se(newton, never), 0.01)

  # constraints hold in the quasi-Newton fit
  expect_identical(never$free_idx, newton$free_idx)
  s1 <- names(stage1$estimates)
  expect_equal(never$estimates[s1], stage1$estimates[s1], tolerance = 1e-12)
  expect_equal(unname(never$estimates["d_x"]), 0.5)
  expect_equal(unname(never$estimates["w_loading_1"]), unname(never$estimates["d_loading_1"]))

  # standard errors: NA for the free parameters, those of the earlier stage for its parameters
  expect_true(all(is.na(never$std_errors[never$free_idx])))
  expect_equal(never$std_errors[s1], newton$std_errors[s1])
  expect_equal(unname(never$std_errors["d_x"]), 0)
})

test_that("use_hessian = 'never' saves checkpoints and serves a bootstrap", {
  skip_on_cran()
  dat <- .uh_data(n = 400)
  ms <- .uh_system(dat)
  ctrl <- define_estimation_control(n_quad_points = 8, num_cores = 1)
  ck <- tempfile(fileext = ".txt"); on.exit(unlink(ck), add = TRUE)
  fit <- estimate_model_rcpp(ms, dat, control = ctrl, optimizer = "nlminb", parallel = FALSE, verbose = FALSE,
                             use_hessian = "never", checkpoint_file = ck)
  expect_equal(fit$convergence, 0)
  expect_true(file.exists(ck))
  saved <- read_checkpoint(ck, ms)
  expect_identical(names(saved$params), names(fit$estimates))
  expect_equal(unname(saved$params), unname(fit$estimates), tolerance = 1e-8)
  expect_equal(saved$loglik, fit$loglik, tolerance = 1e-8)

  # bootstrap replicates need point estimates only
  bdir <- file.path(tempdir(), paste0("uh_boot_", Sys.getpid(), "_", as.integer(Sys.time()) %% 100000))
  on.exit(unlink(bdir, recursive = TRUE), add = TRUE)
  samples <- generate_bootstrap_samples(dat, R = 3, seed = 2)
  for (b in 1:3) {
    f <- readRDS(bootstrap_fit_sample(ms, dat, samples, b, bdir, control = ctrl, optimizer = "nlminb",
                                      parallel = FALSE, verbose = FALSE, use_hessian = "never",
                                      init_params = fit$estimates))
    expect_equal(f$convergence, 0)
    expect_equal(f$hessian_evaluations, 0)
  }
  boot <- collect_bootstrap(bdir)
  expect_equal(boot$n_used, 3)
  expect_true(all(is.finite(boot$boot_se[names(fit$estimates)[fit$free_idx]])))
})

test_that("the arguments of use_hessian are validated", {
  dat <- .uh_data(n = 200)
  ms <- .uh_system(dat)
  ctrl <- define_estimation_control(n_quad_points = 8, num_cores = 1)
  est <- function(...) estimate_model_rcpp(ms, dat, control = ctrl, parallel = FALSE, verbose = FALSE, ...)
  expect_error(est(use_hessian = "sometimes"), "should be one of")
  expect_error(est(optimizer = "optim", use_hessian = "never"), "requires optimizer = \"nlminb\"")
  expect_error(est(optimizer = "optim", use_hessian = "after_quasi_newton"), "requires optimizer = \"nlminb\"")
  expect_error(est(use_hessian = "never", quasi_newton_start = TRUE), "the call gives use_hessian = \"never\"")
  expect_error(est(use_hessian = "always", quasi_newton_start = TRUE), "the call gives use_hessian = \"always\"")
  expect_error(est(use_hessian = "always", quasi_newton_max_iter = 10), "quasi_newton_max_iter")
  expect_error(est(use_hessian = "never", quasi_newton_max_iter = 0), "positive whole number")
})

test_that("a cap on the quasi-Newton run of use_hessian = 'never' is reported as no convergence", {
  skip_on_cran()
  dat <- .uh_data()
  ms <- .uh_system(dat)
  ctrl <- define_estimation_control(n_quad_points = 8, num_cores = 1)
  capped <- estimate_model_rcpp(ms, dat, control = ctrl, optimizer = "nlminb", parallel = FALSE, verbose = FALSE,
                                use_hessian = "never", quasi_newton_max_iter = 3)
  # three iterations do not reach the optimum, and no Hessian is evaluated to restart the run
  expect_equal(capped$iterations, 3)
  expect_equal(capped$convergence, 1)
  expect_equal(capped$hessian_evaluations, 0)
  expect_equal(capped$n_restarts, 0)
})
