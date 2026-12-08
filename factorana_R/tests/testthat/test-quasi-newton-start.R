# quasi_newton_start = TRUE: nlminb first runs without the Hessian (its quasi-Newton approximation),
# then with the analytical Hessian from the point the first phase reached.
#
# The tests compare that fit with optimizer = "nlminb" on its own: same optimum, fewer Hessian
# evaluations. They also cover the log, the checkpoints of the first phase, the reuse of a Hessian
# that was already evaluated at a point, and the constraints (fixed earlier stage, fixed coefficient,
# equality constraint, parallel workers).
#
# Design: one factor measured by three linear indicators, with a linear and a probit outcome that
# load on the factor. In the staged version the three indicators are stage 1.

.qn_data <- function(n = 600, seed = 11) {
  set.seed(seed)
  f <- rnorm(n); x <- rnorm(n)
  data.frame(intercept = 1, x = x,
             y1 = 0.2 + 1.0 * f + rnorm(n, 0, 0.6),
             y2 = -0.1 + 0.8 * f + rnorm(n, 0, 0.7),
             y3 = 0.3 + 0.6 * f + rnorm(n, 0, 0.5),
             w = 0.5 + 0.4 * x + 0.7 * f + rnorm(n, 0, 0.8),
             d = as.integer(-0.2 + 0.5 * x + 0.9 * f + rnorm(n) > 0))
}

.qn_indicators <- function(dat, fm) {
  ind <- function(nm, norm) define_model_component(nm, dat, nm, fm, covariates = "intercept",
                                                   model_type = "linear", loading_normalization = norm)
  list(ind("y1", 1), ind("y2", NA_real_), ind("y3", NA_real_))
}

.qn_outcomes <- function(dat, fm) {
  out <- function(nm, type) define_model_component(nm, dat, nm, fm, covariates = c("intercept", "x"),
                                                   model_type = type, loading_normalization = NA_real_)
  list(out("w", "linear"), out("d", "probit"))
}

# All five components in one system (16 free parameters)
.qn_system <- function(dat) {
  fm <- define_factor_model(n_factors = 1)
  define_model_system(components = c(.qn_indicators(dat, fm), .qn_outcomes(dat, fm)), factor = fm)
}

# Run an estimation and keep its log
.qn_run <- function(...) {
  log <- character(0)
  out <- capture.output(
    fit <- withCallingHandlers(estimate_model_rcpp(...),
                               message = function(m) {
                                 log <<- c(log, conditionMessage(m))
                                 invokeRestart("muffleMessage")
                               }))
  list(fit = fit, log = sub("\n$", "", log), out = out)
}

.qn_lines <- function(log, label) {
  lines <- grep(sprintf("^  %s [0-9]+: loglik = ", label), log, value = TRUE)
  data.frame(iteration = as.integer(sub(sprintf("^  %s ([0-9]+):.*$", label), "\\1", lines)),
             loglik = as.numeric(sub("^.*loglik = (-?[0-9.]+),.*$", "\\1", lines)))
}

# Largest gap between two fits, in standard errors of the first
.qn_gap_se <- function(a, b) {
  free <- a$free_idx
  max(abs(a$estimates[free] - b$estimates[free]) / a$std_errors[free])
}

test_that("a quasi-Newton start reaches the optimum of nlminb with fewer Hessian evaluations", {
  skip_on_cran()
  dat <- .qn_data()
  ms <- .qn_system(dat)
  ctrl <- define_estimation_control(n_quad_points = 8, num_cores = 1)
  newton <- estimate_model_rcpp(ms, dat, control = ctrl, optimizer = "nlminb", parallel = FALSE, verbose = FALSE)
  hybrid <- estimate_model_rcpp(ms, dat, control = ctrl, optimizer = "nlminb", parallel = FALSE, verbose = FALSE,
                                quasi_newton_start = TRUE)
  expect_equal(newton$convergence, 0)
  expect_equal(hybrid$convergence, 0)
  expect_true(all(newton$std_errors[newton$free_idx] < 10))

  # the same optimum
  expect_lt(abs(hybrid$loglik - newton$loglik), 1e-6)
  expect_lt(.qn_gap_se(newton, hybrid), 0.01)
  expect_equal(hybrid$std_errors, newton$std_errors, tolerance = 1e-4)

  # the first phase is recorded and evaluates no Hessian
  expect_null(newton$quasi_newton)
  qn <- hybrid$quasi_newton
  expect_named(qn, c("iterations", "evaluations", "convergence", "message", "loglik", "seconds"))
  expect_gt(qn$iterations, 0)
  expect_named(qn$evaluations, c("function", "gradient"))
  expect_lte(qn$loglik, hybrid$loglik + 1e-8)
  expect_gt(qn$loglik, newton$loglik - 1)
  # one Hessian per gradient evaluation of the second phase, none in the first
  expect_equal(hybrid$hessian_evaluations, unname(hybrid$evaluations[["gradient"]]))
  expect_lt(hybrid$hessian_evaluations, newton$hessian_evaluations)
  expect_lt(hybrid$iterations, newton$iterations)
  expect_identical(hybrid$optimizer, "nlminb")

  # print() names the two phases
  shown <- capture.output(print(hybrid))
  expect_true(any(grepl(sprintf("quasi-Newton %d iterations, Newton %d iterations", qn$iterations, hybrid$iterations),
                        shown, fixed = TRUE)))
  expect_false(any(grepl("quasi-Newton", capture.output(print(newton)))))
})

test_that("the log shows the two phases and times the Hessian in the second", {
  skip_on_cran()
  dat <- .qn_data()
  ms <- .qn_system(dat)
  ctrl <- define_estimation_control(n_quad_points = 8, num_cores = 1)
  run <- .qn_run(ms, dat, control = ctrl, optimizer = "nlminb", parallel = FALSE, verbose = TRUE,
                 quasi_newton_start = TRUE)
  fit <- run$fit
  expect_equal(fit$convergence, 0)

  # the benchmark leaves the Hessian to the second phase, which reports the time of its first evaluation
  expect_false(any(grepl("^  Hessian: +[0-9.]+ sec$", run$log)))
  expect_equal(sum(grepl("^  Hessian: +timed at its first evaluation", run$log)), 1)
  expect_equal(sum(grepl("^  Hessian: +[0-9.]+ sec \\(first evaluation\\)$", run$log)), 1)

  # one line per gradient evaluation in each phase, each numbered from 0
  first <- .qn_lines(run$log, "Quasi-Newton iteration")
  second <- .qn_lines(run$log, "Iteration")
  expect_identical(first$iteration, seq_len(nrow(first)) - 1L)
  expect_identical(second$iteration, seq_len(nrow(second)) - 1L)
  expect_equal(nrow(first), unname(fit$quasi_newton$evaluations[["gradient"]]))
  expect_equal(nrow(second), unname(fit$evaluations[["gradient"]]))
  # the log-likelihood rises through both phases, and the second starts where the first ended
  expect_true(all(diff(c(first$loglik, second$loglik)) > -1e-6))
  expect_equal(second$loglik[1], fit$quasi_newton$loglik, tolerance = 1e-6)
  expect_equal(second$loglik[nrow(second)], fit$loglik, tolerance = 1e-6)
  # the phases are announced in order
  marks <- vapply(c("^  Phase 1: quasi-Newton", "^  Phase 1 ended after", "^  Phase 2: Newton"),
                  function(p) grep(p, run$log)[1], integer(1))
  expect_false(anyNA(marks))
  expect_true(all(diff(marks) > 0))

  # no log without verbose
  quiet <- .qn_run(ms, dat, control = ctrl, optimizer = "nlminb", parallel = FALSE, verbose = FALSE,
                   quasi_newton_start = TRUE)
  expect_length(quiet$log, 0)
  expect_length(quiet$out, 0)
  expect_equal(quiet$fit$estimates, fit$estimates)
})

test_that("the first phase saves a checkpoint at each iteration", {
  skip_on_cran()
  dat <- .qn_data()
  ms <- .qn_system(dat)
  ctrl <- define_estimation_control(n_quad_points = 8, num_cores = 1)
  ckpt <- tempfile(fileext = ".csv")
  kept <- tempfile(fileext = ".csv")
  on.exit(unlink(c(ckpt, kept, paste0(ckpt, ".tmp"))), add = TRUE)
  log <- character(0)
  # keep the file as it stands when the first phase ends, before any Hessian is evaluated
  fit <- withCallingHandlers(
    estimate_model_rcpp(ms, dat, control = ctrl, optimizer = "nlminb", parallel = FALSE, verbose = TRUE,
                        checkpoint_file = ckpt, quasi_newton_start = TRUE),
    message = function(m) {
      log <<- c(log, sub("\n$", "", conditionMessage(m)))
      if (grepl("Phase 1 ended after", conditionMessage(m))) file.copy(ckpt, kept, overwrite = TRUE)
      invokeRestart("muffleMessage")
    })
  expect_equal(fit$convergence, 0)
  expect_true(file.exists(kept))
  expect_false(file.exists(paste0(ckpt, ".tmp")))

  # the file of the first phase holds the point that phase reached
  first <- read_checkpoint(kept, ms)
  expect_identical(names(first$params), fit$param_names)
  expect_equal(first$loglik, fit$quasi_newton$loglik, tolerance = 1e-8)
  fm_ptr <- initialize_factor_model_cpp(ms, as.matrix(dat), 8, first$params)
  expect_equal(evaluate_loglik_only_cpp(fm_ptr, first$params[fit$free_idx]), first$loglik, tolerance = 1e-8)
  # one save per iteration of the first phase: its last checkpoint has that number
  header <- readLines(kept, n = 3)
  n_first <- as.integer(sub("^# Checkpoint: ", "", grep("^# Checkpoint: ", header, value = TRUE)))
  expect_equal(n_first, unname(fit$quasi_newton$evaluations[["gradient"]]))
  # the iteration lines are the log of those saves, and the second phase announces its own
  end_first <- grep("Phase 1 ended after", log)
  expect_false(any(grepl("Checkpoint [0-9]+ saved", log[seq_len(end_first)])))
  expect_equal(sum(grepl("Checkpoint [0-9]+ saved", log)), unname(fit$evaluations[["gradient"]]))

  # the final file holds the estimates
  last <- read_checkpoint(ckpt, ms)
  expect_equal(last$loglik, fit$loglik, tolerance = 1e-8)
  expect_equal(unname(last$params), unname(fit$estimates), tolerance = 1e-6)
})

test_that("a cap on the first phase leaves the rest to the Newton phase", {
  skip_on_cran()
  dat <- .qn_data()
  ms <- .qn_system(dat)
  ctrl <- define_estimation_control(n_quad_points = 8, num_cores = 1)
  newton <- estimate_model_rcpp(ms, dat, control = ctrl, optimizer = "nlminb", parallel = FALSE, verbose = FALSE)
  capped <- estimate_model_rcpp(ms, dat, control = ctrl, optimizer = "nlminb", parallel = FALSE, verbose = FALSE,
                                quasi_newton_start = TRUE, quasi_newton_max_iter = 5)
  expect_equal(newton$convergence, 0)
  expect_equal(capped$convergence, 0)
  expect_equal(capped$quasi_newton$iterations, 5)
  expect_equal(capped$quasi_newton$convergence, 1)
  expect_lt(capped$quasi_newton$loglik, capped$loglik - 1e-3)
  expect_gt(capped$iterations, 1)
  expect_lt(abs(capped$loglik - newton$loglik), 1e-6)
  expect_lt(.qn_gap_se(newton, capped), 0.01)
})

test_that("no point has its Hessian evaluated twice", {
  skip_on_cran()
  dat <- .qn_data()
  ms <- .qn_system(dat)
  ctrl <- define_estimation_control(n_quad_points = 8, num_cores = 1)
  quiet <- estimate_model_rcpp(ms, dat, control = ctrl, optimizer = "nlminb", parallel = FALSE, verbose = FALSE)
  expect_equal(quiet$convergence, 0)
  # nlminb evaluates the Hessian with each gradient, and the standard errors add no evaluation
  expect_equal(quiet$hessian_evaluations, unname(quiet$evaluations[["gradient"]]))

  # the standard errors are those of a Hessian evaluated afresh at the estimates
  fm_ptr <- initialize_factor_model_cpp(ms, as.matrix(dat), 8, quiet$estimates)
  packed <- evaluate_likelihood_cpp(fm_ptr, quiet$estimates_free, TRUE, TRUE)$hessian
  n <- length(quiet$estimates_free)
  H <- matrix(0, n, n)
  H[lower.tri(H, diag = TRUE)] <- packed   # the packed upper triangle by rows fills the lower triangle by columns
  H <- H + t(H) - diag(diag(H))
  se_fresh <- sqrt(diag(solve(-H)))
  expect_equal(unname(quiet$std_errors[quiet$free_idx]), se_fresh, tolerance = 1e-8)

  # with the log on, the first iteration takes the Hessian of the benchmark: same count, same fit
  loud <- .qn_run(ms, dat, control = ctrl, optimizer = "nlminb", parallel = FALSE, verbose = TRUE)
  expect_equal(loud$fit$convergence, 0)
  expect_equal(loud$fit$hessian_evaluations, quiet$hessian_evaluations)
  expect_equal(sum(grepl("^  Hessian: +[0-9.]+ sec$", loud$log)), 1)
  expect_true(any(grepl("^Standard errors from the Hessian evaluated at the estimates", loud$log)))
  expect_false(any(grepl("^Computing Hessian for standard errors", loud$log)))
  expect_equal(loud$fit$estimates, quiet$estimates)
  expect_equal(loud$fit$std_errors, quiet$std_errors)
})

test_that("a quasi-Newton start respects fixed parameters, an equality constraint and parallel workers", {
  skip_on_cran()
  dat <- .qn_data()
  ctrl <- define_estimation_control(n_quad_points = 8, num_cores = 1)
  fm <- define_factor_model(n_factors = 1)
  stage1 <- estimate_model_rcpp(define_model_system(components = .qn_indicators(dat, fm), factor = fm), dat,
                                control = ctrl, optimizer = "nlminb", parallel = FALSE, verbose = FALSE,
                                quasi_newton_start = TRUE)
  expect_equal(stage1$convergence, 0)

  # stage 2: the indicators stay at their stage 1 values, the coefficient of x in w is fixed at 0.4,
  # and the two outcome loadings are tied
  outcomes <- .qn_outcomes(dat, stage1$model_system$factor)
  outcomes[[1]] <- fix_coefficient(outcomes[[1]], "x", 0.4)
  ms2 <- define_model_system(components = outcomes, factor = stage1$model_system$factor, previous_stage = stage1,
                             equality_constraints = list(c("w_loading_1", "d_loading_1")))
  newton <- estimate_model_rcpp(ms2, dat, control = ctrl, optimizer = "nlminb", parallel = FALSE, verbose = FALSE)
  hybrid <- estimate_model_rcpp(ms2, dat, control = ctrl, optimizer = "nlminb", parallel = FALSE, verbose = FALSE,
                                quasi_newton_start = TRUE)
  expect_equal(newton$convergence, 0)
  expect_equal(hybrid$convergence, 0)
  expect_true(all(newton$std_errors[newton$free_idx] < 10))
  expect_lt(abs(hybrid$loglik - newton$loglik), 1e-6)
  expect_lt(.qn_gap_se(newton, hybrid), 0.01)
  # the constraints hold exactly in the fit with the quasi-Newton start
  est <- hybrid$estimates
  expect_identical(est[names(stage1$estimates)], stage1$estimates)
  expect_identical(unname(est["w_x"]), 0.4)
  expect_identical(unname(est["w_loading_1"]), unname(est["d_loading_1"]))
  expect_identical(hybrid$free_idx, newton$free_idx)
  expect_gt(hybrid$quasi_newton$iterations, 0)

  # two workers give the fit of one
  par2 <- estimate_model_rcpp(ms2, dat, control = define_estimation_control(n_quad_points = 8, num_cores = 2),
                              optimizer = "nlminb", parallel = TRUE, verbose = FALSE, quasi_newton_start = TRUE)
  expect_equal(par2$convergence, 0)
  expect_lt(abs(par2$loglik - hybrid$loglik), 1e-6)
  expect_lt(.qn_gap_se(hybrid, par2), 0.01)
  expect_equal(par2$hessian_evaluations, unname(par2$evaluations[["gradient"]]))
})

test_that("the arguments of the quasi-Newton start are validated", {
  dat <- .qn_data(n = 200)
  ms <- .qn_system(dat)
  ctrl <- define_estimation_control(n_quad_points = 8, num_cores = 1)
  est <- function(...) estimate_model_rcpp(ms, dat, control = ctrl, parallel = FALSE, verbose = FALSE, ...)
  expect_error(est(optimizer = "optim", quasi_newton_start = TRUE), "requires optimizer = \"nlminb\"")
  expect_error(est(quasi_newton_start = NA), "must be TRUE or FALSE")
  expect_error(est(quasi_newton_start = "yes"), "must be TRUE or FALSE")
  expect_error(est(quasi_newton_max_iter = 10), "only with quasi_newton_start = TRUE")
  expect_error(est(quasi_newton_start = TRUE, quasi_newton_max_iter = 0), "positive whole number")
  expect_error(est(quasi_newton_start = TRUE, quasi_newton_max_iter = 2.5), "positive whole number")
})
