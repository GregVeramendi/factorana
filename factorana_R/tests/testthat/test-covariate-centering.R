# Centering of the factor-mean covariates (factor_covariates) and of the SE covariates
# (se_covariates). A covariate x enters the factor distribution as x - c, and c is one value per
# covariate for the whole fit: its mean over the rows of the estimation data. A parallel worker
# holds a block of rows, so it receives c and does not compute it. The fit keeps the values in
# `covariate_centers`, and the standard errors, the factor scores, a later stage, the bootstrap
# and the simulation of the fit read them there.

# One factor with a continuous covariate x (mean 1) and a 0/1 covariate d in its mean, four
# linear measures and a fifth outcome for a later stage. The rows are sorted by d and then by x,
# so that the mean of x differs across blocks of rows and d is constant within each half.
.cc_setup <- function(n = 400, seed = 31) {
  set.seed(seed)
  x <- rnorm(n, 1, 1)
  d <- rep(c(0, 1), each = n / 2)
  ord <- order(d, x)
  x <- x[ord]
  d <- d[ord]
  f <- 0.6 * (x - mean(x)) - 0.5 * (d - mean(d)) + rnorm(n, 0, 0.8)
  dat <- data.frame(id = seq_len(n), intercept = 1, x = x, d = d,
                    y1 = 0.5 + 1.0 * f + rnorm(n, 0, 0.6),
                    y2 = -0.3 + 0.8 * f + rnorm(n, 0, 0.7),
                    y3 = 1.0 + 1.2 * f + rnorm(n, 0, 0.5),
                    y4 = 0.2 + 0.7 * f + rnorm(n, 0, 0.8),
                    y5 = 0.4 + 0.9 * f + rnorm(n, 0, 0.6))
  fm <- define_factor_model(n_factors = 1, factor_covariates = c("x", "d"))
  comp <- function(j, data = dat) define_model_component(
    name = paste0("y", j), data = data, outcome = paste0("y", j), factor = fm,
    covariates = "intercept", model_type = "linear",
    loading_normalization = if (j == 1) 1 else NA_real_)
  build <- function(data = dat) {
    define_model_system(components = lapply(1:4, comp, data = data), factor = fm)
  }
  truth <- c(factor_var_1 = 0.64, factor_mean_1_x = 0.6, factor_mean_1_d = -0.5,
             y1_intercept = 0.5, y1_sigma = 0.6,
             y2_intercept = -0.3, y2_loading_1 = 0.8, y2_sigma = 0.7,
             y3_intercept = 1.0, y3_loading_1 = 1.2, y3_sigma = 0.5,
             y4_intercept = 0.2, y4_loading_1 = 0.7, y4_sigma = 0.8)
  list(dat = dat, fm = fm, comp = comp, build = build, truth = truth,
       centers = c(x = mean(x), d = mean(d)))
}

# Log-likelihood, gradient and packed Hessian of a model on the rows `idx`, at the full
# parameter vector `p`.
.cc_eval <- function(ms, dm, idx, p, n_quad, centers = NULL) {
  ptr <- initialize_factor_model_cpp(ms, dm[idx, , drop = FALSE], n_quad,
                                     covariate_centers = centers)
  r <- evaluate_likelihood_cpp(ptr, extract_free_params_cpp(ptr, p),
                               compute_gradient = TRUE, compute_hessian = TRUE)
  list(loglik = r$logLikelihood, gradient = r$gradient, hessian = r$hessian)
}

test_that("blocks of rows with the centering values of the sample add up to the sample", {
  s <- .cc_setup()
  ms <- s$build()
  dm <- as.matrix(s$dat)
  n <- nrow(dm)
  n_quad <- 8L
  p <- s$truth[names(initialize_parameters(ms, s$dat, verbose = FALSE)$init_params)]
  expect_false(anyNA(p))
  blocks <- list(1:(n / 2), (n / 2 + 1):n)

  all_rows <- .cc_eval(ms, dm, seq_len(n), p, n_quad)
  parts <- lapply(blocks, function(idx) .cc_eval(ms, dm, idx, p, n_quad, centers = s$centers))
  expect_equal(parts[[1]]$loglik + parts[[2]]$loglik, all_rows$loglik, tolerance = 1e-12)
  expect_equal(parts[[1]]$gradient + parts[[2]]$gradient, all_rows$gradient, tolerance = 1e-9)
  # every element of the upper triangle of the Hessian
  expect_equal(length(all_rows$hessian), length(p) * (length(p) + 1) / 2)
  expect_equal(parts[[1]]$hessian + parts[[2]]$hessian, all_rows$hessian, tolerance = 1e-9)

  # the model on all rows computes the same values itself
  given <- .cc_eval(ms, dm, seq_len(n), p, n_quad, centers = s$centers)
  expect_equal(given$loglik, all_rows$loglik, tolerance = 1e-12)

  # A block cannot compute them from its own rows. Here d is constant within a block. With x
  # alone and the rows sorted by x, the mean of a block is not the mean of the sample.
  expect_error(initialize_factor_model_cpp(ms, dm[blocks[[1]], , drop = FALSE], n_quad),
               "near-zero variance")
  fm_x <- define_factor_model(n_factors = 1, factor_covariates = "x")
  ms_x <- define_model_system(
    components = lapply(1:4, function(j) define_model_component(
      name = paste0("y", j), data = s$dat, outcome = paste0("y", j), factor = fm_x,
      covariates = "intercept", model_type = "linear",
      loading_normalization = if (j == 1) 1 else NA_real_)),
    factor = fm_x)
  p_x <- p[names(initialize_parameters(ms_x, s$dat, verbose = FALSE)$init_params)]
  dm_x <- dm[order(dm[, "x"]), ]
  expect_gt(abs(mean(dm_x[blocks[[1]], "x"]) - mean(dm_x[, "x"])), 0.5)
  all_x <- .cc_eval(ms_x, dm_x, seq_len(n), p_x, n_quad)
  own <- lapply(blocks, function(idx) .cc_eval(ms_x, dm_x, idx, p_x, n_quad))
  expect_gt(abs(own[[1]]$loglik + own[[2]]$loglik - all_x$loglik), 1)
  given_x <- lapply(blocks, function(idx)
    .cc_eval(ms_x, dm_x, idx, p_x, n_quad, centers = c(x = mean(dm_x[, "x"]))))
  expect_equal(given_x[[1]]$loglik + given_x[[2]]$loglik, all_x$loglik, tolerance = 1e-12)

  # a value is needed for every covariate, by name
  expect_error(initialize_factor_model_cpp(ms, dm, n_quad, covariate_centers = c(x = 1)),
               "holds no value")
  expect_error(initialize_factor_model_cpp(ms, dm, n_quad, covariate_centers = c(1, 0.5)),
               "named numeric vector")
})

test_that("an SE covariate is centered at the value of the sample in every block", {
  set.seed(8)
  n <- 300
  x <- sort(rnorm(n, 2, 1))
  z <- rnorm(n, -1, 1)
  f1 <- 0.4 * (z - mean(z)) + rnorm(n)
  f2 <- 0.2 + 0.7 * f1 + 0.5 * (x - mean(x)) + rnorm(n, 0, 0.6)
  dat <- data.frame(intercept = 1, x = x, z = z,
                    a1 = f1 + rnorm(n, 0, 0.5), a2 = 0.3 + 0.8 * f1 + rnorm(n, 0, 0.5),
                    b1 = f2 + rnorm(n, 0, 0.5), b2 = -0.2 + 0.9 * f2 + rnorm(n, 0, 0.5))
  fm <- define_factor_model(n_factors = 2, factor_structure = "SE_linear",
                            factor_covariates = "z", se_covariates = "x")
  mk <- function(nm, ln) define_model_component(
    name = nm, data = dat, outcome = nm, factor = fm, covariates = "intercept",
    model_type = "linear", loading_normalization = ln)
  ms <- suppressWarnings(define_model_system(
    components = list(mk("a1", c(1, 0)), mk("a2", c(NA, 0)), mk("b1", c(0, 1)), mk("b2", c(0, NA))),
    factor = fm))
  p <- initialize_parameters(ms, dat, verbose = FALSE)$init_params
  expect_true(all(c("factor_mean_1_z", "se_cov_x") %in% names(p)))
  p[["factor_mean_1_z"]] <- 0.4
  p[["se_cov_x"]] <- 0.5
  p[["se_linear_1"]] <- 0.7

  dm <- as.matrix(dat)
  n_quad <- 8L
  blocks <- list(1:(n / 2), (n / 2 + 1):n)
  centers <- c(z = mean(z), x = mean(x))
  all_rows <- .cc_eval(ms, dm, seq_len(n), p, n_quad)
  parts <- lapply(blocks, function(idx) .cc_eval(ms, dm, idx, p, n_quad, centers = centers))
  expect_equal(parts[[1]]$loglik + parts[[2]]$loglik, all_rows$loglik, tolerance = 1e-12)
  expect_equal(parts[[1]]$gradient + parts[[2]]$gradient, all_rows$gradient, tolerance = 1e-9)
  expect_equal(parts[[1]]$hessian + parts[[2]]$hessian, all_rows$hessian, tolerance = 1e-9)
  # the blocks centered at their own means are another likelihood
  own <- lapply(blocks, function(idx) .cc_eval(ms, dm, idx, p, n_quad))
  expect_gt(abs(own[[1]]$loglik + own[[2]]$loglik - all_rows$loglik), 1)
})

test_that("a parallel fit with factor-mean covariates is the one-core fit", {
  skip_on_cran()
  s <- .cc_setup()
  ms <- s$build()
  ctrl1 <- define_estimation_control(n_quad_points = 8, num_cores = 1)
  ctrl2 <- define_estimation_control(n_quad_points = 8, num_cores = 2)

  fit1 <- estimate_model_rcpp(ms, s$dat, control = ctrl1, optimizer = "nlminb",
                              parallel = FALSE, verbose = FALSE)
  fit2 <- estimate_model_rcpp(ms, s$dat, control = ctrl2, optimizer = "nlminb",
                              parallel = TRUE, verbose = FALSE)
  expect_equal(fit1$convergence, 0)
  expect_equal(fit2$convergence, 0)
  expect_equal(fit2$loglik, fit1$loglik, tolerance = 1e-10)
  expect_equal(fit2$estimates, fit1$estimates, tolerance = 1e-7)
  expect_equal(fit2$std_errors, fit1$std_errors, tolerance = 1e-7)
  expect_equal(fit1$covariate_centers, s$centers)
  expect_equal(fit2$covariate_centers, s$centers)

  # the coefficients of the factor mean are recovered (standard errors of a usable size first)
  se <- fit1$std_errors[c("factor_mean_1_x", "factor_mean_1_d")]
  expect_true(all(is.finite(se)) && all(se < 0.2))
  z <- (fit1$estimates[names(se)] - s$truth[names(se)]) / se
  expect_true(all(abs(z) < 3.5))

  # the robust covariance is the same for both fits
  expect_equal(vcov_factorana(fit2, s$dat, type = "robust"),
               vcov_factorana(fit1, s$dat, type = "robust"), tolerance = 1e-6)

  # a model without such covariates has no centering values
  fm0 <- define_factor_model(n_factors = 1)
  ms0 <- define_model_system(
    components = lapply(1:3, function(j) define_model_component(
      name = paste0("y", j), data = s$dat, outcome = paste0("y", j), factor = fm0,
      covariates = "intercept", model_type = "linear",
      loading_normalization = if (j == 1) 1 else NA_real_)),
    factor = fm0)
  fit0 <- estimate_model_rcpp(ms0, s$dat, control = ctrl1, optimizer = "nlminb",
                              parallel = FALSE, verbose = FALSE)
  expect_equal(fit0$convergence, 0)
  expect_null(fit0$covariate_centers)
  expect_error(estimate_model_rcpp(ms0, s$dat, control = ctrl1, optimizer = "nlminb",
                                   parallel = FALSE, verbose = FALSE,
                                   covariate_centers = c(x = 1)),
               "names no factor-mean or SE covariate")
})

test_that("the factor scores, a given value and a later stage use the centering values of the fit", {
  skip_on_cran()
  s <- .cc_setup()
  ms <- s$build()
  ctrl <- define_estimation_control(n_quad_points = 8, num_cores = 1)
  est <- function(ms, data, ...) {
    estimate_model_rcpp(ms, data, control = ctrl, optimizer = "nlminb", parallel = FALSE,
                        verbose = FALSE, ...)
  }
  fit <- est(ms, s$dat)
  expect_equal(fit$convergence, 0)

  # ---- factor scores of a subset are the scores of those rows ----
  # The first 30 rows have d = 0 and the smallest x. Their own means are not the centering values.
  fs_all <- estimate_factorscores_rcpp(fit, s$dat, control = ctrl, parallel = FALSE,
                                       verbose = FALSE, include_prior = TRUE)
  idx <- 1:30
  fs_sub <- estimate_factorscores_rcpp(fit, s$dat[idx, ], control = ctrl, parallel = FALSE,
                                       verbose = FALSE, include_prior = TRUE)
  expect_true(all(fs_sub$converged))
  expect_equal(fs_sub$factor_1, fs_all$factor_1[idx], tolerance = 1e-6)
  expect_equal(fs_sub$se_factor_1, fs_all$se_factor_1[idx], tolerance = 1e-6)
  fs_one <- estimate_factorscores_rcpp(fit, s$dat[250, ], control = ctrl, parallel = FALSE,
                                       verbose = FALSE, include_prior = TRUE)
  expect_equal(fs_one$factor_1, fs_all$factor_1[250], tolerance = 1e-6)

  # ---- a given centering value ----
  # With x centered at 0 the likelihood is the same, and the intercept of a measure moves by
  # its loading times the coefficient of x times the mean of x.
  fit_c <- est(ms, s$dat, covariate_centers = c(x = 0))
  expect_equal(fit_c$convergence, 0)
  expect_equal(fit_c$covariate_centers, c(x = 0, d = s$centers[["d"]]))
  expect_equal(fit_c$loglik, fit$loglik, tolerance = 1e-8)
  g <- fit$estimates[["factor_mean_1_x"]]
  expect_equal(fit_c$estimates[["factor_mean_1_x"]], g, tolerance = 1e-4)
  expect_equal(fit_c$estimates[["y1_intercept"]],
               fit$estimates[["y1_intercept"]] - g * s$centers[["x"]], tolerance = 1e-4)
  expect_equal(fit_c$estimates[["y3_intercept"]],
               fit$estimates[["y3_intercept"]] -
                 fit$estimates[["y3_loading_1"]] * g * s$centers[["x"]], tolerance = 1e-4)

  # ---- a later stage on other rows keeps the values of the earlier stage ----
  sub <- s$dat[s$dat$x > stats::median(s$dat$x), ]
  expect_gt(abs(mean(sub$x) - s$centers[["x"]]), 0.5)
  ms2 <- define_model_system(components = list(s$comp(5, sub)), factor = s$fm,
                             previous_stage = fit)
  fit2 <- est(ms2, sub)
  expect_equal(fit2$convergence, 0)
  expect_equal(fit2$covariate_centers, fit$covariate_centers)
  # The loading of y5 is recovered (truth 0.9). Centered at the means of these rows, the
  # factor mean of every row would be off by 0.6 times the difference of the means.
  se5 <- fit2$std_errors[["y5_loading_1"]]
  expect_true(is.finite(se5) && se5 < 0.2)
  expect_lt(abs(fit2$estimates[["y5_loading_1"]] - 0.9) / se5, 3.5)
  expect_lt(abs(fit2$estimates[["y5_intercept"]] - 0.4) / fit2$std_errors[["y5_intercept"]], 3.5)

  # ---- a covariate without variation or with a missing value stops ----
  dc <- s$dat
  dc$d <- 1
  expect_error(est(ms, dc), "near-zero variance")
  dn <- s$dat
  dn$x[7] <- NA
  expect_error(est(ms, dn), "missing values")
  expect_error(est(ms, s$dat[setdiff(names(s$dat), "x")]), "not found in data")
  expect_error(est(ms, s$dat, covariate_centers = c(1, 2)), "named numeric vector")
})

test_that("a bootstrap sample is centered at the mean over its units", {
  skip_on_cran()
  s <- .cc_setup()
  ms <- s$build()
  N <- nrow(s$dat)
  ctrl <- define_estimation_control(n_quad_points = 8, num_cores = 1)
  dir <- file.path(tempdir(), paste0("ccboot_", Sys.getpid()))
  on.exit(unlink(dir, recursive = TRUE), add = TRUE)
  smp <- generate_bootstrap_samples(s$dat, R = 2, dir = dir, seed = 5, id_var = "id")
  freq <- smp$weights[, 1]
  expect_true(any(freq == 0L) && any(freq > 1L))

  stage <- file.path(dir, "stage_1")
  bootstrap_fit_sample(ms, s$dat, smp, 1, stage, control = ctrl, optimizer = "nlminb",
                       parallel = FALSE, verbose = FALSE)
  fit_b <- readRDS(file.path(stage, "sample_1.rds"))
  expect_equal(fit_b$convergence, 0)
  by_unit <- c(x = stats::weighted.mean(s$dat$x, freq), d = stats::weighted.mean(s$dat$d, freq))
  expect_equal(fit_b$covariate_centers, by_unit)
  # the mean over the distinct rows of the sample is another value
  expect_gt(abs(mean(s$dat$x[freq > 0L]) - by_unit[["x"]]), 1e-3)

  # the reference is the fit on the expanded data
  de <- s$dat[rep(seq_len(N), freq), ]
  fit_e <- estimate_model_rcpp(s$build(de), de, control = ctrl, optimizer = "nlminb",
                               parallel = FALSE, verbose = FALSE)
  expect_equal(fit_e$convergence, 0)
  expect_equal(fit_e$covariate_centers, by_unit)
  expect_equal(unname(fit_b$estimates[names(fit_e$estimates)]), unname(fit_e$estimates),
               tolerance = 1e-5)
})

test_that("the simulation shifts the factor mean by the covariates of the base row", {
  s <- .cc_setup()
  ms <- s$build()
  p <- s$truth
  p0 <- p
  p0[c("factor_mean_1_x", "factor_mean_1_d")] <- 0
  n_sim <- 3000

  sim <- simulate_factor_model(ms, s$dat, params = p, n = n_sim, seed = 4)
  sim0 <- simulate_factor_model(ms, s$dat, params = p0, n = n_sim, seed = 4)
  expect_identical(sim$xid, sim0$xid)
  shift <- 0.6 * (s$dat$x[sim$xid] - s$centers[["x"]]) - 0.5 * (s$dat$d[sim$xid] - s$centers[["d"]])
  expect_gt(stats::sd(shift), 0.5)
  # the same draws, moved by the shift of the factor mean
  expect_equal(sim$factor_1 - sim0$factor_1, shift, tolerance = 1e-12)
  expect_equal(sim$y1 - sim0$y1, shift, tolerance = 1e-12)
  expect_equal(sim$y3 - sim0$y3, 1.2 * shift, tolerance = 1e-12)
  # the simulated data carry the covariates of the factor model
  expect_identical(sim$x, s$dat$x[sim$xid])
  expect_identical(sim$d, s$dat$d[sim$xid])

  # the legacy layout holds the same factors
  leg <- simulate_factor_model(ms, s$dat, params = p, n = n_sim, seed = 4, layout = "legacy")
  expect_equal(leg$sim_fac0, sim$factor_1, tolerance = 1e-12)

  # a fit is simulated with its own centering values, whatever rows `data` holds
  fit <- structure(list(model_system = ms, estimates = p, covariate_centers = s$centers),
                   class = "factorana_result")
  sub <- s$dat[201:400, ]
  sim_f <- simulate_factor_model(fit, sub, n = n_sim, seed = 4)
  sim_f0 <- simulate_factor_model(fit, sub, params = p0, n = n_sim, seed = 4)
  shift_f <- 0.6 * (sub$x[sim_f$xid] - s$centers[["x"]]) - 0.5 * (sub$d[sim_f$xid] - s$centers[["d"]])
  expect_equal(sim_f$factor_1 - sim_f0$factor_1, shift_f, tolerance = 1e-12)
  expect_gt(abs(mean(shift_f)), 0.1)

  # a covariate that is absent or missing in a drawn row stops
  expect_error(simulate_factor_model(ms, s$dat[setdiff(names(s$dat), "d")], params = p,
                                     n = 10, seed = 1), "not columns of `data`")
  dn <- s$dat
  dn$x <- NA_real_
  expect_error(simulate_factor_model(fit, dn, n = 10, seed = 1), "missing values")
})

test_that("the simulation of a structural equation uses its covariates", {
  set.seed(9)
  n <- 200
  dat <- data.frame(intercept = 1, x = rnorm(n, 2, 1), z = rnorm(n, -1, 1),
                    a1 = rnorm(n), a2 = rnorm(n), b1 = rnorm(n), b2 = rnorm(n))
  fm <- define_factor_model(n_factors = 2, factor_structure = "SE_linear",
                            factor_covariates = "z", se_covariates = "x")
  mk <- function(nm, ln) define_model_component(
    name = nm, data = dat, outcome = nm, factor = fm, covariates = "intercept",
    model_type = "linear", loading_normalization = ln)
  ms <- suppressWarnings(define_model_system(
    components = list(mk("a1", c(1, 0)), mk("a2", c(NA, 0)), mk("b1", c(0, 1)), mk("b2", c(0, NA))),
    factor = fm))
  p <- c(factor_var_1 = 1, se_intercept = 0.2, se_linear_1 = 0.7, se_residual_var = 0.36,
         factor_mean_1_z = 0.4, se_cov_x = 0.5,
         a1_intercept = 0, a1_sigma = 0.5, a2_intercept = 0.3, a2_loading_1 = 0.8, a2_sigma = 0.5,
         b1_intercept = 0, b1_sigma = 0.5, b2_intercept = -0.2, b2_loading_2 = 0.9, b2_sigma = 0.5)
  expect_setequal(names(initialize_parameters(ms, dat, verbose = FALSE)$init_params), names(p))
  p0 <- p
  p0[c("factor_mean_1_z", "se_cov_x")] <- 0

  sim <- simulate_factor_model(ms, dat, params = p, n = 2000, seed = 6)
  sim0 <- simulate_factor_model(ms, dat, params = p0, n = 2000, seed = 6)
  expect_identical(sim$xid, sim0$xid)
  shift1 <- 0.4 * (dat$z[sim$xid] - mean(dat$z))
  # the outcome factor moves by the input factor times its coefficient, plus its own covariate
  shift2 <- 0.7 * shift1 + 0.5 * (dat$x[sim$xid] - mean(dat$x))
  expect_equal(sim$factor_1 - sim0$factor_1, shift1, tolerance = 1e-12)
  expect_equal(sim$factor_2 - sim0$factor_2, shift2, tolerance = 1e-12)
  expect_equal(sim$b2 - sim0$b2, 0.9 * shift2, tolerance = 1e-12)
})

test_that("a model estimated on simulated data recovers the coefficients of the factor mean", {
  skip_on_cran()
  s <- .cc_setup()
  ms <- s$build()
  sim <- simulate_factor_model(ms, s$dat, params = s$truth, n = 2500, seed = 21)
  # 16 quadrature points: y3 is a precise measure (sigma 0.5, loading 1.2), and 8 points
  # bias its sigma by more than the standard error at this sample size
  ctrl <- define_estimation_control(n_quad_points = 16, num_cores = 1)
  # the centering values of the simulation, so that the intercepts keep their meaning
  fit <- estimate_model_rcpp(s$build(sim), sim, control = ctrl, optimizer = "nlminb",
                             parallel = FALSE, verbose = FALSE, covariate_centers = s$centers)
  expect_equal(fit$convergence, 0)
  se <- fit$std_errors[names(s$truth)]
  expect_true(all(is.finite(se)) && all(se < 0.2))
  z <- (fit$estimates[names(s$truth)] - s$truth) / se
  expect_true(all(abs(z) < 3.5), info = paste(names(z)[abs(z) >= 3.5], collapse = ", "))
})
