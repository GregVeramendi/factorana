# One core against several: the log-likelihood, the gradient and the Hessian at one parameter
# vector are the same numbers however the rows are split across workers.
#
# estimate_model_rcpp(evaluate_only = TRUE) returns the three from the functions the optimizer
# calls, so a parallel call sums them over its workers. Each worker holds a block of rows. The
# rows here are sorted by the covariate x, so the blocks differ in their covariates and in their
# outcomes, and anything a worker computed from its own rows would show as a difference.

.pl_data <- function(n = 250, seed = 77) {
  set.seed(seed)
  x <- sort(rnorm(n, 1, 1))
  z <- rnorm(n)
  f1 <- 0.5 * (x - mean(x)) + rnorm(n)
  f2 <- 0.4 * f1 + rnorm(n, 0, 0.8)
  lin <- function(a, b, s, f = f1) a + b * f + 0.3 * z + rnorm(n, 0, s)
  yo_star <- 0.8 * f1 + 0.4 * z + rnorm(n)
  u <- cbind(0, 0.3 + 0.7 * f1 + 0.5 * z, -0.2 - 0.5 * f1) +
    matrix(-log(-log(runif(3 * n))), n, 3)
  data.frame(intercept = 1, x = x, z = z,
             y1 = lin(0.2, 1, 0.6), y2 = lin(-0.1, 0.8, 0.7), y3 = lin(0.5, 1.2, 0.5),
             w1 = lin(0, 1, 0.6, f2), w2 = lin(0.3, 0.9, 0.7, f2), w3 = lin(-0.2, 1.1, 0.5, f2),
             yp = as.numeric(0.2 + 0.9 * f1 + 0.5 * z + rnorm(n) > 0),
             yo = as.numeric(cut(yo_star, c(-Inf, -0.6, 0.5, Inf))),
             ym = max.col(u),
             sel = as.numeric(runif(n) < 0.7),
             wt = runif(n, 0.5, 2))
}

.pl_comp <- function(dat, fm, name, ln, type = "linear", ...) {
  if (type == "oprobit") {
    return(define_model_component(name = name, data = dat, outcome = name, factor = fm,
                                  covariates = "z", model_type = "oprobit", num_choices = 3,
                                  loading_normalization = ln, intercept = FALSE, ...))
  }
  define_model_component(name = name, data = dat, outcome = name, factor = fm,
                         covariates = c("intercept", "z"), model_type = type,
                         loading_normalization = ln, ...)
}

# A parameter vector away from the starting values: every parameter moves, and the coefficients
# of the factor-model covariates are 0.5.
.pl_point <- function(ms, dat, keep = character(0)) {
  p <- initialize_parameters(ms, dat, verbose = FALSE)$init_params
  move <- !names(p) %in% keep
  p[move] <- p[move] + 0.03 * sin(seq_along(p))[move]
  p[grepl("^factor_mean_|^se_cov_", names(p))] <- 0.5
  p
}

.pl_eval <- function(ms, dat, p, cores, ...) {
  ctrl <- define_estimation_control(n_quad_points = 6, num_cores = cores)
  estimate_model_rcpp(ms, dat, init_params = p, control = ctrl, optimizer = "nlminb",
                      parallel = cores > 1, verbose = FALSE, evaluate_only = TRUE, ...)
}

# Evaluate with 1, 2 and 3 cores and compare. Every element of the gradient and of the upper
# triangle of the Hessian is compared.
.pl_expect_same <- function(ms, dat, p = .pl_point(ms, dat), ...) {
  one <- .pl_eval(ms, dat, p, 1, ...)
  expect_equal(one$n_workers, 1)
  expect_true(is.finite(one$loglik))
  expect_gt(max(abs(one$gradient)), 1e-3)
  ut <- upper.tri(one$hessian, diag = TRUE)
  expect_true(all(is.finite(one$hessian[ut])))
  for (cores in 2:3) {
    par <- .pl_eval(ms, dat, p, cores, ...)
    expect_equal(par$n_workers, cores)
    expect_equal(par$par_free, one$par_free)
    expect_equal(par$loglik, one$loglik, tolerance = 1e-11)
    expect_lt(max(abs(par$gradient - one$gradient) / pmax(1, abs(one$gradient))), 1e-9)
    expect_lt(max(abs(par$hessian[ut] - one$hessian[ut]) / pmax(1, abs(one$hessian[ut]))), 1e-9)
  }
  invisible(one)
}

test_that("one core and several: linear, probit, ordered probit and logit components with weights", {
  skip_on_cran()
  dat <- .pl_data()
  fm <- define_factor_model(n_factors = 1)
  ms <- define_model_system(
    components = list(.pl_comp(dat, fm, "y1", 1),
                      .pl_comp(dat, fm, "y2", NA_real_, evaluation_indicator = "sel"),
                      .pl_comp(dat, fm, "y3", NA_real_),
                      .pl_comp(dat, fm, "yp", NA_real_, "probit"),
                      .pl_comp(dat, fm, "yo", NA_real_, "oprobit"),
                      .pl_comp(dat, fm, "ym", NA_real_, "logit", num_choices = 3)),
    factor = fm, weights = "wt")
  .pl_expect_same(ms, dat)
})

test_that("one core and several: two correlated factors", {
  skip_on_cran()
  dat <- .pl_data()
  fm <- define_factor_model(n_factors = 2, factor_structure = "correlation")
  ms <- define_model_system(
    components = list(.pl_comp(dat, fm, "y1", c(1, 0)), .pl_comp(dat, fm, "y2", c(NA, 0)),
                      .pl_comp(dat, fm, "y3", c(NA, 0)), .pl_comp(dat, fm, "w1", c(0, 1)),
                      .pl_comp(dat, fm, "w2", c(0, NA)), .pl_comp(dat, fm, "w3", c(0, NA)),
                      .pl_comp(dat, fm, "yp", c(NA_real_, NA_real_), "probit")),
    factor = fm)
  .pl_expect_same(ms, dat)
})

test_that("one core and several: covariates in the factor mean", {
  skip_on_cran()
  dat <- .pl_data()
  fm <- define_factor_model(n_factors = 1, factor_covariates = "x")
  ms <- define_model_system(
    components = list(.pl_comp(dat, fm, "y1", 1), .pl_comp(dat, fm, "y2", NA_real_),
                      .pl_comp(dat, fm, "y3", NA_real_), .pl_comp(dat, fm, "yp", NA_real_, "probit")),
    factor = fm)
  one <- .pl_expect_same(ms, dat)
  expect_equal(one$covariate_centers, c(x = mean(dat$x)))
})

test_that("one core and several: a structural equation with covariates", {
  skip_on_cran()
  dat <- .pl_data()
  fm <- define_factor_model(n_factors = 2, factor_structure = "SE_linear",
                            factor_covariates = "z", se_covariates = "x")
  ms <- define_model_system(
    components = list(.pl_comp(dat, fm, "y1", c(1, 0)), .pl_comp(dat, fm, "y2", c(NA, 0)),
                      .pl_comp(dat, fm, "y3", c(NA, 0)), .pl_comp(dat, fm, "w1", c(0, 1)),
                      .pl_comp(dat, fm, "w2", c(0, NA)), .pl_comp(dat, fm, "w3", c(0, NA))),
    factor = fm)
  .pl_expect_same(ms, dat)
})

test_that("one core and several: latent types", {
  skip_on_cran()
  dat <- .pl_data()
  fm <- define_factor_model(n_factors = 1, n_types = 2)
  ms <- define_model_system(
    components = list(.pl_comp(dat, fm, "y1", 1), .pl_comp(dat, fm, "y2", NA_real_),
                      .pl_comp(dat, fm, "y3", NA_real_),
                      .pl_comp(dat, fm, "yp", NA_real_, "probit", use_types = TRUE)),
    factor = fm)
  .pl_expect_same(ms, dat)
})

test_that("one core and several: a mixture of two normals", {
  skip_on_cran()
  dat <- .pl_data()
  fm <- define_factor_model(n_factors = 1, n_mixtures = 2)
  ms <- define_model_system(
    components = list(.pl_comp(dat, fm, "y1", 1), .pl_comp(dat, fm, "y2", NA_real_),
                      .pl_comp(dat, fm, "y3", NA_real_), .pl_comp(dat, fm, "yp", NA_real_, "probit")),
    factor = fm)
  .pl_expect_same(ms, dat)
})

test_that("one core and several: adaptive quadrature", {
  skip_on_cran()
  dat <- .pl_data()
  n <- nrow(dat)
  fm <- define_factor_model(n_factors = 1)
  ms <- define_model_system(
    components = list(.pl_comp(dat, fm, "y1", 1), .pl_comp(dat, fm, "y2", NA_real_),
                      .pl_comp(dat, fm, "y3", NA_real_), .pl_comp(dat, fm, "yo", NA_real_, "oprobit")),
    factor = fm)
  # scores and standard errors that give the observations 1, 3 and 5 points and full quadrature
  set.seed(3)
  scores <- matrix(rnorm(n, 0, 0.8), n, 1)
  ses <- matrix(runif(n, 0.1, 1.3), n, 1)
  .pl_expect_same(ms, dat, factor_scores = scores, factor_ses = ses, factor_vars = 1)
})

test_that("one core and several: components fixed by an earlier stage", {
  skip_on_cran()
  dat <- .pl_data()
  fm <- define_factor_model(n_factors = 1)
  ms1 <- define_model_system(
    components = list(.pl_comp(dat, fm, "y1", 1), .pl_comp(dat, fm, "y2", NA_real_),
                      .pl_comp(dat, fm, "y3", NA_real_)),
    factor = fm)
  fit1 <- estimate_model_rcpp(ms1, dat, control = define_estimation_control(n_quad_points = 6,
                                                                           num_cores = 1),
                              optimizer = "nlminb", parallel = FALSE, verbose = FALSE)
  expect_equal(fit1$convergence, 0)
  ms2 <- define_model_system(
    components = list(.pl_comp(dat, fm, "yp", NA_real_, "probit"),
                      .pl_comp(dat, fm, "yo", NA_real_, "oprobit")),
    factor = fm, previous_stage = fit1)
  # the parameters of the first stage stay at its estimates
  .pl_expect_same(ms2, dat, p = .pl_point(ms2, dat, keep = names(fit1$estimates)))
})
