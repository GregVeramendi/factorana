# Every parameter of a model enters the simulation.
#
# simulate_factor_model() reads the parameters by name, so a parameter that it does not read
# is ignored without an error. The first test changes each parameter of a model in turn and
# requires the simulated data to change. Its model systems cover the factor structures, latent
# types, mixtures of normals, the covariates of the factor model and the factor terms of every
# component type. The later tests check three features directly: the intercept of a type in a
# structural equation, a mixture of normals in an SE structure, and the quadratic and
# interaction factor terms of a component (`factor_spec`).
#
# Two of them compare the simulation with the likelihood. Data simulated at a parameter vector
# are scored by the likelihood at that vector. When the simulator draws from the model of the
# likelihood, the score has mean zero and variance equal to the information matrix, so
# LM = g' I^{-1} g is chi-square with one degree of freedom per free parameter.

.sep_data <- function(n = 150, seed = 3) {
  set.seed(seed)
  x <- rnorm(n, 1, 1)
  z <- rnorm(n)
  d <- data.frame(intercept = 1, x = x, z = z)
  for (nm in c("y1", "y2", "y3", "w1", "w2", "w3", "w4", "v1", "v2", "v3")) d[[nm]] <- rnorm(n)
  d$yp <- rep(0:1, length.out = n)
  d$yo <- rep(1:3, length.out = n)
  d$ym <- rep(1:3, length.out = n)
  d$yb <- rep(1:2, length.out = n)
  d$r1 <- rep(1:4, length.out = n)
  d$r2 <- rep(c(2, 3, 4, 1), length.out = n)
  d$r3 <- rep(c(3, 4, 1, 2), length.out = n)
  d
}

.sep_comp <- function(dat, fm, name, ln, type = "linear", ...) {
  if (type == "oprobit") {
    return(define_model_component(name = name, data = dat, outcome = name, factor = fm,
                                  covariates = "z", model_type = "oprobit", num_choices = 3,
                                  loading_normalization = ln, intercept = FALSE, ...))
  }
  define_model_component(name = name, data = dat, outcome = name, factor = fm,
                         covariates = c("intercept", "z"), model_type = type,
                         loading_normalization = ln, ...)
}

.sep_ranked <- function(dat, fm, ln, outcome = c("r1", "r2", "r3"), ...) {
  define_model_component(name = "rk", data = dat, outcome = outcome, factor = fm,
                         covariates = c("intercept", "z"), model_type = "logit", num_choices = 4,
                         loading_normalization = ln, ...)
}

# A parameter vector with a value of its own kind for every parameter of the model.
.sep_truth <- function(ms, dat, over = numeric(0)) {
  p <- initialize_parameters(ms, dat, verbose = FALSE)$init_params
  nm <- names(p)
  i <- seq_along(p)
  set <- function(pattern, value) {
    hit <- grepl(pattern, nm)
    p[hit] <<- value[hit]
  }
  p[] <- 0
  set("_intercept$", 0.3 * cos(i))
  set("_z$", 0.4 * sin(i))
  set("_loading_[0-9]+$", 0.9 + 0.2 * sin(i))
  set("_loading_quad_", 0.25 * cos(i))
  set("_loading_inter_", 0.3 * sin(2 * i))
  set("_sigma$", rep(0.7, length(p)))
  set("factor_var_", rep(1, length(p)))
  set("_thresh_1$", rep(-0.5, length(p)))
  set("_thresh_2$", rep(1.1, length(p)))
  set("^factor_corr_", rep(0.3, length(p)))
  set("^se_(linear|quadratic|interaction)_", 0.3 + 0.1 * cos(i))
  set("^se_residual_var$", rep(0.5, length(p)))
  set("^se_intercept$", rep(0, length(p)))
  set("^se_intercept_type_", 0.7 + 0.1 * i)
  set("^factor_mean_|^se_cov_", rep(0.5, length(p)))
  set("^typeprob_", rep(0.2, length(p)))
  set("^type_[0-9]+_loading_", rep(0.3, length(p)))
  set("_type_[0-9]+_intercept$", rep(0.4, length(p)))
  set("^mix[0-9]+_factor_var_", 0.5 + 0.1 * i)
  set("^mix[0-9]+_factor_mean_", rep(0.8, length(p)))
  set("^mix[0-9]+_logweight$", rep(-0.3, length(p)))
  p[names(over)] <- over
  p
}

# The parameters whose change leaves the simulated data as they were.
.sep_unread <- function(ms, dat, layout, n = 200, step = 0.25) {
  p <- .sep_truth(ms, dat)
  run <- function(pp) {
    as.data.frame(suppressWarnings(simulate_factor_model(ms, dat, n = n, params = pp, seed = 5,
                                                         layout = layout, detail = TRUE)))
  }
  s0 <- run(p)
  unread <- character(0)
  for (j in seq_along(p)) {
    p1 <- p
    p1[j] <- p1[j] + step
    if (identical(run(p1), s0)) unread <- c(unread, names(p)[j])
  }
  unread
}

.sep_systems <- function(dat) {
  NA2 <- c(NA_real_, NA_real_)
  cmp <- function(...) .sep_comp(dat, fm, ...)
  out <- list()

  fm <- define_factor_model(n_factors = 2)
  out[["two independent factors, every component type"]] <- define_model_system(list(
    cmp("y1", c(1, 0)), cmp("y2", c(NA, 0)), cmp("y3", c(NA, 0)),
    cmp("w1", c(0, 1)), cmp("w2", c(0, NA)), cmp("w3", NA2),
    cmp("yp", NA2, "probit"), cmp("yo", NA2, "oprobit"),
    cmp("ym", NA2, "logit", num_choices = 3), cmp("yb", NA2, "logit", num_choices = 2)), fm)

  out[["quadratic and interaction factor terms, every component type"]] <- define_model_system(list(
    cmp("y1", c(1, 0)), cmp("y2", c(NA, 0)), cmp("y3", c(NA, 0)),
    cmp("w1", c(0, 1)), cmp("w2", c(0, NA), factor_spec = "quadratic"),
    cmp("w3", NA2, factor_spec = "interactions"),
    cmp("yp", NA2, "probit", factor_spec = "full"), cmp("yo", NA2, "oprobit", factor_spec = "full"),
    cmp("ym", NA2, "logit", num_choices = 3, factor_spec = "full"),
    cmp("yb", NA2, "logit", num_choices = 2, factor_spec = "quadratic"),
    .sep_ranked(dat, fm, NA2, factor_spec = "full")), fm)

  fm <- define_factor_model(n_factors = 1, n_mixtures = 2)
  out[["mixture of two normals"]] <- define_model_system(list(
    cmp("y1", 1), cmp("y2", NA_real_), cmp("y3", NA_real_), cmp("yp", NA_real_, "probit")), fm)

  fm <- define_factor_model(n_factors = 2, n_mixtures = 2, n_types = 2)
  out[["mixture of two normals with types"]] <- define_model_system(list(
    cmp("y1", c(1, 0)), cmp("y2", c(NA, 0)), cmp("y3", c(NA, 0)),
    cmp("w1", c(0, 1)), cmp("w2", c(0, NA), use_types = TRUE), cmp("w3", c(0, NA))), fm)

  fm <- define_factor_model(n_factors = 2, factor_structure = "correlation", n_types = 2,
                            factor_covariates = "x")
  out[["correlated factors, types, factor-mean covariate"]] <- define_model_system(list(
    cmp("y1", c(1, 0)), cmp("y2", c(NA, 0)), cmp("y3", c(NA, 0)),
    cmp("w1", c(0, 1)), cmp("w2", c(0, NA), use_types = TRUE),
    cmp("yp", NA2, "probit", use_types = TRUE), cmp("yo", NA2, "oprobit", use_types = TRUE),
    cmp("ym", NA2, "logit", num_choices = 3, use_types = TRUE)), fm)

  fm <- define_factor_model(n_factors = 1, n_types = 3)
  out[["three types, ranked logit"]] <- define_model_system(list(
    cmp("y1", 1), cmp("y2", NA_real_, use_types = TRUE), cmp("y3", NA_real_),
    .sep_ranked(dat, fm, NA_real_, use_types = TRUE)), fm)

  fm <- define_factor_model(n_factors = 2, factor_structure = "SE_linear",
                            factor_covariates = "x", se_covariates = "z")
  out[["SE_linear with covariates"]] <- define_model_system(list(
    cmp("y1", c(1, 0)), cmp("y2", c(NA, 0)), cmp("y3", c(NA, 0)),
    cmp("w1", c(0, 1)), cmp("w2", c(0, NA)), cmp("w3", c(0, NA))), fm)

  fm <- define_factor_model(n_factors = 2, factor_structure = "SE_linear", n_types = 2,
                            factor_covariates = "x", se_covariates = "z")
  out[["SE_linear with types and covariates"]] <- define_model_system(list(
    cmp("y1", c(1, 0)), cmp("y2", c(NA, 0)), cmp("y3", c(NA, 0)),
    cmp("w1", c(0, 1)), cmp("w2", c(0, NA)), cmp("w3", c(0, NA))), fm)

  fm <- define_factor_model(n_factors = 2, factor_structure = "SE_quadratic", n_mixtures = 2)
  out[["SE_quadratic with a mixture of two normals"]] <- define_model_system(list(
    cmp("y1", c(1, 0)), cmp("y2", c(NA, 0)), cmp("y3", c(NA, 0)),
    cmp("w1", c(0, 1)), cmp("w2", c(0, NA)), cmp("w3", c(0, NA))), fm)

  fm <- define_factor_model(n_factors = 3, factor_structure = "SE_full")
  three <- function(typed) list(
    cmp("y1", c(1, 0, 0)), cmp("y2", c(NA, 0, 0)), cmp("y3", c(NA, 0, 0)),
    cmp("w1", c(0, 1, 0)), cmp("w2", c(0, NA, 0)), cmp("w3", c(0, NA, 0)),
    cmp("v1", c(0, 0, 1)), cmp("v2", c(0, 0, NA), use_types = typed), cmp("v3", c(0, 0, NA)))
  out[["SE_full with two input factors"]] <- define_model_system(three(FALSE), fm)

  fm <- define_factor_model(n_factors = 3, factor_structure = "SE_full", n_types = 3)
  out[["SE_full with three types"]] <- define_model_system(three(TRUE), fm)
  out
}

test_that("every parameter of a model changes the simulated data", {
  dat <- .sep_data()
  systems <- .sep_systems(dat)
  expect_length(systems, 11)
  for (label in names(systems)) {
    for (layout in c("standard", "legacy")) {
      expect_identical(.sep_unread(systems[[label]], dat, layout), character(0),
                       info = paste(label, layout, sep = ", "))
    }
  }
})

# ---- the intercept of a type in a structural equation ----------------------------------

test_that("the outcome factor of an SE structure takes the intercept of the unit's type", {
  dat <- .sep_data()
  fm <- define_factor_model(n_factors = 2, factor_structure = "SE_linear", n_types = 3)
  ms <- define_model_system(list(
    .sep_comp(dat, fm, "y1", c(1, 0)), .sep_comp(dat, fm, "y2", c(NA, 0)),
    .sep_comp(dat, fm, "w1", c(0, 1)), .sep_comp(dat, fm, "w2", c(0, NA))), fm)
  p0 <- .sep_truth(ms, dat, c(se_intercept_type_2 = 0, se_intercept_type_3 = 0))
  p1 <- p0
  p1[c("se_intercept_type_2", "se_intercept_type_3")] <- c(0.7, -1.1)
  # the type model loads on the outcome factor here, so the test separates a type drawn
  # before the shift from a type drawn after it
  expect_gt(abs(p0[["type_2_loading_2"]]), 0.1)

  s0 <- simulate_factor_model(ms, dat, n = 600, params = p0, seed = 9)
  s1 <- simulate_factor_model(ms, dat, n = 600, params = p1, seed = 9)
  shift <- c(0, 0.7, -1.1)[s1$type]
  expect_true(all(tabulate(s1$type, 3) > 50))
  expect_identical(s1$type, s0$type)
  expect_identical(s1$factor_1, s0$factor_1)
  expect_equal(s1$factor_2 - s0$factor_2, shift, tolerance = 1e-12)
  expect_identical(s1$y1, s0$y1)
  expect_identical(s1$y2, s0$y2)
  expect_equal(s1$w1 - s0$w1, shift, tolerance = 1e-12)
  expect_equal(s1$w2 - s0$w2, p0[["w2_loading_2"]] * shift, tolerance = 1e-12)

  # legacy layout: the block of the type model holds the factors as drawn, sim_fac1 the shifted one
  l0 <- as.data.frame(simulate_factor_model(ms, dat, n = 600, params = p0, seed = 9,
                                            layout = "legacy", detail = TRUE))
  l1 <- as.data.frame(simulate_factor_model(ms, dat, n = 600, params = p1, seed = 9,
                                            layout = "legacy", detail = TRUE))
  tp <- grep("^sim_TypeProb", names(l1), value = TRUE)
  expect_true(all(c("sim_TypeProb_prob_C2", "sim_TypeProb_Vfac1_C3") %in% tp))
  expect_identical(l1[tp], l0[tp])
  expect_identical(l1$sim_type1, l0$sim_type1)
  expect_identical(l1$sim_fac0, l0$sim_fac0)
  leg_shift <- 0.7 * l1$sim_type1 - 1.1 * l1$sim_type2
  expect_equal(l1$sim_fac1 - l0$sim_fac1, leg_shift, tolerance = 1e-12)
  expect_equal(l1$sim_w2_Vfac1 - l0$sim_w2_Vfac1, p0[["w2_loading_2"]] * leg_shift, tolerance = 1e-12)
  expect_identical(l1$sim_fac1, s1$factor_2)

  # the intercepts are parameters of the model: a vector without one stops
  expect_error(simulate_factor_model(ms, dat, n = 10, seed = 1,
                                     params = p1[names(p1) != "se_intercept_type_3"]),
               "se_intercept_type_3")
})

# Score test of simulated data at the parameters of the simulation, from the analytical
# gradient and Hessian of the likelihood. Returns the statistic and its degrees of freedom.
.sep_score_test <- function(ms, dat, truth, n, seed, n_quad = 16) {
  sim <- suppressWarnings(simulate_factor_model(ms, dat, n = n, params = truth, seed = seed))
  ctrl <- define_estimation_control(n_quad_points = n_quad, num_cores = 1)
  ev <- estimate_model_rcpp(ms, sim, init_params = truth, control = ctrl, optimizer = "nlminb",
                            parallel = FALSE, verbose = FALSE, evaluate_only = TRUE)
  expect_equal(ev$par_free, truth[names(ev$par_free)])
  g <- ev$gradient
  info <- -ev$hessian
  info[lower.tri(info)] <- t(info)[lower.tri(info)]
  expect_gt(min(eigen(info, symmetric = TRUE, only.values = TRUE)$values), 0)
  list(lm = drop(crossprod(g, solve(info, g))), df = length(g), z = g / sqrt(diag(info)))
}

test_that("data simulated from an SE structure with types have a zero score at the truth", {
  skip_on_cran()
  dat <- .sep_data()
  fm <- define_factor_model(n_factors = 2, factor_structure = "SE_linear", n_types = 2)
  # the measures of the outcome factor have free intercepts, which fix its level
  fm <- fix_factor_param(fm, c(se_intercept = 0))
  ms <- define_model_system(list(
    .sep_comp(dat, fm, "y1", c(1, 0)), .sep_comp(dat, fm, "y2", c(NA, 0)),
    .sep_comp(dat, fm, "y3", c(NA, 0)), .sep_comp(dat, fm, "w1", c(0, 1)),
    .sep_comp(dat, fm, "w2", c(0, NA)), .sep_comp(dat, fm, "w3", c(0, NA))), fm)
  truth <- .sep_truth(ms, dat, c(se_linear_1 = 0.6, se_residual_var = 0.5,
                                 se_intercept_type_2 = 2.0, typeprob_2_intercept = 0.3,
                                 type_2_loading_1 = 0.5, type_2_loading_2 = 0, w1_intercept = 0))
  st <- .sep_score_test(ms, dat, truth, n = 4000, seed = 101)
  expect_equal(st$df, 28)
  expect_lt(st$lm, qchisq(0.999, st$df))
  expect_lt(abs(st$z[["se_intercept_type_2"]]), 3.5)
})

# ---- a mixture of normals in an SE structure -------------------------------------------

test_that("an SE structure draws its input factors from the mixture of normals", {
  dat <- .sep_data()
  mix <- c(mix1_factor_var_1 = 0.4, mix2_factor_var_1 = 0.8, mix1_factor_mean_1 = 1.2,
           mix1_logweight = -0.4)
  fm1 <- define_factor_model(n_factors = 1, n_mixtures = 2)
  ms1 <- define_model_system(list(.sep_comp(dat, fm1, "y1", 1), .sep_comp(dat, fm1, "y2", NA_real_)), fm1)
  fm2 <- define_factor_model(n_factors = 2, factor_structure = "SE_quadratic", n_mixtures = 2)
  ms2 <- define_model_system(list(
    .sep_comp(dat, fm2, "y1", c(1, 0)), .sep_comp(dat, fm2, "y2", c(NA, 0)),
    .sep_comp(dat, fm2, "w1", c(0, 1)), .sep_comp(dat, fm2, "w2", c(0, NA))), fm2)
  se <- c(se_intercept = 0.2, se_linear_1 = 0.6, se_quadratic_1 = 0.2, se_residual_var = 0.5)
  p1 <- .sep_truth(ms1, dat, mix)
  p2 <- .sep_truth(ms2, dat, c(mix, se))

  n <- 4000
  s1 <- simulate_factor_model(ms1, dat, n = n, params = p1, seed = 21)
  s2 <- simulate_factor_model(ms2, dat, n = n, params = p2, seed = 21)
  # the same draws as the one-factor mixture: mixture, then factor
  expect_identical(s2$mixture, s1$mixture)
  expect_identical(s2$factor_1, s1$factor_1)
  # the weights and means of the likelihood: w1 = exp(lw) / (1 + exp(lw)), and a mean of 0
  w1 <- exp(-0.4) / (1 + exp(-0.4))
  expect_lt(abs(mean(s2$mixture == 1) - w1), 4 * sqrt(w1 * (1 - w1) / n))
  expect_lt(abs(mean(s2$factor_1[s2$mixture == 1]) - 1.2), 4 * sqrt(0.4 / sum(s2$mixture == 1)))
  mean2 <- -exp(-0.4) * 1.2
  expect_lt(abs(mean(s2$factor_1[s2$mixture == 2]) - mean2), 4 * sqrt(0.8 / sum(s2$mixture == 2)))
  expect_lt(abs(var(s2$factor_1[s2$mixture == 2]) / 0.8 - 1), 4 * sqrt(2 / sum(s2$mixture == 2)))

  # the structural equation on those factors: the residual is one normal with the residual
  # variance, and it is the same draw whatever the coefficients
  resid <- function(s, p) {
    s$factor_2 - p[["se_intercept"]] - p[["se_linear_1"]] * s$factor_1 -
      p[["se_quadratic_1"]] * s$factor_1^2
  }
  p3 <- p2
  p3[c("se_intercept", "se_linear_1", "se_quadratic_1")] <- c(-0.5, 1.1, -0.3)
  s3 <- simulate_factor_model(ms2, dat, n = n, params = p3, seed = 21)
  expect_equal(resid(s3, p3), resid(s2, p2), tolerance = 1e-12)
  r <- resid(s2, p2)
  expect_lt(abs(mean(r)), 4 * sqrt(0.5 / n))
  expect_lt(abs(var(r) / 0.5 - 1), 4 * sqrt(2 / n))
  expect_lt(abs(cor(r, s2$factor_1)), 4 / sqrt(n))
})

test_that("data simulated from an SE structure with a mixture agree with the likelihood", {
  skip_on_cran()
  # The likelihood value is used here, through central differences in one parameter at a time:
  # z = g / sqrt(I) with g = (l(+h) - l(-h)) / 2h and I = -(l(+h) - 2 l(0) + l(-h)) / h^2.
  dat <- .sep_data()
  fm <- define_factor_model(n_factors = 2, factor_structure = "SE_quadratic", n_mixtures = 2)
  ms <- define_model_system(list(
    .sep_comp(dat, fm, "y1", c(1, 0)), .sep_comp(dat, fm, "y2", c(NA, 0)),
    .sep_comp(dat, fm, "y3", c(NA, 0)), .sep_comp(dat, fm, "w1", c(0, 1)),
    .sep_comp(dat, fm, "w2", c(0, NA)), .sep_comp(dat, fm, "w3", c(0, NA))), fm)
  truth <- .sep_truth(ms, dat, c(mix1_factor_var_1 = 0.4, mix2_factor_var_1 = 0.8,
                                 mix1_factor_mean_1 = 1.2, mix1_logweight = -0.4,
                                 se_intercept = 0, se_linear_1 = 0.6, se_quadratic_1 = 0.2,
                                 se_residual_var = 0.5, w1_intercept = 0))
  sim <- simulate_factor_model(ms, dat, n = 4000, params = truth, seed = 101)
  ptr <- initialize_factor_model_cpp(ms, as.matrix(sim), 16L, truth)
  loglik <- function(p) evaluate_loglik_only_cpp(ptr, extract_free_params_cpp(ptr, p))
  l0 <- loglik(truth)
  h <- 1e-3
  for (nm in c("mix1_factor_var_1", "mix2_factor_var_1", "mix1_factor_mean_1", "mix1_logweight",
               "se_linear_1", "se_quadratic_1", "se_residual_var")) {
    up <- truth
    up[nm] <- up[nm] + h
    dn <- truth
    dn[nm] <- dn[nm] - h
    g <- (loglik(up) - loglik(dn)) / (2 * h)
    info <- -(loglik(up) - 2 * l0 + loglik(dn)) / h^2
    expect_gt(info, 100, label = paste("information of", nm))
    expect_lt(abs(g / sqrt(info)), 3.5, label = paste("score of", nm))
  }
})

# ---- quadratic and interaction factor terms of a component -----------------------------

.sep_spec_system <- function(dat) {
  NA2 <- c(NA_real_, NA_real_)
  fm <- define_factor_model(n_factors = 2)
  define_model_system(list(
    .sep_comp(dat, fm, "y1", c(1, 0)), .sep_comp(dat, fm, "y2", c(NA, 0)),
    .sep_comp(dat, fm, "y3", c(NA, 0)), .sep_comp(dat, fm, "w1", c(0, 1)),
    .sep_comp(dat, fm, "w2", c(0, NA)), .sep_comp(dat, fm, "w3", c(0, NA)),
    .sep_comp(dat, fm, "w4", NA2, factor_spec = "full"),
    .sep_comp(dat, fm, "yp", NA2, "probit", factor_spec = "quadratic"),
    .sep_comp(dat, fm, "yo", NA2, "oprobit", factor_spec = "interactions"),
    .sep_comp(dat, fm, "ym", NA2, "logit", num_choices = 3, factor_spec = "full"),
    .sep_comp(dat, fm, "yb", NA2, "logit", num_choices = 2, factor_spec = "quadratic"),
    .sep_ranked(dat, fm, NA2, outcome = c("r1", "r2"), factor_spec = "interactions")), fm)
}

test_that("a component with a factor_spec is simulated with its second-order factor terms", {
  dat <- .sep_data()
  ms <- .sep_spec_system(dat)
  p <- .sep_truth(ms, dat)
  s <- simulate_factor_model(ms, dat, n = 300, params = p, seed = 4)
  f1 <- s$factor_1
  f2 <- s$factor_2
  # the index of a component from its parameters: X beta, the linear factor terms and the
  # second-order terms its factor_spec names
  index <- function(pref, quad, inter, intercept = TRUE) {
    v <- p[[paste0(pref, "_z")]] * s$z + p[[paste0(pref, "_loading_1")]] * f1 +
      p[[paste0(pref, "_loading_2")]] * f2
    if (intercept) v <- v + p[[paste0(pref, "_intercept")]]
    if (quad) v <- v + p[[paste0(pref, "_loading_quad_1")]] * f1^2 + p[[paste0(pref, "_loading_quad_2")]] * f2^2
    if (inter) v <- v + p[[paste0(pref, "_loading_inter_1_2")]] * f1 * f2
    v
  }
  expect_gt(min(abs(p[grepl("_loading_(quad|inter)_", names(p))])), 0.01)
  expect_equal(s$w4_Vobs, index("w4", TRUE, TRUE), tolerance = 1e-12)
  expect_equal(s$yp_Vobs, index("yp", TRUE, FALSE), tolerance = 1e-12)
  expect_equal(s$yo_Vobs, index("yo", FALSE, TRUE, intercept = FALSE), tolerance = 1e-12)
  expect_equal(s$ym_Vobs_alt1, index("ym_c1", TRUE, TRUE), tolerance = 1e-12)
  expect_equal(s$ym_Vobs_alt2, index("ym_c2", TRUE, TRUE), tolerance = 1e-12)
  expect_equal(s$yb_Vobs_alt1, index("yb", TRUE, FALSE), tolerance = 1e-12)
  for (a in 1:3) {
    expect_equal(s[[sprintf("rk_r1_Vobs_alt%d", a)]], index(sprintf("rk_c%d", a), FALSE, TRUE),
                 tolerance = 1e-12)
  }
  expect_equal(s$w4, s$w4_Vobs + s$w4_eps, tolerance = 1e-12)
  expect_equal(s$yp, as.integer(s$yp_Vobs + s$yp_eps > 0))

  # legacy layout: the second-order terms have a column of their own, and the pieces add up
  l <- as.data.frame(simulate_factor_model(ms, dat, n = 300, params = p, seed = 4,
                                           layout = "legacy", detail = TRUE))
  expect_identical(l$sim_fac0, f1)
  second <- function(pref, quad, inter) index(pref, quad, inter) - index(pref, FALSE, FALSE)
  expect_equal(l$sim_w4_Vfacprod, second("w4", TRUE, TRUE), tolerance = 1e-12)
  expect_equal(l$sim_yp_Vfacprod, second("yp", TRUE, FALSE), tolerance = 1e-12)
  expect_equal(l$sim_ym_Vfacprod_C3, second("ym_c2", TRUE, TRUE), tolerance = 1e-12)
  expect_equal(l$sim_rk_Vfacprod_C4, second("rk_c3", FALSE, TRUE), tolerance = 1e-12)
  expect_equal(l$sim_w4, l$sim_w4_Vobs + l$sim_w4_Vfac0 + l$sim_w4_Vfac1 + l$sim_w4_Vfacprod + l$sim_w4_eps,
               tolerance = 1e-12)
  # a component with linear factor terms keeps the columns of the C++ file
  expect_false(any(grepl("^sim_(y1|w1)_Vfacprod", names(l))))
  expect_identical(grep("Vfacprod", names(l), value = TRUE),
                   c("sim_w4_Vfacprod", "sim_yp_Vfacprod", "sim_yo_Vfacprod", "sim_ym_Vfacprod_C2",
                     "sim_ym_Vfacprod_C3", "sim_yb_Vfacprod", "sim_rk_Vfacprod_C2",
                     "sim_rk_Vfacprod_C3", "sim_rk_Vfacprod_C4"))
})

test_that("data simulated from components with a factor_spec have a zero score at the truth", {
  skip_on_cran()
  dat <- .sep_data()
  ms <- .sep_spec_system(dat)
  truth <- .sep_truth(ms, dat)
  st <- .sep_score_test(ms, dat, truth, n = 4000, seed = 101)
  expect_equal(st$df, 79)
  expect_lt(st$lm, qchisq(0.999, st$df))
  # second-order loadings: w4 3, yp 2, yo 1, ym 2 alternatives x 3, yb 2, rk 3 alternatives x 1
  second <- grepl("_loading_(quad|inter)_", names(st$z))
  expect_equal(sum(second), 17)
  expect_lt(max(abs(st$z[second])), 4)
})
