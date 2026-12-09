# The simulation of a bootstrap sample.
#
# A bootstrap sample is a column of frequencies. Its simulation draws the simulated units
# from the rows of the sample, in proportion to their frequency, and not from every row of
# the data. The draws of the factors, the types and the shocks do not depend on the
# weights, so with one seed unit i has the same draws in the simulation of the full sample
# and in the simulation of every bootstrap sample.

.bsim_setup <- function(n = 300, seed = 21) {
  set.seed(seed)
  dat <- data.frame(id = 5000L + seq_len(n), intercept = 1, x = rnorm(n), ylin = rnorm(n),
                    ypro = rep(0:1, length.out = n), ylog = rep(1:3, length.out = n))
  fm <- define_factor_model(n_factors = 1, n_types = 2)
  mk <- function(nm, type, ...) {
    define_model_component(nm, dat, nm, fm, covariates = c("intercept", "x"), model_type = type, ...)
  }
  ms <- define_model_system(
    components = list(mk("ylin", "linear", loading_normalization = 1),
                      mk("ypro", "probit", loading_normalization = NA_real_, use_types = TRUE),
                      mk("ylog", "logit", loading_normalization = NA_real_, num_choices = 3)),
    factor = fm)
  p <- c(factor_var_1 = 1, typeprob_2_intercept = 0.2, type_2_loading_1 = 0.5,
         ylin_intercept = 0.1, ylin_x = 0.6, ylin_sigma = 0.7,
         ypro_intercept = -0.2, ypro_x = 0.4, ypro_loading_1 = 0.8, ypro_type_2_intercept = 0.5,
         ylog_c1_intercept = 0.3, ylog_c1_x = -0.5, ylog_c1_loading_1 = 0.6,
         ylog_c2_intercept = -0.1, ylog_c2_x = 0.7, ylog_c2_loading_1 = -0.4)
  stopifnot(setequal(names(p), names(initialize_parameters(ms, dat, verbose = FALSE)$init_params)))
  list(dat = dat, ms = ms, p = p)
}

test_that("the units of a weighted simulation are drawn in proportion to the weights", {
  s <- .bsim_setup(n = 200)
  smp <- generate_bootstrap_samples(s$dat, R = 3, seed = 4, id_var = "id")
  w <- smp$weights[, 2]
  expect_true(any(w == 0L) && any(w > 1L))

  sim <- simulate_factor_model(s$ms, s$dat, n = 100000, params = s$p, seed = 7, weights = w)
  # a row the sample leaves out is never drawn
  expect_true(all(w[sim$xid] > 0L))
  # the rows of the sample are drawn in proportion to their frequency
  in_sample <- which(w > 0L)
  counts <- tabulate(match(sim$xid, in_sample), nbins = length(in_sample))
  expect_equal(sum(counts), 100000)
  pval <- suppressWarnings(stats::chisq.test(counts, p = w[in_sample] / sum(w))$p.value)
  expect_gt(pval, 0.001)
  # and not uniformly over those rows
  p_unif <- suppressWarnings(stats::chisq.test(counts)$p.value)
  expect_lt(p_unif, 1e-10)

  # a weight column of the data is the same call
  dat_w <- s$dat; dat_w$freq <- w
  sim_col <- simulate_factor_model(s$ms, dat_w, n = 100000, params = s$p, seed = 7, weights = "freq")
  expect_identical(sim_col$xid, sim$xid)
  expect_identical(sim_col$ylin, sim$ylin)

  expect_error(simulate_factor_model(s$ms, s$dat, n = 10, params = s$p, weights = rep(0, 200)),
               "positive sum")
  expect_error(simulate_factor_model(s$ms, s$dat, n = 10, params = s$p, weights = c(-1, rep(1, 199))),
               "non-negative")
})

test_that("the factor, type and shock draws do not depend on the weights", {
  s <- .bsim_setup()
  smp <- generate_bootstrap_samples(s$dat, R = 2, seed = 8, id_var = "id")
  run <- function(w, ...) simulate_factor_model(s$ms, s$dat, n = 20000, params = s$p, seed = 99,
                                               weights = w, ...)
  full <- run(NULL)
  b1 <- run(smp$weights[, 1])
  b2 <- run(smp$weights[, 2])

  # the rows differ, and each sample draws only its own rows
  expect_false(identical(full$xid, b1$xid))
  expect_false(identical(b1$xid, b2$xid))
  expect_true(all(smp$weights[b1$xid, 1] > 0L))
  expect_true(all(smp$weights[b2$xid, 2] > 0L))

  # every draw that is not the row is the same, unit by unit
  for (v in c("factor_1", "type", "ylin_eps", "ypro_eps")) {
    expect_identical(b1[[v]], full[[v]], info = v)
    expect_identical(b2[[v]], full[[v]], info = v)
  }
  # a unit that draws the same row in two simulations has the same outcomes in both
  same <- which(b1$xid == b2$xid)
  expect_gt(length(same), 100)
  for (v in c("ylin", "ypro", "ylog")) expect_identical(b1[[v]][same], b2[[v]][same], info = v)
  # the linear outcome is the index of the drawn row plus the common draws
  index <- function(sim) s$p[["ylin_intercept"]] + s$p[["ylin_x"]] * s$dat$x[sim$xid] + sim$factor_1
  expect_equal(b1$ylin - index(b1), full$ylin - index(full), tolerance = 1e-12)

  # the simulation without weights is the one of the versions before 1.8.7
  set.seed(99)
  expect_identical(full$xid, sample.int(nrow(s$dat), 20000, replace = TRUE))

  # the legacy layout holds the same draws
  full_l <- run(NULL, layout = "legacy", index_var = "id")
  b1_l <- run(smp$weights[, 1], layout = "legacy", index_var = "id")
  expect_identical(b1_l$id, s$dat$id[b1$xid])
  shock_cols <- grep("^sim_fac|^sim_type|_eps", names(full_l), value = TRUE)
  expect_true(all(c("sim_fac0", "sim_type1", "sim_ylin_eps", "sim_ypro_eps", "sim_ylog_eps_C2",
                    "sim_ylog_eps_C3", "sim_TypeProb_eps") %in% shock_cols))
  for (v in shock_cols) expect_identical(b1_l[[v]], full_l[[v]], info = v)
})

test_that("bootstrap_simulate_sample() draws the units of its sample", {
  s <- .bsim_setup()
  d <- file.path(tempdir(), paste0("bsim_", Sys.getpid()))
  on.exit(unlink(d, recursive = TRUE), add = TRUE)
  smp <- generate_bootstrap_samples(s$dat, R = 3, dir = d, seed = 8, id_var = "id")

  ref <- simulate_factor_model(s$ms, s$dat, n = 5000, params = s$p, seed = 3, weights = smp$weights[, 2])
  sim <- bootstrap_simulate_sample(s$ms, s$dat, smp, 2, n = 5000, params = s$p, seed = 3)
  expect_identical(sim, ref)
  expect_true(all(smp$weights[sim$xid, 2] > 0L))
  # the saved file is read in place of the object
  sim_file <- bootstrap_simulate_sample(s$ms, s$dat, file.path(d, "bootstrap_samples.rds"), 2,
                                        n = 5000, params = s$p, seed = 3)
  expect_identical(sim_file, ref)
  # a copy of the data prepared for the simulation has the same rows
  dat_sim <- s$dat; dat_sim$x[1] <- NA
  expect_identical(bootstrap_simulate_sample(s$ms, dat_sim, smp, 2, n = 5000, params = s$p, seed = 3)$xid,
                   ref$xid)

  shuffled <- s$dat[rev(seq_len(nrow(s$dat))), ]
  expect_error(bootstrap_simulate_sample(s$ms, shuffled, smp, 2, n = 10, params = s$p),
               "not the rows the samples were drawn for")
  expect_error(bootstrap_simulate_sample(s$ms, s$dat[-1, ], smp, 2, n = 10, params = s$p),
               "does not match the sampled nobs")
  expect_error(bootstrap_simulate_sample(s$ms, s$dat, smp, 4, n = 10, params = s$p), "out of range")
  expect_error(bootstrap_simulate_sample(s$ms, s$dat, smp, 2, n = 10, params = s$p, weights = rep(1, 300)),
               "sets `weights`")
  expect_error(bootstrap_simulate_sample(s$ms, s$dat, list(weights = smp$weights), 2, n = 10, params = s$p),
               "factorana_boot_samples")
})

test_that("the fit of a bootstrap sample is simulated from its own sample", {
  set.seed(31)
  n <- 300
  f <- rnorm(n)
  dat <- data.frame(id = 100L + seq_len(n), intercept = 1, x = rnorm(n))
  dat$y1 <- f + rnorm(n, sd = 0.5)
  dat$y2 <- 0.3 * dat$x + 0.8 * f + rnorm(n, sd = 0.6)
  dat$y3 <- 1.2 * f + rnorm(n, sd = 0.7)
  fm <- define_factor_model(n_factors = 1)
  mk <- function(y, norm, cov = "intercept") {
    define_model_component(y, dat, y, fm, covariates = cov, model_type = "linear", loading_normalization = norm)
  }
  ms <- define_model_system(components = list(mk("y1", 1), mk("y2", NA_real_, c("intercept", "x")),
                                              mk("y3", NA_real_)), factor = fm)
  ctrl <- define_estimation_control(n_quad_points = 8, num_cores = 1)
  d <- file.path(tempdir(), paste0("bsimfit_", Sys.getpid()))
  on.exit(unlink(d, recursive = TRUE), add = TRUE)
  smp <- generate_bootstrap_samples(dat, R = 2, dir = d, seed = 12, id_var = "id")
  stage <- file.path(d, "stage_1")
  bootstrap_fit_sample(ms, dat, smp, 1, stage, control = ctrl, optimizer = "nlminb",
                       parallel = FALSE, verbose = FALSE)
  fit1 <- readRDS(file.path(stage, "sample_1.rds"))
  expect_equal(fit1$convergence, 0)
  expect_identical(fit1$bootstrap_sample_id, 1L)
  expect_identical(fit1$bootstrap_model_weights, NA_character_)

  # simulated from its sample: no warning, and only rows of the sample
  sim <- expect_no_warning(bootstrap_simulate_sample(fit1, dat, smp, 1, n = 4000, seed = 5))
  expect_true(all(smp$weights[sim$xid, 1] > 0L))
  expect_identical(sim, simulate_factor_model(fit1, dat, n = 4000, seed = 5, weights = smp$weights[, 1]))

  # simulated without the frequencies: the units come from every row, and the call warns
  expect_warning(plain <- simulate_factor_model(fit1, dat, n = 4000, seed = 5),
                 "this fit is bootstrap sample 1")
  expect_true(any(smp$weights[plain$xid, 1] == 0L))
  expect_identical(plain$factor_1, sim$factor_1)
  expect_identical(plain$y2_eps, sim$y2_eps)

  # the fit of one sample is not simulated with the frequencies of another
  expect_error(bootstrap_simulate_sample(fit1, dat, smp, 2, n = 10),
               "fit of bootstrap sample 1, and `sample_id` is 2")
})
