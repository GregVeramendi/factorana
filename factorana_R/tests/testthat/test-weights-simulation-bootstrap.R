# The weight variable of a model in the simulation and in the bootstrap.
#
# A model defined with a weight variable (define_model_system(weights = )) is simulated from
# rows drawn in proportion to that variable, as the legacy TMinLkhd::Simulate() draws them
# after UseWeights(). The fit of a bootstrap sample weights a row by its frequency times
# that variable, as the legacy likelihood does, and the simulation of the sample draws its
# rows with the same weights.

.sw_setup <- function(n = 400, seed = 41) {
  set.seed(seed)
  f <- rnorm(n)
  dat <- data.frame(id = 9000L + seq_len(n), intercept = 1, x = rnorm(n))
  dat$y1 <- f + rnorm(n, sd = 0.5)
  dat$y2 <- 0.2 + 0.3 * dat$x + 0.8 * f + rnorm(n, sd = 0.6)
  dat$y3 <- 1.2 * f + rnorm(n, sd = 0.7)
  # a weight that rises with x, with mean 1
  dat$sw <- exp(0.8 * dat$x)
  dat$sw <- dat$sw / mean(dat$sw)
  build <- function(weights = NULL, data = dat) {
    fm <- define_factor_model(n_factors = 1)
    mk <- function(y, norm, cov = "intercept") {
      define_model_component(y, data, y, fm, covariates = cov, model_type = "linear",
                             loading_normalization = norm)
    }
    define_model_system(components = list(mk("y1", 1), mk("y2", NA_real_, c("intercept", "x")),
                                          mk("y3", NA_real_)),
                        factor = fm, weights = weights)
  }
  p <- c(factor_var_1 = 1, y1_intercept = 0, y1_sigma = 0.5,
         y2_intercept = 0.2, y2_x = 0.3, y2_loading_1 = 0.8, y2_sigma = 0.6,
         y3_intercept = 0, y3_loading_1 = 1.2, y3_sigma = 0.7)
  stopifnot(setequal(names(p), names(initialize_parameters(build(), dat, verbose = FALSE)$init_params)))
  list(dat = dat, build = build, p = p)
}

test_that("a weighted model is simulated from rows drawn in proportion to its weight variable", {
  s <- .sw_setup()
  N <- nrow(s$dat)
  ms_w <- s$build("sw")
  ms_u <- s$build()
  n_sim <- 100000
  run <- function(ms, ..., data = s$dat) {
    simulate_factor_model(ms, data, n = n_sim, params = s$p, seed = 7, ...)
  }

  sim_w <- run(ms_w)
  # the same call as the weight variable given as `weights`
  expect_identical(sim_w, run(ms_u, weights = "sw"))
  expect_identical(sim_w, run(ms_w, weights = s$dat$sw))
  # the rows are drawn in proportion to the weight, and not with one probability
  counts <- tabulate(sim_w$xid, nbins = N)
  expect_equal(sum(counts), n_sim)
  expect_gt(suppressWarnings(stats::chisq.test(counts, p = s$dat$sw / sum(s$dat$sw))$p.value), 0.001)
  expect_lt(suppressWarnings(stats::chisq.test(counts)$p.value), 1e-10)
  # the mean covariate of the simulated units is the weighted mean of the data
  prob <- s$dat$sw / sum(s$dat$sw)
  wmean <- sum(prob * s$dat$x)
  se <- sqrt(sum(prob * (s$dat$x - wmean)^2) / n_sim)
  expect_lt(abs(mean(sim_w$x) - wmean), 4 * se)
  expect_gt(abs(wmean - mean(s$dat$x)), 100 * se)

  # a model without a weight variable draws every row with the same probability
  sim_u <- run(ms_u)
  set.seed(7)
  expect_identical(sim_u$xid, sample.int(N, n_sim, replace = TRUE))

  # `weights` replaces the weight variable of the model
  sim_1 <- run(ms_w, weights = rep(1, N))
  expect_identical(sim_1, run(ms_u, weights = rep(1, N)))
  expect_gt(suppressWarnings(stats::chisq.test(tabulate(sim_1$xid, nbins = N))$p.value), 0.001)

  # the factor and shock draws do not depend on the weight variable
  for (v in c("factor_1", "y1_eps", "y2_eps", "y3_eps")) {
    expect_identical(sim_w[[v]], sim_u[[v]], info = v)
    expect_identical(sim_1[[v]], sim_u[[v]], info = v)
  }

  # the legacy layout draws the same rows
  sim_l <- run(ms_w, layout = "legacy", index_var = "id")
  expect_identical(sim_l$id, s$dat$id[sim_w$xid])

  # the data must hold a usable weight variable
  expect_error(run(ms_w, data = s$dat[, names(s$dat) != "sw"]),
               "weight variable 'sw', which is not a column of `data`")
  bad <- s$dat
  bad$sw[3] <- NA
  expect_error(run(ms_w, data = bad), "weight variable 'sw' of the model must be numeric")
  bad$sw[3] <- -1
  expect_error(run(ms_w, data = bad), "weight variable 'sw' of the model must be numeric")
  bad$sw <- 0
  expect_error(run(ms_w, data = bad), "positive sum")
  # with `weights` the weight variable of the model is not read
  expect_no_error(run(ms_w, data = s$dat[, names(s$dat) != "sw"], weights = rep(1, N)))
})

test_that("a bootstrap sample of a weighted model uses frequency times weight, in the fit and in the simulation", {
  skip_on_cran()
  s <- .sw_setup()
  N <- nrow(s$dat)
  ms_w <- s$build("sw")
  ctrl <- define_estimation_control(n_quad_points = 8, num_cores = 1)
  est <- function(ms, data) {
    estimate_model_rcpp(ms, data, control = ctrl, optimizer = "nlminb", parallel = FALSE, verbose = FALSE)
  }
  d <- file.path(tempdir(), paste0("swboot_", Sys.getpid()))
  on.exit(unlink(d, recursive = TRUE), add = TRUE)
  smp <- generate_bootstrap_samples(s$dat, R = 2, dir = d, seed = 12, id_var = "id")
  freq <- smp$weights[, 1]
  expect_true(any(freq == 0L) && any(freq > 1L))
  stage <- file.path(d, "stage_1")

  # ---- the fit of the sample ----
  bootstrap_fit_sample(ms_w, s$dat, smp, 1, stage, control = ctrl, optimizer = "nlminb",
                       parallel = FALSE, verbose = FALSE)
  fit_b <- readRDS(file.path(stage, "sample_1.rds"))
  expect_equal(fit_b$convergence, 0)
  expect_identical(fit_b$bootstrap_sample_id, 1L)
  expect_identical(fit_b$bootstrap_model_weights, "sw")

  # the reference is the fit on the expanded data (a row as many times as the sample draws
  # it), with the weight variable of the model
  de <- s$dat[rep(seq_len(N), freq), ]
  fit_e <- est(s$build("sw", de), de)
  expect_equal(fit_e$convergence, 0)
  pn <- names(fit_e$estimates)
  expect_equal(unname(fit_b$estimates[pn]), unname(fit_e$estimates), tolerance = 1e-5)

  # the frequencies alone give other estimates
  dk <- s$dat[freq > 0L, ]
  dk$fr <- freq[freq > 0L]
  fit_f <- est(s$build("fr", dk), dk)
  expect_equal(fit_f$convergence, 0)
  expect_gt(max(abs(fit_b$estimates[pn] - fit_f$estimates[pn])), 1e-3)

  # a model without a weight variable is weighted by the frequencies, and says so
  stage_u <- file.path(d, "stage_u")
  bootstrap_fit_sample(s$build(), s$dat, smp, 1, stage_u, control = ctrl, optimizer = "nlminb",
                       parallel = FALSE, verbose = FALSE)
  fit_u <- readRDS(file.path(stage_u, "sample_1.rds"))
  expect_equal(fit_u$convergence, 0)
  expect_identical(fit_u$bootstrap_model_weights, NA_character_)
  expect_equal(unname(fit_u$estimates[pn]), unname(fit_f$estimates[pn]), tolerance = 1e-8)

  expect_error(bootstrap_fit_sample(ms_w, s$dat[, names(s$dat) != "sw"], smp, 2, stage, control = ctrl),
               "weight variable 'sw' of the model is not a column of `data`")

  # ---- the simulation of the sample ----
  n_sim <- 100000
  w_b <- freq * s$dat$sw
  sim_b <- expect_no_warning(bootstrap_simulate_sample(fit_b, s$dat, smp, 1, n = n_sim, seed = 5))
  expect_identical(sim_b, simulate_factor_model(fit_b, s$dat, n = n_sim, seed = 5, weights = w_b))
  # only rows of the sample, in proportion to frequency times weight
  expect_true(all(freq[sim_b$xid] > 0L))
  in_sample <- which(freq > 0L)
  counts <- tabulate(match(sim_b$xid, in_sample), nbins = length(in_sample))
  expect_equal(sum(counts), n_sim)
  expect_gt(suppressWarnings(stats::chisq.test(counts, p = w_b[in_sample] / sum(w_b))$p.value), 0.001)
  # and not in proportion to the frequency alone
  expect_lt(suppressWarnings(stats::chisq.test(counts, p = freq[in_sample] / sum(freq))$p.value), 1e-10)

  # a model system with its parameters is simulated as the fit is
  sim_ms <- bootstrap_simulate_sample(ms_w, s$dat, smp, 1, n = n_sim, params = fit_b$estimates, seed = 5)
  expect_identical(sim_ms$xid, sim_b$xid)
  expect_identical(sim_ms$y2, sim_b$y2)

  # the sample of the model without a weight variable is drawn by frequency
  sim_u <- bootstrap_simulate_sample(fit_u, s$dat, smp, 1, n = n_sim, seed = 5)
  expect_identical(sim_u$xid,
                   simulate_factor_model(fit_u, s$dat, n = n_sim, seed = 5, weights = freq)$xid)
  # and so is a sample fit that does not name the weight variable of its model
  fit_old <- fit_b
  fit_old$bootstrap_model_weights <- NULL
  expect_identical(bootstrap_simulate_sample(fit_old, s$dat, smp, 1, n = n_sim, seed = 5)$xid, sim_u$xid)

  # the draws of the factor and the shocks are those of every other simulation with this seed
  for (v in c("factor_1", "y1_eps", "y2_eps", "y3_eps")) {
    expect_identical(sim_ms[[v]],
                     simulate_factor_model(s$build(), s$dat, n = n_sim, params = fit_b$estimates,
                                           seed = 5)[[v]], info = v)
  }

  # without the frequencies the units come from every row, in proportion to the weight
  # variable, and the call warns
  expect_warning(plain <- simulate_factor_model(fit_b, s$dat, n = n_sim, seed = 5),
                 "this fit is bootstrap sample 1")
  expect_true(any(freq[plain$xid] == 0L))
  expect_identical(plain$xid,
                   simulate_factor_model(fit_b, s$dat, n = n_sim, seed = 5, weights = "sw")$xid)
  expect_identical(plain$factor_1, sim_b$factor_1)

  # a fit that is not a bootstrap sample reads the weight variable of its model system
  expect_identical(simulate_factor_model(fit_e, s$dat, n = 5000, seed = 5)$xid,
                   simulate_factor_model(fit_e, s$dat, n = 5000, seed = 5, weights = "sw")$xid)

  expect_error(bootstrap_simulate_sample(fit_b, s$dat[, names(s$dat) != "sw"], smp, 1, n = 10),
               "weight variable 'sw', which is not a column of `data`")
})
