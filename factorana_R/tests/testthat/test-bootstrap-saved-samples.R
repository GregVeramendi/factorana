# The saved table of bootstrap samples, and bootstrap fits of a stage estimated with adaptive
# quadrature.
#
# generate_bootstrap_samples() draws every sample once and saves one table: a row per
# observation, a column per sample, a cell the frequency. Fits read the table, and nothing
# draws again over a saved table. A stage with adaptive quadrature needs the frequencies as
# observation weights and the factor scores of the drawn rows. The reference for a weighted
# fit is the fit on the expanded data, where a row drawn k times appears k times.

.bs_data <- function(n = 400, seed = 5) {
  set.seed(seed)
  f <- rnorm(n)
  d <- data.frame(id = 1000L + seq_len(n), intercept = 1, x1 = rnorm(n),
                  y1 = f + rnorm(n, sd = 0.5), y2 = 0.8 * f + rnorm(n, sd = 0.6),
                  y3 = 1.2 * f + rnorm(n, sd = 0.7), y4 = 0.9 * f + rnorm(n, sd = 0.5))
  d$out <- 0.5 + 0.3 * d$x1 + 0.7 * f + rnorm(n, sd = 0.8)
  d
}

.bs_stage1 <- function(dat, fm) {
  mk <- function(y, norm) define_model_component(y, dat, y, fm, covariates = "intercept",
                                                 model_type = "linear", loading_normalization = norm)
  define_model_system(components = list(mk("y1", 1), mk("y2", NA_real_), mk("y3", NA_real_),
                                        mk("y4", NA_real_)), factor = fm)
}

.bs_stage2 <- function(dat, fm, fit1, weights = NULL) {
  out <- define_model_component("out", dat, "out", fm, covariates = c("intercept", "x1"),
                                model_type = "linear", loading_normalization = NA_real_)
  define_model_system(components = list(out), factor = fm, previous_stage = fit1, weights = weights)
}

.bs_fit <- function(ms, dat, ctrl, ...) {
  estimate_model_rcpp(ms, dat, control = ctrl, optimizer = "nlminb",
                      parallel = isTRUE(ctrl$num_cores > 1), verbose = FALSE, ...)
}

.bs_scores <- function(fit1, dat, ctrl) {
  fs <- estimate_factorscores_rcpp(fit1, dat, control = ctrl, verbose = FALSE, include_prior = TRUE)
  list(factor_scores = as.matrix(fs[, "factor_1", drop = FALSE]),
       factor_ses = as.matrix(fs[, "se_factor_1", drop = FALSE]),
       factor_vars = c(factor_var_1 = unname(fit1$estimates["factor_var_1"])))
}

.bs_dir <- function(tag) file.path(tempdir(), paste0("bs_", tag, "_", Sys.getpid(), "_", as.integer(Sys.time()) %% 100000))

test_that("the samples are one table of frequencies, saved once", {
  dat <- .bs_data()
  d <- .bs_dir("table"); on.exit(unlink(d, recursive = TRUE), add = TRUE)

  s <- generate_bootstrap_samples(dat, R = 5, dir = d, seed = 9, id_var = "id")
  f <- file.path(d, "bootstrap_samples.rds")
  expect_true(file.exists(f))
  expect_equal(list.files(d), "bootstrap_samples.rds")
  saved <- readRDS(f)
  expect_s3_class(saved, "factorana_boot_samples")
  expect_identical(saved$weights, s$weights)
  expect_equal(dim(saved$weights), c(nrow(dat), 5L))
  expect_identical(colnames(saved$weights), as.character(1:5))
  expect_true(is.integer(saved$weights))
  expect_true(all(colSums(saved$weights) == nrow(dat)))
  expect_identical(saved$ids, dat$id)
  expect_identical(saved$id_var, "id")
  expect_output(print(saved), "5 samples of 400 observations")

  # A second draw into the same directory stops and leaves the file as it is
  expect_error(generate_bootstrap_samples(dat, R = 5, dir = d), "already exists")
  expect_error(generate_bootstrap_samples(dat, R = 5, dir = d, seed = 9), "already exists")
  expect_identical(readRDS(f)$weights, s$weights)

  # overwrite = TRUE draws again
  s2 <- generate_bootstrap_samples(dat, R = 5, dir = d, seed = 10, overwrite = TRUE)
  expect_false(identical(s2$weights, s$weights))
  expect_identical(readRDS(f)$weights, s2$weights)

  # The identifier has to identify the rows
  dup <- dat; dup$id[2] <- dup$id[1]
  expect_error(generate_bootstrap_samples(dup, R = 2, id_var = "id"), "repeated")
  expect_error(generate_bootstrap_samples(dat, R = 2, id_var = "nope"), "name of a column")
})

test_that("a fit stops on data that are not the rows the samples were drawn for", {
  dat <- .bs_data(n = 200)
  fm <- define_factor_model(n_factors = 1)
  ms1 <- .bs_stage1(dat, fm)
  ctrl <- define_estimation_control(n_quad_points = 8, num_cores = 1)
  d <- .bs_dir("rows"); on.exit(unlink(d, recursive = TRUE), add = TRUE)
  s <- generate_bootstrap_samples(dat, R = 2, seed = 4, id_var = "id")

  shuffled <- dat[rev(seq_len(nrow(dat))), ]
  expect_error(bootstrap_fit_sample(ms1, shuffled, s, 1, d, control = ctrl, optimizer = "nlminb",
                                    parallel = FALSE, verbose = FALSE),
               "not the rows the samples were drawn for")
  no_id <- dat[, setdiff(names(dat), "id")]
  expect_error(bootstrap_fit_sample(ms1, no_id, s, 1, d, control = ctrl, optimizer = "nlminb",
                                    parallel = FALSE, verbose = FALSE),
               "not a column")
  expect_false(file.exists(file.path(d, "sample_1.rds")))
})

test_that("a driver called again reads the saved samples and draws none", {
  skip_on_cran()
  dat <- .bs_data(n = 300)
  fm <- define_factor_model(n_factors = 1)
  ms1 <- .bs_stage1(dat, fm)
  ctrl <- define_estimation_control(n_quad_points = 8, num_cores = 1)
  d <- .bs_dir("driver"); on.exit(unlink(d, recursive = TRUE), add = TRUE)
  f <- file.path(d, "bootstrap_samples.rds")

  # No seed: a second draw would differ from the first
  boot1 <- bootstrap_factorana(ms1, dat, R = 3, stage_dir = d, control = ctrl, id_var = "id",
                               optimizer = "nlminb", parallel = FALSE, verbose = FALSE)
  w1 <- readRDS(f)$weights
  for (b in 1:3) expect_equal(readRDS(file.path(d, sprintf("sample_%d.rds", b)))$convergence, 0)
  expect_equal(boot1$n_converged, 3)

  expect_message(
    boot2 <- bootstrap_factorana(ms1, dat, R = 3, stage_dir = d, control = ctrl, id_var = "id",
                                 optimizer = "nlminb", parallel = FALSE, verbose = FALSE),
    "Using the bootstrap samples saved")
  expect_identical(readRDS(f)$weights, w1)
  expect_identical(boot2$estimates, boot1$estimates)

  # Saved samples that do not fit the call stop the run
  expect_error(bootstrap_factorana(ms1, dat, R = 4, stage_dir = d, control = ctrl,
                                   optimizer = "nlminb", parallel = FALSE, verbose = FALSE),
               "3 samples \\(the call asks for 4\\)")
  expect_error(bootstrap_factorana(ms1, dat[1:250, ], R = 3, stage_dir = d, control = ctrl,
                                   optimizer = "nlminb", parallel = FALSE, verbose = FALSE),
               "300 rows \\(the data have 250\\)")
  expect_identical(readRDS(f)$weights, w1)
})

test_that("observation weights hold under adaptive quadrature", {
  skip_on_cran()
  dat <- .bs_data()
  fm <- define_factor_model(n_factors = 1)
  ctrl <- define_estimation_control(n_quad_points = 8, num_cores = 1)
  ctrl_a <- define_estimation_control(n_quad_points = 8, num_cores = 1,
                                      adaptive_integration = TRUE, adapt_int_thresh = 0.3)
  fit1 <- .bs_fit(.bs_stage1(dat, fm), dat, ctrl)
  expect_equal(fit1$convergence, 0)
  sc <- .bs_scores(fit1, dat, ctrl)

  set.seed(21)
  dat$w <- sample(1:3, nrow(dat), replace = TRUE)
  idx <- rep(seq_len(nrow(dat)), dat$w)
  ex <- dat[idx, ]
  sc_ex <- list(factor_scores = sc$factor_scores[idx, , drop = FALSE],
                factor_ses = sc$factor_ses[idx, , drop = FALSE], factor_vars = sc$factor_vars)

  fit_w <- do.call(.bs_fit, c(list(.bs_stage2(dat, fm, fit1, weights = "w"), dat, ctrl_a), sc))
  fit_e <- do.call(.bs_fit, c(list(.bs_stage2(ex, fm, fit1), ex, ctrl_a), sc_ex))
  fit_u <- do.call(.bs_fit, c(list(.bs_stage2(dat, fm, fit1), dat, ctrl_a), sc))
  expect_equal(fit_w$convergence, 0)
  expect_equal(fit_e$convergence, 0)
  expect_equal(fit_u$convergence, 0)

  # The weighted fit is the fit on the expanded data, and it is not the unweighted fit
  free <- fit_e$free_idx
  expect_equal(fit_w$loglik, fit_e$loglik, tolerance = 1e-8)
  expect_equal(unname(fit_w$estimates[free]), unname(fit_e$estimates[free]), tolerance = 1e-5)
  expect_equal(unname(fit_w$std_errors[free]), unname(fit_e$std_errors[free]), tolerance = 1e-5)
  expect_gt(abs(fit_w$loglik - fit_u$loglik), 100)

  # The same with the observations split over two workers
  ctrl_a2 <- define_estimation_control(n_quad_points = 8, num_cores = 2,
                                       adaptive_integration = TRUE, adapt_int_thresh = 0.3)
  fit_w2 <- do.call(.bs_fit, c(list(.bs_stage2(dat, fm, fit1, weights = "w"), dat, ctrl_a2), sc))
  expect_equal(fit_w2$convergence, 0)
  expect_equal(fit_w2$loglik, fit_e$loglik, tolerance = 1e-8)
  expect_equal(unname(fit_w2$estimates[free]), unname(fit_e$estimates[free]), tolerance = 1e-5)
})

test_that("a bootstrap fit with adaptive quadrature is the fit on the expanded sample", {
  skip_on_cran()
  dat <- .bs_data()
  fm <- define_factor_model(n_factors = 1)
  ctrl <- define_estimation_control(n_quad_points = 8, num_cores = 1)
  ctrl_a <- define_estimation_control(n_quad_points = 8, num_cores = 1,
                                      adaptive_integration = TRUE, adapt_int_thresh = 0.3)
  d <- .bs_dir("adaptive"); on.exit(unlink(d, recursive = TRUE), add = TRUE)
  s <- generate_bootstrap_samples(dat, R = 2, dir = d, seed = 42, id_var = "id")
  samples_file <- file.path(d, "bootstrap_samples.rds")
  b <- 1L; w <- s$weights[, b]
  expect_true(any(w == 0) && any(w > 1))

  # Stage 1 of the sample, and its factor scores for every row of the data
  f1 <- readRDS(bootstrap_fit_sample(.bs_stage1(dat, fm), dat, samples_file, b, file.path(d, "stage_1"),
                                     control = ctrl, optimizer = "nlminb", parallel = FALSE, verbose = FALSE))
  expect_equal(f1$convergence, 0)
  sc <- .bs_scores(f1, dat, ctrl)
  expect_equal(nrow(sc$factor_scores), nrow(dat))

  # Stage 2 with adaptive quadrature: the scores are passed for all rows
  fa <- readRDS(bootstrap_fit_sample(.bs_stage2(dat, fm, f1), dat, samples_file, b, file.path(d, "stage_2"),
                                     control = ctrl_a, optimizer = "nlminb", parallel = FALSE, verbose = FALSE,
                                     factor_scores = sc$factor_scores, factor_ses = sc$factor_ses,
                                     factor_vars = sc$factor_vars))
  expect_equal(fa$convergence, 0)

  idx <- rep(seq_len(nrow(dat)), w)
  ex <- dat[idx, ]
  fe <- .bs_fit(.bs_stage2(ex, fm, f1), ex, ctrl_a, factor_scores = sc$factor_scores[idx, , drop = FALSE],
                factor_ses = sc$factor_ses[idx, , drop = FALSE], factor_vars = sc$factor_vars)
  expect_equal(fe$convergence, 0)
  free <- fe$free_idx
  expect_equal(fa$loglik, fe$loglik, tolerance = 1e-8)
  expect_equal(unname(fa$estimates[free]), unname(fe$estimates[free]), tolerance = 1e-5)

  # Scores with another number of rows stop the fit
  expect_error(bootstrap_fit_sample(.bs_stage2(dat, fm, f1), dat, samples_file, 2L, file.path(d, "stage_2"),
                                    control = ctrl_a, optimizer = "nlminb", parallel = FALSE, verbose = FALSE,
                                    factor_scores = sc$factor_scores[1:50, , drop = FALSE],
                                    factor_ses = sc$factor_ses[1:50, , drop = FALSE],
                                    factor_vars = sc$factor_vars),
               "one row per row of `data`")
})
