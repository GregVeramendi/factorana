# Smoke tests for display functions (print, summary, tables)
# These tests verify that display functions run without error

# Helper to create a simple model result for testing display functions
create_test_result <- function() {
  set.seed(123)
  n <- 200

  f <- rnorm(n, 0, 1)
  y1 <- 2.0 + 1.0 * f + rnorm(n, 0, 0.5)
  y2 <- 1.5 + 0.8 * f + rnorm(n, 0, 0.6)

  dat <- data.frame(y1 = y1, y2 = y2, intercept = 1)

  fm <- define_factor_model(n_factors = 1)
  mc1 <- define_model_component("m1", dat, "y1", fm,
                                 covariates = "intercept", model_type = "linear",
                                 loading_normalization = 1)
  mc2 <- define_model_component("m2", dat, "y2", fm,
                                 covariates = "intercept", model_type = "linear",
                                 loading_normalization = NA_real_)

  ms <- define_model_system(components = list(mc1, mc2), factor = fm)
  ctrl <- define_estimation_control(n_quad_points = 8, num_cores = 1)

  result <- estimate_model_rcpp(ms, dat, control = ctrl, parallel = FALSE,
                                 optimizer = "nlminb", verbose = FALSE)
  return(result)
}

test_that("print.factorana_result works without error", {
  result <- create_test_result()

  # Capture output to verify it doesn't error
  output <- capture.output(print(result))

  expect_true(length(output) > 0)
  expect_true(any(grepl("Factor Model Estimation Results", output)))
  expect_true(any(grepl("Convergence", output)))
  expect_true(any(grepl("Log-lik", output)))
})

test_that("summary.factorana_result works without error", {
  result <- create_test_result()

  # Get summary
  s <- summary(result)

  expect_s3_class(s, "summary.factorana_result")
  expect_true(!is.null(s$coefficients))
  expect_true(!is.null(s$loglik))
  expect_true(!is.null(s$convergence))

  # Print summary
  output <- capture.output(print(s))
  expect_true(length(output) > 0)
  expect_true(any(grepl("Factor Model Estimation Results", output)))
})

test_that("print(summary()) works for a coefficient fixed at 0", {
  # A parameter fixed at 0 has estimate 0 and standard error 0, so its z value is NaN and it
  # has no p-value. The summary used to stop on that row.
  set.seed(3)
  n <- 300
  f <- rnorm(n)
  dat <- data.frame(intercept = 1, x = rnorm(n),
                    y1 = f + rnorm(n, 0, 0.5),
                    y2 = 0.8 * f + rnorm(n, 0, 0.5),
                    y3 = 0.6 * f + rnorm(n, 0, 0.5))
  fm <- define_factor_model(n_factors = 1)
  mc <- function(y, norm, cov = "intercept") {
    define_model_component(y, dat, y, fm, covariates = cov, model_type = "linear",
                           loading_normalization = norm)
  }
  m3 <- fix_coefficient(mc("y3", NA_real_, c("intercept", "x")), "x", 0)
  ms <- define_model_system(components = list(mc("y1", 1), mc("y2", NA_real_), m3), factor = fm)
  ctrl <- define_estimation_control(n_quad_points = 8, num_cores = 1)
  result <- estimate_model_rcpp(ms, dat, control = ctrl, parallel = FALSE,
                                optimizer = "nlminb", verbose = FALSE)
  expect_equal(result$convergence, 0)
  expect_equal(unname(result$estimates["y3_x"]), 0)
  expect_equal(unname(result$std_errors["y3_x"]), 0)

  output <- capture.output(print(summary(result)))
  row <- grep("y3_x", output, value = TRUE)
  expect_length(row, 1)
  expect_match(row, "0\\.0000 +0\\.0000 +NaN")
  expect_true(any(grepl("y3_loading_1", output)))
  expect_true(any(grepl("Signif. codes", output)))
})

test_that("components_table returns data.frame", {
  result <- create_test_result()

  tbl <- components_table(result)

  expect_s3_class(tbl, "data.frame")
  expect_s3_class(tbl, "components_table")
  expect_true(ncol(tbl) >= 2)  # At least Parameter column + 1 component
  expect_true("Parameter" %in% names(tbl))

  # Check printing works
  output <- capture.output(print(tbl))
  expect_true(length(output) > 0)
})

test_that("components_to_latex produces valid LaTeX", {
  result <- create_test_result()

  latex <- components_to_latex(result)

  expect_type(latex, "character")
  expect_true(grepl("\\\\begin\\{table\\}", latex))
  expect_true(grepl("\\\\end\\{table\\}", latex))
  expect_true(grepl("\\\\begin\\{tabular\\}", latex))
  expect_true(grepl("\\\\end\\{tabular\\}", latex))
})

test_that("results_table works with multiple models", {
  result1 <- create_test_result()

  # Create slightly different model for comparison
  set.seed(456)
  n <- 200
  f <- rnorm(n, 0, 1)
  y1 <- 2.0 + 1.0 * f + rnorm(n, 0, 0.5)
  y2 <- 1.5 + 0.8 * f + rnorm(n, 0, 0.6)
  dat <- data.frame(y1 = y1, y2 = y2, intercept = 1)

  fm <- define_factor_model(n_factors = 1)
  mc1 <- define_model_component("m1", dat, "y1", fm,
                                 covariates = "intercept", model_type = "linear",
                                 loading_normalization = 1)
  mc2 <- define_model_component("m2", dat, "y2", fm,
                                 covariates = "intercept", model_type = "linear",
                                 loading_normalization = NA_real_)
  ms <- define_model_system(components = list(mc1, mc2), factor = fm)
  ctrl <- define_estimation_control(n_quad_points = 8, num_cores = 1)
  result2 <- estimate_model_rcpp(ms, dat, control = ctrl, parallel = FALSE,
                                  optimizer = "nlminb", verbose = FALSE)

  tbl <- results_table(result1, result2, model_names = c("Model 1", "Model 2"))

  expect_s3_class(tbl, "data.frame")
  expect_s3_class(tbl, "factorana_table")
  expect_true("Model 1" %in% names(tbl))
  expect_true("Model 2" %in% names(tbl))

  # Check printing works
  output <- capture.output(print(tbl))
  expect_true(length(output) > 0)
  expect_true(any(grepl("Factor Model Comparison", output)))
})

test_that("results_to_latex produces valid LaTeX", {
  result1 <- create_test_result()

  latex <- results_to_latex(result1, model_names = c("Baseline"))

  expect_type(latex, "character")
  expect_true(grepl("\\\\begin\\{table\\}", latex))
  expect_true(grepl("\\\\end\\{table\\}", latex))
  expect_true(grepl("\\\\begin\\{tabular\\}", latex))
  expect_true(grepl("\\\\end\\{tabular\\}", latex))
  expect_true(grepl("Baseline", latex))
})

test_that("results_to_latex with custom caption and label", {
  result <- create_test_result()

  latex <- results_to_latex(result,
                            caption = "My Table Caption",
                            label = "tab:my_table")

  expect_true(grepl("\\\\caption\\{My Table Caption\\}", latex))
  expect_true(grepl("\\\\label\\{tab:my_table\\}", latex))
})

test_that("components_table handles different digit settings", {
  result <- create_test_result()

  tbl2 <- components_table(result, digits = 2)
  tbl5 <- components_table(result, digits = 5)

  # Both should work
  expect_s3_class(tbl2, "components_table")
  expect_s3_class(tbl5, "components_table")
})

test_that("results_table handles stars = FALSE", {
  result <- create_test_result()

  tbl <- results_table(result, stars = FALSE)

  expect_s3_class(tbl, "factorana_table")
  # Should still work without significance stars
  output <- capture.output(print(tbl))
  expect_true(length(output) > 0)
})

test_that("results_table handles se_format options", {
  result <- create_test_result()

  tbl_parens <- results_table(result, se_format = "parentheses")
  tbl_brackets <- results_table(result, se_format = "brackets")
  tbl_below <- results_table(result, se_format = "below")

  expect_s3_class(tbl_parens, "factorana_table")
  expect_s3_class(tbl_brackets, "factorana_table")
  expect_s3_class(tbl_below, "factorana_table")
})
