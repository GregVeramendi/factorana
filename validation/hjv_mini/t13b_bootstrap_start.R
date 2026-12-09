# T13b: a bootstrap sample started at the full-sample estimates, with and without the Hessian.
# Usage: Rscript t13b_bootstrap_start.R <case> <lib_dir> <cores> <first sample> <last sample>
#        Rscript t13b_bootstrap_start.R summary
# Cases: s3a_20000, s3_5000, s1_5000, s1_20000, s5t3_2000 (the systems of T11, and the measurement system at N = 5,000).
# For each sample the script calls bootstrap_fit_sample() twice from the same start (the full-sample estimates):
# use_hessian = "always" (the reference) and use_hessian = "never". It reports the counts of both and the gap of
# the second to the first in log-likelihood and in standard errors of the first.
# Simplification: the earlier stage and the factor scores are those of the full sample in both fits. A production
# bootstrap takes them from the sample's own earlier fits.
# <lib_dir> holds a package build at -O2 of 1.8.7 or later (use_hessian, and weights under adaptive quadrature).
args <- commandArgs(trailingOnly = TRUE); dir.create("results/t13", showWarnings = FALSE, recursive = TRUE)
csv <- "results/t13/t13b_bootstrap_start.csv"
if (args[1] == "summary") {
  x <- read.csv(csv); x <- x[!duplicated(x[c("case", "sample")], fromLast = TRUE), ]
  for (i in seq_len(nrow(x))) with(x[i, ], cat(sprintf(
    "%-10s sample %d, %d cores | always: conv %d, %2d it (%2d f, %2d g), %2d Hessians, %6.1f s | never: conv %d (%s), %3d it (%3d f, %3d g), %6.1f s | loglik gap %.2e, est gap max %.2e SE, median %.2e SE | start to optimum: max %.2f SE, median %.2f SE\n",
    case, sample, cores, a_conv, a_iter, a_fn, a_gr, a_hess, a_wall, n_conv, n_message, n_iter, n_fn, n_gr, n_wall,
    loglik_gap, est_gap_max, est_gap_median, start_dist_max, start_dist_median)))
  quit(save = "no")
}
case <- args[1]; lib <- args[2]; cores <- as.integer(args[3]); first <- as.integer(args[4]); last <- as.integer(args[5])
suppressMessages(library(factorana, lib.loc = lib)); ver <- as.character(packageVersion("factorana", lib.loc = lib))
stopifnot(packageVersion("factorana", lib.loc = lib) >= "1.8.7")
source("model_r.R")
extra <- list(); ctrl <- define_estimation_control(n_quad_points = 8, num_cores = cores)
if (case == "s1_20000") {
  dat <- read.csv("data/mini_20000.csv"); ms <- build_mini_system(dat, 1); full <- readRDS("results/t11/s1_20000_newton.rds")
} else if (case == "s1_5000") {
  dat <- read.csv("data/mini_5000.csv"); ms <- build_mini_system(dat, 1); full <- readRDS("results/r_s1_5000.rds")$fit
} else if (case == "s3_5000") {
  dat <- read.csv("data/mini_5000.csv"); ms <- build_mini_system(dat, 3, readRDS("results/r_s1_5000.rds")$fit)
  full <- readRDS("results/t11/s3_5000_newton.rds")
} else if (case == "s3a_20000") {
  dat <- read.csv("data/mini_20000.csv"); ms <- build_mini_system(dat, 3, readRDS("results/r_s1_20000.rds")$fit)
  fs <- readRDS("results/t8big/r_scores_post_20000.rds")
  extra <- list(factor_scores = as.matrix(fs[, c("factor_1", "factor_2", "factor_3")]),
                factor_ses = as.matrix(fs[, c("se_factor_1", "se_factor_2", "se_factor_3")]),
                factor_vars = c(factor_var_1 = 1, factor_var_2 = 1, factor_var_3 = 1))
  ctrl <- define_estimation_control(n_quad_points = 8, num_cores = cores, adaptive_integration = TRUE, adapt_int_thresh = 0.5)
  full <- readRDS("results/t11/s3a_20000_newton.rds")
} else if (case == "s5t3_2000") {
  dat <- read.csv("data/mini_2000_t3.csv"); ms <- build_mini_system(dat, 5, readRDS("results/r_s1t3_2000.rds")$fit, ntypes = 3)
  full <- readRDS("results/t11/s5t3_2000_newton.rds")
} else stop("unknown case ", case)
stopifnot(full$convergence == 0)
# The same samples for every call of a case: sample b of 20 draws with seed 13
samples <- generate_bootstrap_samples(dat, R = 20, seed = 13)
one <- function(b, mode) {
  d <- file.path("results/t13", sprintf("boot_%s_%s", case, mode))
  t0 <- Sys.time()
  f <- do.call(bootstrap_fit_sample, c(list(ms, dat, samples, b, d, control = ctrl, optimizer = "nlminb",
                                            init_params = full$estimates, parallel = cores > 1, verbose = FALSE,
                                            use_hessian = mode, overwrite = TRUE), extra))
  list(fit = readRDS(f), wall = as.numeric(difftime(Sys.time(), t0, units = "secs")))
}
for (b in first:last) {
  a <- one(b, "always"); n <- one(b, "never")
  stopifnot(identical(names(a$fit$estimates), names(n$fit$estimates)), identical(a$fit$free_idx, n$fit$free_idx))
  free <- a$fit$free_idx; se <- a$fit$std_errors[free]
  gap <- abs(n$fit$estimates[free] - a$fit$estimates[free]) / se
  start <- abs(full$estimates[names(a$fit$estimates)][free] - a$fit$estimates[free]) / se
  row <- data.frame(case = case, version = ver, cores = cores, sample = b, n_free = length(free),
                    a_conv = a$fit$convergence, a_iter = a$fit$iterations, a_fn = a$fit$evaluations[["function"]],
                    a_gr = a$fit$evaluations[["gradient"]], a_hess = a$fit$hessian_evaluations, a_wall = round(a$wall, 1),
                    a_loglik = sprintf("%.6f", a$fit$loglik),
                    n_conv = n$fit$convergence, n_message = n$fit$quasi_newton$message, n_iter = n$fit$iterations,
                    n_fn = n$fit$evaluations[["function"]], n_gr = n$fit$evaluations[["gradient"]],
                    n_hess = n$fit$hessian_evaluations, n_wall = round(n$wall, 1), n_loglik = sprintf("%.6f", n$fit$loglik),
                    loglik_gap = abs(n$fit$loglik - a$fit$loglik), est_gap_max = max(gap), est_gap_param = names(gap)[which.max(gap)],
                    est_gap_median = median(gap), start_dist_max = max(start), start_dist_median = median(start))
  write.table(row, csv, sep = ",", row.names = FALSE, col.names = !file.exists(csv), append = file.exists(csv), qmethod = "double")
  cat(sprintf("T13b %s sample %d [%s, %d cores]: always conv %d, %d it, %d Hessians, %.1f s | never conv %d (%s), %d it (%d f, %d g), %.1f s | loglik gap %.2e, est gap max %.2e SE (%s)\n",
              case, b, ver, cores, row$a_conv, row$a_iter, row$a_hess, row$a_wall, row$n_conv, row$n_message, row$n_iter,
              row$n_fn, row$n_gr, row$n_wall, row$loglik_gap, row$est_gap_max, row$est_gap_param))
}
