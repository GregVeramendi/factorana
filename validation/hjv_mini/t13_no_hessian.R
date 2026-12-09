# T13: nlminb without any Hessian (use_hessian = "never") against the plain nlminb fit of T11.
# Usage: Rscript t13_no_hessian.R <case> <lib_dir> [cores]     one fit, from the default start values
#        Rscript t13_no_hessian.R summary                      table of results/t13/t13_fits.csv
# Cases: those of T11 (s3a_20000, s3_5000, s1_20000, s5t3_2000). The reference of a case is
# results/t11/<case>_newton.rds, the fit of nlminb with the analytical Hessian.
# <lib_dir> holds a package build at -O2 that has the use_hessian argument (1.8.7 or later).
# The question is where the quasi-Newton run stops, so the script reports the gaps to the reference in
# log-likelihood and in standard errors of the reference, and the evaluation counts. Wall time is recorded
# with the number of cores, and it is comparable with T11 only for a run on 8 cores of an idle machine.
args <- commandArgs(trailingOnly = TRUE); dir.create("results/t13", showWarnings = FALSE, recursive = TRUE)
csv <- "results/t13/t13_fits.csv"
if (args[1] == "summary") {
  x <- read.csv(csv); x <- x[!duplicated(x["case"], fromLast = TRUE), ]
  for (i in seq_len(nrow(x))) with(x[i, ], cat(sprintf(
    "%-10s free %3d, %d cores | conv %d (%s), %4d it (%4d f, %4d g), 0 Hessians, %7.1f s | loglik gap %.2e, est gap max %.2e SE (%s), median %.2e SE, final max |gradient| %.2e\n",
    case, n_free, cores, convergence, message, iterations, fn, gr, wall, loglik_gap, est_gap_max, est_gap_param, est_gap_median, max_gradient)))
  quit(save = "no")
}
case <- args[1]; lib <- args[2]; cores <- if (length(args) >= 3) as.integer(args[3]) else 8L
suppressMessages(library(factorana, lib.loc = lib)); ver <- as.character(packageVersion("factorana", lib.loc = lib))
stopifnot("use_hessian" %in% names(formals(estimate_model_rcpp)))
source("model_r.R")
extra <- list(); ctrl <- define_estimation_control(n_quad_points = 8, num_cores = cores)
if (case == "s1_20000") {
  dat <- read.csv("data/mini_20000.csv"); ms <- build_mini_system(dat, 1)
} else if (case == "s3_5000") {
  dat <- read.csv("data/mini_5000.csv"); ms <- build_mini_system(dat, 3, readRDS("results/r_s1_5000.rds")$fit)
} else if (case == "s3a_20000") {
  dat <- read.csv("data/mini_20000.csv"); ms <- build_mini_system(dat, 3, readRDS("results/r_s1_20000.rds")$fit)
  fs <- readRDS("results/t8big/r_scores_post_20000.rds")
  extra <- list(factor_scores = as.matrix(fs[, c("factor_1", "factor_2", "factor_3")]),
                factor_ses = as.matrix(fs[, c("se_factor_1", "se_factor_2", "se_factor_3")]),
                factor_vars = c(factor_var_1 = 1, factor_var_2 = 1, factor_var_3 = 1))
  ctrl <- define_estimation_control(n_quad_points = 8, num_cores = cores, adaptive_integration = TRUE, adapt_int_thresh = 0.5)
} else if (case == "s5t3_2000") {
  dat <- read.csv("data/mini_2000_t3.csv"); ms <- build_mini_system(dat, 5, readRDS("results/r_s1t3_2000.rds")$fit, ntypes = 3)
} else stop("unknown case ", case)
ref <- readRDS(sprintf("results/t11/%s_newton.rds", case)); stopifnot(ref$convergence == 0)
log <- character(0); t0 <- Sys.time()
fit <- withCallingHandlers(
  do.call(estimate_model_rcpp, c(list(ms, dat, control = ctrl, optimizer = "nlminb", parallel = cores > 1, verbose = TRUE,
                                      use_hessian = "never"), extra)),
  message = function(m) { log <<- c(log, sub("\n$", "", conditionMessage(m))); invokeRestart("muffleMessage") })
wall <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
writeLines(log, sprintf("results/t13/%s_never.log", case)); saveRDS(fit, sprintf("results/t13/%s_never.rds", case))
stopifnot(identical(names(fit$estimates), names(ref$estimates)), identical(fit$free_idx, ref$free_idx))
free <- ref$free_idx; gap <- abs(fit$estimates[free] - ref$estimates[free]) / ref$std_errors[free]
it_lines <- grep("^  Quasi-Newton iteration [0-9]+:", log, value = TRUE)
max_grad <- as.numeric(sub("^.*max \\|gradient\\| = ([0-9.e+-]+),.*$", "\\1", it_lines[length(it_lines)]))
row <- data.frame(case = case, version = ver, cores = cores, n_free = length(free), convergence = fit$convergence,
                  message = fit$quasi_newton$message, loglik = sprintf("%.6f", fit$loglik), ref_loglik = sprintf("%.6f", ref$loglik),
                  loglik_gap = abs(fit$loglik - ref$loglik), est_gap_max = max(gap), est_gap_param = names(gap)[which.max(gap)],
                  est_gap_median = median(gap), max_gradient = max_grad, iterations = fit$iterations,
                  fn = fit$evaluations[["function"]], gr = fit$evaluations[["gradient"]], hessians = fit$hessian_evaluations,
                  wall = round(wall, 1), free_se_all_na = all(is.na(fit$std_errors[free])))
write.table(row, csv, sep = ",", row.names = FALSE, col.names = !file.exists(csv), append = file.exists(csv), qmethod = "double")
cat(sprintf("T13 %s [%s, %d cores]: convergence %d (%s), loglik %.6f (reference %.6f), %d iterations (%d f, %d g), %d Hessians, wall %.1f s, estimate gap max %.2e SE (%s)\n",
            case, ver, cores, fit$convergence, fit$quasi_newton$message, fit$loglik, ref$loglik, fit$iterations,
            fit$evaluations[["function"]], fit$evaluations[["gradient"]], fit$hessian_evaluations, wall, max(gap), names(gap)[which.max(gap)]))
