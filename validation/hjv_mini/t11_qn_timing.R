# T11: nlminb with a quasi-Newton first phase (quasi_newton_start = TRUE) against nlminb on its own.
# Usage: Rscript t11_qn_timing.R <case> <newton|qn> <lib_dir> [cores]     one fit, from the default start values
#        Rscript t11_qn_timing.R summary                                 table of results/t11/t11_fits.csv
# Cases: s1_20000   measurement system, N = 20,000, full quadrature
#        s3_5000    education stage (stage 1 fixed), N = 5,000, full quadrature
#        s3a_20000  education stage, N = 20,000, adaptive quadrature (posterior scores, threshold 0.5)
#        s5t3_2000  education and labor market jointly with 3 latent types (stage 1 fixed), N = 2,000, full quadrature
# <lib_dir> holds a package build at -O2 (R CMD INSTALL -l <lib_dir>). Each fit runs with verbose = TRUE, as the
# production runs do, and the wall time covers the whole call: benchmark, optimization and standard errors.
args <- commandArgs(trailingOnly = TRUE); dir.create("results/t11", showWarnings = FALSE, recursive = TRUE)
csv <- "results/t11/t11_fits.csv"
if (args[1] == "summary") {
  x <- read.csv(csv); x <- x[!duplicated(x[c("case", "mode")], fromLast = TRUE), ]
  for (cs in unique(x$case)) {
    a <- x[x$case == cs & x$mode == "newton", ]; b <- x[x$case == cs & x$mode == "qn", ]
    if (nrow(a) != 1 || nrow(b) != 1) next
    fa <- readRDS(sprintf("results/t11/%s_newton.rds", cs)); fb <- readRDS(sprintf("results/t11/%s_qn.rds", cs))
    free <- fa$free_idx; gap <- max(abs(fa$estimates[free] - fb$estimates[free]) / fa$std_errors[free])
    se_gap <- max(abs(fb$std_errors[free] / fa$std_errors[free] - 1))
    cat(sprintf("%-10s free %3d | L %.3f G %.3f H %.3f s | newton: conv %d, %2d it, %2d Hessians, %7.1f s | qn start: conv %d, %4d qn it (%4d f, %4d g, %6.1f s, %s), %d Newton it, %d Hessians, %7.1f s | loglik gap %.2e, est gap %.2e SE, SE gap %.2e\n",
                cs, a$n_free, a$t_loglik, a$t_grad, a$t_hess, a$convergence, a$newton_iter, a$hessians, a$wall,
                b$convergence, b$qn_iter, b$qn_fn, b$qn_gr, b$qn_secs, b$qn_message, b$newton_iter, b$hessians, b$wall,
                abs(a$loglik - b$loglik), gap, se_gap))
  }
  quit(save = "no")
}
case <- args[1]; mode <- args[2]; lib <- args[3]; cores <- if (length(args) >= 4) as.integer(args[4]) else 8L
stopifnot(mode %in% c("newton", "qn"))
suppressMessages(library(factorana, lib.loc = lib)); ver <- as.character(packageVersion("factorana", lib.loc = lib))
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
log <- character(0); t0 <- Sys.time()
fit <- withCallingHandlers(
  do.call(estimate_model_rcpp, c(list(ms, dat, control = ctrl, optimizer = "nlminb", parallel = cores > 1, verbose = TRUE,
                                      quasi_newton_start = mode == "qn"), extra)),
  message = function(m) { log <<- c(log, sub("\n$", "", conditionMessage(m))); invokeRestart("muffleMessage") })
wall <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
writeLines(log, sprintf("results/t11/%s_%s.log", case, mode)); saveRDS(fit, sprintf("results/t11/%s_%s.rds", case, mode))
sec <- function(pattern) { l <- grep(pattern, log, value = TRUE); if (length(l)) as.numeric(sub("^[^0-9]*([0-9.]+) sec.*$", "\\1", l[1])) else NA_real_ }
qn <- fit$quasi_newton; nz <- function(v) if (is.null(v)) NA else v
row <- data.frame(case = case, mode = mode, version = ver, cores = cores, n_free = length(fit$free_idx),
                  convergence = fit$convergence, loglik = sprintf("%.6f", fit$loglik), wall = round(wall, 1),
                  optimization_time = round(fit$optimization_time, 1),
                  t_loglik = sec("^  Log-likelihood: "), t_grad = sec("^  Gradient: "), t_hess = sec("^  Hessian: +[0-9]"),
                  qn_iter = nz(qn$iterations), qn_fn = nz(qn$evaluations[["function"]]), qn_gr = nz(qn$evaluations[["gradient"]]),
                  qn_secs = round(nz(qn$seconds), 1), qn_message = nz(qn$message), qn_loglik = if (is.null(qn)) NA else sprintf("%.6f", qn$loglik),
                  newton_iter = fit$iterations, newton_fn = fit$evaluations[["function"]], newton_gr = fit$evaluations[["gradient"]],
                  hessians = fit$hessian_evaluations)
write.table(row, csv, sep = ",", row.names = FALSE, col.names = !file.exists(csv), append = file.exists(csv), qmethod = "double")
cat(sprintf("T11 %s %s [%s, %d cores]: convergence %d, loglik %.6f, wall %.1f s, Hessians %d, Newton iterations %d%s\n", case, mode, ver, cores,
            fit$convergence, fit$loglik, wall, fit$hessian_evaluations, fit$iterations,
            if (is.null(qn)) "" else sprintf(", quasi-Newton %d iterations in %.1f s (%s)", qn$iterations, qn$seconds, qn$message)))
