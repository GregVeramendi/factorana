# T12: a finite-difference Hessian built from the analytical gradient, against the analytical Hessian.
# Usage: Rscript t12_fd_hessian.R <case> <lib_dir> [cores]     one case
#        Rscript t12_fd_hessian.R summary                      table of results/t12/t12_fd.csv
# Cases: those of T11 (t11_qn_timing.R). Each case needs its plain nlminb fit of T11, results/t11/<case>_newton.rds.
# <lib_dir> holds a package build at -O2 (R CMD INSTALL -l <lib_dir>).
#
# One process holds the C++ model for the whole sample. The log-likelihood, the gradient and the analytical Hessian
# are timed there on one core. A finite-difference Hessian needs one gradient per free parameter (forward) or two
# (central), and those gradients run in forked children, <cores> at a time.
#   1. At the T11 estimates: forward and central differences against the analytical Hessian, element by element,
#      and the standard errors each Hessian implies.
#   2. At the default start values: the forward-difference Hessian against the analytical one, and the Newton step.
#   3. nlminb from the default start values with the analytical gradient and the forward-difference Hessian, under
#      the bounds and limits of estimate_model_rcpp(). T11 holds the same run with the analytical Hessian.
args <- commandArgs(trailingOnly = TRUE); dir.create("results/t12", showWarnings = FALSE, recursive = TRUE)
csv <- "results/t12/t12_fd.csv"
if (args[1] == "summary") {
  x <- read.csv(csv); x <- x[!duplicated(x$case, fromLast = TRUE), ]
  for (i in seq_len(nrow(x))) with(x[i, ], {
    cat(sprintf("%-10s free %3d | one core: L %.3f G %.3f H %.3f s, H/G %.1f | forward FD = %d gradients = %.1f s (%.1f x H), wall %.1f s on %d cores\n",
                case, n_free, t_loglik, t_grad, t_hess, t_hess / t_grad, n_free, n_free * t_grad, n_free * t_grad / t_hess, wall_fd_forward, cores))
    cat(sprintf("           at the estimates: forward max scaled error %.2e, SE gap %.2e | central %.2e, SE gap %.2e | analytical SE against the T11 fit %.2e\n",
                hat_fwd_scaled, hat_fwd_se_gap, hat_cen_scaled, hat_cen_se_gap, hat_ana_se_gap))
    cat(sprintf("           at the start values: forward max scaled error %.2e, Newton step gap %.2e\n", x0_fwd_scaled, x0_step_gap))
    cat(sprintf("           nlminb with the forward FD Hessian: conv %d, %d it (%d f, %d g, %d FD Hessians, %s), %.1f s | T11 analytical: %d it (%d f, %d g) | loglik gap %.2e, est gap %.2e SE, SE gap %.2e\n",
                opt_convergence, opt_iter, opt_fn, opt_gr, opt_fd_hessians, opt_message, opt_wall, t11_iter, t11_fn, t11_gr,
                opt_loglik_gap, opt_est_gap_se, opt_se_gap))
  })
  quit(save = "no")
}
case <- args[1]; lib <- args[2]; cores <- if (length(args) >= 3) as.integer(args[3]) else 6L
suppressMessages(library(factorana, lib.loc = lib)); ver <- as.character(packageVersion("factorana", lib.loc = lib))
source("model_r.R")
say <- function(...) { cat(sprintf("[%s] %s %s\n", format(Sys.time(), "%H:%M:%S"), case, sprintf(...))); flush(stdout()) }

# The model of the case, as in t11_qn_timing.R
extra <- NULL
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
} else if (case == "s5t3_2000") {
  dat <- read.csv("data/mini_2000_t3.csv"); ms <- build_mini_system(dat, 5, readRDS("results/r_s1t3_2000.rds")$fit, ntypes = 3)
} else stop("unknown case ", case)

# The T11 fit with the analytical Hessian, and the start values and bounds estimate_model_rcpp() uses
fit <- readRDS(sprintf("results/t11/%s_newton.rds", case)); stopifnot(fit$convergence == 0)
p_hat <- fit$estimates; fi <- as.integer(fit$free_idx); nf <- length(fi); x_hat <- unname(p_hat[fi]); se_fit <- unname(fit$std_errors[fi])
init <- factorana:::initialize_parameters(ms, dat, verbose = FALSE); p0 <- init$init_params
stopifnot(length(p0) == length(p_hat), max(abs(p0[-fi] - p_hat[-fi])) < 1e-12)
meta <- factorana:::build_parameter_metadata(ms)
cons <- factorana:::setup_parameter_constraints(ms, p0, meta, init$factor_variance_fixed, verbose = FALSE)
stopifnot(identical(as.integer(cons$free_idx), fi))
fm_ptr <- initialize_factor_model_cpp(ms, as.matrix(dat), 8L, p0)
if (!is.null(extra)) set_adaptive_quadrature_cpp(fm_ptr, extra$factor_scores, extra$factor_ses, extra$factor_vars, 0.5, 8L, verbose = FALSE)
stopifnot(isTRUE(all.equal(as.numeric(extract_free_params_cpp(fm_ptr, as.numeric(seq_along(p0)))), as.numeric(fi))))
x0 <- unname(p0[fi]); lower <- cons$lower_bounds_free; upper <- cons$upper_bounds_free

ll <- function(x) evaluate_loglik_only_cpp(fm_ptr, x)
gr <- function(x) evaluate_likelihood_cpp(fm_ptr, x, compute_gradient = TRUE, compute_hessian = FALSE)$gradient
unpack <- function(h) { H <- matrix(0, nf, nf); H[lower.tri(H, diag = TRUE)] <- h; H + t(H) - diag(diag(H)) }   # row-wise upper triangle
ha <- function(x) unpack(evaluate_likelihood_cpp(fm_ptr, x, compute_gradient = FALSE, compute_hessian = TRUE)$hessian)

# The harness is at the same points as T11: the log-likelihood at the estimates and at the start values
t11_log <- readLines(sprintf("results/t11/%s_newton.log", case))
ll0_t11 <- as.numeric(sub(".*Initial loglik: +", "", grep("Initial loglik:", t11_log, value = TRUE)[1]))
ll_hat <- ll(x_hat); ll0 <- ll(x0)
say("loglik at the estimates %.6f (T11 %.6f), at the start values %.4f (T11 %.4f)", ll_hat, fit$loglik, ll0, ll0_t11)
stopifnot(abs(ll_hat - fit$loglik) < 1e-5, abs(ll0 - ll0_t11) < 1e-3)

# Finite-difference Hessian of the log-likelihood from the analytical gradient. Column j is the change of the gradient
# along parameter j. The result is the average of that matrix and its transpose.
fd_hess <- function(x, scheme, g0 = NULL) {
  h <- (if (scheme == "forward") sqrt(.Machine$double.eps) else .Machine$double.eps^(1 / 3)) * pmax(1, abs(x))
  if (scheme == "forward" && is.null(g0)) g0 <- gr(x)
  cols <- parallel::mclapply(seq_len(nf), function(j) {
    xp <- x; xp[j] <- x[j] + h[j]
    if (scheme == "forward") return((gr(xp) - g0) / (xp[j] - x[j]))
    xm <- x; xm[j] <- x[j] - h[j]; (gr(xp) - gr(xm)) / (xp[j] - xm[j])
  }, mc.cores = cores)
  ok <- vapply(cols, function(v) is.numeric(v) && length(v) == nf && all(is.finite(v)), logical(1))
  if (!all(ok)) stop("finite-difference gradient failed for columns ", paste(which(!ok), collapse = ", "))
  raw <- do.call(cbind, cols); list(H = (raw + t(raw)) / 2, raw = raw)
}
# Largest element error in units of sqrt(|H_ii H_jj|), largest relative error among the elements that are not tiny,
# and the asymmetry of the raw difference matrix in the same units
cmp <- function(fd, Ha) {
  S <- outer(sqrt(abs(diag(Ha))), sqrt(abs(diag(Ha)))); D <- abs(fd$H - Ha); big <- abs(Ha) > 1e-6 * max(abs(Ha))
  c(scaled = max(D / S), rel_big = max(D[big] / abs(Ha[big])), asym = max(abs(fd$raw - t(fd$raw)) / S))
}
se_of <- function(H) { V <- tryCatch(solve(-H), error = function(e) NULL); if (is.null(V) || any(diag(V) <= 0)) rep(NA_real_, nf) else sqrt(diag(V)) }
med_time <- function(f, reps = 3) median(vapply(seq_len(reps), function(i) system.time(f())[["elapsed"]], numeric(1)))

# 1. At the estimates
t_L <- med_time(function() ll(x_hat)); t_G <- med_time(function() gr(x_hat))
t_H <- system.time(Ha_hat <- ha(x_hat))[["elapsed"]]
say("one core: L %.3f s, G %.3f s, H %.3f s, %d free parameters", t_L, t_G, t_H, nf)
g_hat <- gr(x_hat)
w_fwd <- system.time(fd_hat_f <- fd_hess(x_hat, "forward", g_hat))[["elapsed"]]
w_cen <- system.time(fd_hat_c <- fd_hess(x_hat, "central"))[["elapsed"]]
c_f <- cmp(fd_hat_f, Ha_hat); c_c <- cmp(fd_hat_c, Ha_hat)
se_a <- se_of(Ha_hat); se_f <- se_of(fd_hat_f$H); se_c <- se_of(fd_hat_c$H)
gap <- function(a, b) max(abs(a / b - 1))
say("at the estimates: forward scaled %.2e (relative %.2e, asymmetry %.2e), SE gap %.2e, wall %.1f s", c_f[["scaled"]], c_f[["rel_big"]], c_f[["asym"]], gap(se_f, se_a), w_fwd)
say("at the estimates: central scaled %.2e (relative %.2e, asymmetry %.2e), SE gap %.2e, wall %.1f s", c_c[["scaled"]], c_c[["rel_big"]], c_c[["asym"]], gap(se_c, se_a), w_cen)

# 2. At the start values
Ha_0 <- ha(x0); g_0 <- gr(x0); fd_0 <- fd_hess(x0, "forward", g_0); c_0 <- cmp(fd_0, Ha_0)
step_a <- tryCatch(solve(Ha_0, -g_0), error = function(e) rep(NA_real_, nf)); step_f <- tryCatch(solve(fd_0$H, -g_0), error = function(e) rep(NA_real_, nf))
step_gap <- sqrt(sum((step_f - step_a)^2) / sum(step_a^2))
say("at the start values: forward scaled %.2e (relative %.2e), Newton step gap %.2e", c_0[["scaled"]], c_0[["rel_big"]], step_gap)

# 3. nlminb with the forward-difference Hessian
cnt <- new.env(); cnt$f <- 0L; cnt$g <- 0L; cnt$h <- 0L; cnt$x <- NULL; cnt$gx <- NULL; cnt$hx <- NULL; cnt$H <- NULL
obj <- function(x) { cnt$f <- cnt$f + 1L; -ll(x) }
grd <- function(x) { g <- gr(x); cnt$g <- cnt$g + 1L; cnt$x <- x; cnt$gx <- g
  say("FD run, gradient %d: loglik = %.4f, max |gradient| = %.3e", cnt$g, ll(x), max(abs(g))); -g }
hes <- function(x) { g0 <- if (identical(x, cnt$x)) cnt$gx else gr(x); H <- fd_hess(x, "forward", g0)$H
  cnt$h <- cnt$h + 1L; cnt$hx <- x; cnt$H <- H; -H }
t0 <- Sys.time()
opt <- stats::nlminb(start = x0, objective = obj, gradient = grd, hessian = hes, lower = lower, upper = upper,
                     control = list(trace = 0, eval.max = 5000, iter.max = 10000))
opt_wall <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
H_opt <- if (identical(opt$par, cnt$hx)) cnt$H else fd_hess(opt$par, "forward")$H
se_opt <- se_of(H_opt)
say("FD run: convergence %d (%s), %d iterations, %d f, %d g, %d FD Hessians, %.1f s", opt$convergence, opt$message, opt$iterations,
    opt$evaluations[["function"]], opt$evaluations[["gradient"]], cnt$h, opt_wall)

row <- data.frame(case = case, version = ver, cores = cores, n_free = nf, t_loglik = t_L, t_grad = t_G, t_hess = t_H,
                  wall_fd_forward = w_fwd, wall_fd_central = w_cen,
                  hat_fwd_scaled = c_f[["scaled"]], hat_fwd_rel = c_f[["rel_big"]], hat_fwd_asym = c_f[["asym"]], hat_fwd_se_gap = gap(se_f, se_a),
                  hat_cen_scaled = c_c[["scaled"]], hat_cen_rel = c_c[["rel_big"]], hat_cen_asym = c_c[["asym"]], hat_cen_se_gap = gap(se_c, se_a),
                  hat_ana_se_gap = gap(se_a, se_fit),
                  x0_fwd_scaled = c_0[["scaled"]], x0_fwd_rel = c_0[["rel_big"]], x0_step_gap = step_gap,
                  opt_convergence = opt$convergence, opt_message = opt$message, opt_iter = opt$iterations,
                  opt_fn = opt$evaluations[["function"]], opt_gr = opt$evaluations[["gradient"]], opt_fd_hessians = cnt$h, opt_wall = opt_wall,
                  opt_loglik_gap = abs(-opt$objective - fit$loglik), opt_est_gap_se = max(abs(opt$par - x_hat) / se_fit), opt_se_gap = gap(se_opt, se_fit),
                  t11_iter = fit$iterations, t11_fn = fit$evaluations[["function"]], t11_gr = fit$evaluations[["gradient"]])
write.table(row, csv, sep = ",", row.names = FALSE, col.names = !file.exists(csv), append = file.exists(csv), qmethod = "double")
saveRDS(list(row = row, opt = opt, se_a = se_a, se_f = se_f, se_c = se_c, se_opt = se_opt, se_fit = se_fit, x_hat = x_hat, x0 = x0),
        sprintf("results/t12/%s.rds", case))
cat(sprintf("T12 %s [%s, %d cores]: FD run convergence %d, %d iterations (T11 %d), loglik gap %.2e, est gap %.2e SE, SE gap %.2e\n",
            case, ver, cores, opt$convergence, opt$iterations, fit$iterations, row$opt_loglik_gap, row$opt_est_gap_se, row$opt_se_gap))
