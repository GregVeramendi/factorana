# T14: the simulation of bootstrap samples on the mini model with types, parameters held fixed.
# Usage: Rscript t14_bootstrap_simulation.R <N> <T> <R> [explore]
# Model and parameters are those of T10 (the legacy typed estimates). Each of R bootstrap samples is simulated with
# bootstrap_simulate_sample(), which draws the simulated units from the rows of the sample. Checks and measurements:
#   1. the factor, type and shock columns are identical in the simulation of the full sample and of a sample
#   2. across samples, the standard deviation of simulated averages at n = 1, 4, 16 and 64 times N units
args <- commandArgs(trailingOnly = TRUE); N <- as.integer(args[1]); T <- as.integer(args[2]); R <- as.integer(args[3])
explore <- length(args) >= 4 && args[4] == "explore"
suppressMessages(pkgload::load_all("../../factorana_R", compile = FALSE, quiet = TRUE))
source("model_r.R")
W <- sprintf("results/legacy_s4t%d_%d", T, N)
dat <- read.csv(sprintf("data/mini_%d_t%d.csv", N, T))

# ---- model and parameters, as in t10_sim_compare.R ----
ms1 <- build_mini_system(dat, 1, ntypes = T)
p1 <- initialize_parameters(ms1, dat, verbose = FALSE)$init_params
fake <- structure(list(model_system = ms1, estimates = p1, std_errors = p1 * 0), class = "factorana_result")
ms <- suppressMessages(build_mini_system(dat, 5, previous = fake, ntypes = T))
cn <- vapply(ms$components, function(c) c$name, "")
endo <- list(g_swe10 = "HS_track", g_sports10 = "HS_track", g_gpahs = "HS_track",
             HS_track = c("advmath", "adveng"), wage1 = "HS_track", wage2 = "HS_track")
for (nm in c("apply", "application", "Dswesat", "swesat", "enroll", "switch_major", "grad1", "grad2", "grad3"))
  endo[[nm]] <- c("advmath", "adveng", "HS_track")
for (nm in names(endo)) ms$components[[match(nm, cn)]]$endogenous <- endo[[nm]]
vl <- read.table(file.path(W, "fullmodel_par_varlist.txt"), col.names = c("idx", "model", "variable"))
fp <- read.table(file.path(W, "fullmodel_par.txt"), col.names = c("idx", "estimate", "se"))
leg <- merge(vl, fp, by = "idx")
p0 <- initialize_parameters(ms, dat, verbose = FALSE)$init_params
tab <- as.data.frame(legacy_param_table(ms, p0, type_intercept_name = "intercept"))
key <- function(d) { k <- paste(d$model, d$variable); paste(k, ave(seq_along(k), k, FUN = seq_along)) }
m <- match(key(tab), key(leg))
stopifnot(!anyNA(m))
params <- p0
val <- leg$estimate[m]
is_fv <- grepl("^factor_var_", tab$parameter)
val[is_fv] <- val[is_fv]^2
ok <- tab$parameter %in% names(params)
params[tab$parameter[ok]] <- val[ok]
cat(sprintf("factorana %s, N = %d base rows, %d types, %d components, %d parameters, R = %d samples\n",
            format(packageVersion("factorana")), nrow(dat), T, length(cn), length(params), R))

SEED <- 20261208
sim_args <- list(seed = SEED, layout = "legacy", index_var = "id", params = params,
                 component_order = c("advmath", "adveng", "HS_track"))
smp <- generate_bootstrap_samples(dat, R = R, seed = 14, id_var = "id")

if (explore) {
  L <- do.call(simulate_factor_model, c(list(ms, dat, n = 20000, detail = FALSE), sim_args))
  print(names(L))
  for (v in c("sim_HS_track", "sim_apply", "sim_enroll", "sim_TypeProb", "sim_switch_major"))
    if (v %in% names(L)) { cat(v, ":"); print(round(prop.table(table(L[[v]], useNA = "ifany")), 4)) }
  quit(save = "no")
}

# ---- 1. common random numbers ----
full <- do.call(simulate_factor_model, c(list(ms, dat, n = 20000, detail = TRUE), sim_args))
b <- lapply(1:2, function(k) do.call(bootstrap_simulate_sample, c(list(ms, dat, smp, k, n = 20000, detail = TRUE), sim_args)))
draws <- grep("^sim_fac|^sim_type|_eps", names(full), value = TRUE)
same <- function(a, bb) vapply(draws, function(v) identical(a[[v]], bb[[v]]), TRUE)
cat(sprintf("\n1. Draw columns (factors, types, shocks): %d. Identical in the full sample and sample 1: %d. In samples 1 and 2: %d.\n",
            length(draws), sum(same(full, b[[1]])), sum(same(b[[1]], b[[2]]))))
cat(sprintf("   Units of sample 1 drawn from a row with frequency 0: %d of 20000. Units with the same row as in the full sample: %.4f.\n",
            sum(smp$weights[match(b[[1]]$id, dat$id), 1] == 0), mean(b[[1]]$id == full$id)))
out_cols <- setdiff(grep("^sim_", names(full), value = TRUE), c(draws, grep("_miss$|_prob|_V", names(full), value = TRUE)))
moved <- vapply(out_cols, function(v) mean(!mapply(identical, full[[v]], b[[1]][[v]])), 0)
cat(sprintf("   Outcome columns: %d. Share of units whose outcome differs between the full sample and sample 1: %.3f to %.3f.\n",
            length(out_cols), min(moved), max(moved)))

# ---- 2. spread of simulated averages across samples ----
stats_of <- function(L) {
  tr <- L$sim_HS_track
  c(track4 = mean(tr == 4), apply = mean(L$sim_apply == 1), wage1 = mean(L$sim_wage1),
    wage1_track4 = mean(L$sim_wage1[tr == 4]), wage1_track4_type1 = mean(L$sim_wage1[tr == 4 & L$sim_TypeProb == 1]),
    share_track4_type1 = mean(tr == 4 & L$sim_TypeProb == 1))
}
res <- list()
for (k in c(1, 4, 16, 64)) {
  n <- k * N
  t0 <- Sys.time()
  S <- t(vapply(seq_len(R), function(bb)
    stats_of(do.call(bootstrap_simulate_sample, c(list(ms, dat, smp, bb, n = n, detail = FALSE), sim_args))), numeric(6)))
  plain <- stats_of(do.call(simulate_factor_model, c(list(ms, dat, n = n, detail = FALSE), sim_args)))
  res[[as.character(k)]] <- data.frame(n_over_N = k, statistic = colnames(S), full_sample = plain,
                                       mean_over_samples = colMeans(S), sd_over_samples = apply(S, 2, sd))
  cat(sprintf("   n = %2d N done in %.0f s\n", k, as.numeric(difftime(Sys.time(), t0, units = "secs"))))
}
res <- do.call(rbind, res); rownames(res) <- NULL
ref <- res[res$n_over_N == 64, c("statistic", "sd_over_samples")]
res$sd_ratio_to_64N <- res$sd_over_samples / ref$sd_over_samples[match(res$statistic, ref$statistic)]
dir.create("results/t14", showWarnings = FALSE)
write.csv(res, "results/t14/t14_bootstrap_simulation.csv", row.names = FALSE)
cat("\n2. Parameters fixed. A simulation without weights is the same table in every sample (standard deviation 0).\n")
print(format(res, digits = 4), row.names = FALSE)
