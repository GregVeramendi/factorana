# Mini-HJV validation: working notes

## Legacy build on macOS (done)
- Toolchain: Homebrew ROOT 6.40.04, Ipopt 3.14.20 with bundled MUMPS 5.6.2, Open MPI 5.0.11, Apple clang 17.
- Patches: see `legacy_build/PATCHES.md`. Build: `legacy_build/build.sh`, then `legacy_build/build_prob.sh prob_x.cc [mpi]`.

## Tiny check (1 factor, 3 linear measures, N = 2000), `tiny/`
- Under the HJV identification (factor variance fixed at 1, loadings free), legacy and R agree on every
  estimate and SE to the six printed decimals (`tiny/results2/`).
- Legacy objective = R negative log-likelihood minus N * n_factors * 0.5 * log(pi):
  7905.682566 - 6760.952680 = 1144.7299 = 2000 * 0.5723649. Legacy does not divide the Gauss-Hermite
  weights by sqrt(pi). T1 adds this constant back before comparing log-likelihoods.
- Fixing both the factor variance and an anchor loading (`tiny/results/`) gave a singular Hessian in legacy
  (`TDecompLU: matrix is singular`) and SEs of 40 to 70. Legacy fixes the factor SD at 1 by default, so
  passing a `norm` of 1 for a loading over-identifies the model. Use free loadings with legacy.
- `define_model_component()` warns when the intercept column is not named `intercept`. Name it `intercept`.

## Legacy pitfall: `LastModel_*` calls after a skipped `AddModel`
- With `stage = 1`, `AddModel` returns without adding any outcome model, but `LastModel_FixParamValue()` still
  binds to `models.back()`, which is then the last measurement model. In the first Stage 1 run this fixed
  `stresstol_x2` at 0 (the call was written for `HS_track`), costing 1.25 log-likelihood units and moving
  f2-related estimates by up to 1.2 SE. For a non-logit model the `choice` argument is ignored, so there was
  no error. Guard such calls with `if (STAGE > 1)`. `prob_hjv.cc` avoids this by chance: its fixed variable
  is not a regressor of the last measurement model.

## T2, Stage 1 (measurement system), N = 2000, 8 cores both sides: PASS
- 96 of 96 free parameters paired by exact name. Max |estimate gap| = 1.2e-8 (`g_gpahs_intercept`),
  max |gap|/SE = 4e-7, max |SE ratio - 1| = 3.8e-7. Log-likelihood gap after the sqrt(pi) constant = 9e-12.
- Legacy: 35 Ipopt iterations, 56 s on 8 MPI ranks. R: 13 nlminb iterations, 178 s on 8 cores.
  Timing is indicative only: another R test session was running at the same time. T7 measures this properly.

## Pipeline difference: what is in the likelihood when a later outcome group is estimated
- Legacy `Est_outcomes` estimates group g with the measurement models (fixed) and group g only. Earlier outcome
  groups are ignored (`SetIgnoreMod`), so the labor-market group is estimated without the education models.
- `estimate_hjv.R` Stage 4 passes `previous_stage = stage3_result`, so the education components stay in the
  likelihood (fixed) when the labor-market equations are estimated. The factor posterior per person then also
  uses the education outcomes. Both are consistent under the model; the R version uses more information.
- For the comparison, R stage 4 fixes stage 1 only (`run_r.R 4 N 8 1`, file `r_s4_N`), which mirrors legacy.
  `run_r.R 4 N 8 3` (file `r_s4p3_N`) is the `estimate_hjv.R` version. The choice for the re-estimation is the
  user's; see the report.

## T3, education stage (R stage 3 vs legacy group 1), N = 2000: PASS
- 272 parameters paired (96 measurement fixed at identical values + 176 education). Max |estimate gap| = 1.2e-8,
  max |gap|/SE = 4e-7, max |SE ratio - 1| = 3.8e-7, log-likelihood gap after the constant = 1.8e-7.
- Legacy group 1: 11 Ipopt iterations; both groups 69 s on 8 ranks. R stage 3: 6 nlminb iterations, 285 s on 8 cores.

## R package bug found by T3: previous_stage cannot be chained twice
- `define_model_system(previous_stage = )` writes `variance_fixed` and `variance_value` into the factor model it
  stores in the returned system (define_model_system.R lines 272-292). A later call that passes that fit as
  `previous_stage` fails the `identical(prev_ms$factor, factor)` check with "Factor model in previous_stage must
  be identical to current factor model". `estimate_hjv.R` Stage 4 (`previous_stage = stage3_result`) hits this.
- `variance_value` was `c(factor_var_1 = 1)` for a 3-factor model, so the stored value covers one factor only.
- Not fixed here (no package changes in the validation). Workaround used: R stage 4 fixes stage 1 only.

## T3, labor-market stage (R stage 4 with stage 1 fixed vs legacy group 2), N = 2000: PASS
- 114 parameters paired (96 measurement + 18 labor). Max |estimate gap| = 1.2e-8, max |gap|/SE = 4e-7,
  max |SE ratio - 1| = 5.7e-7, log-likelihood gap after the constant = 3.7e-8.
- Legacy group 2: 14 Ipopt iterations. R stage 4: 6 nlminb iterations, 24 s on 8 cores.

## T1 (likelihood, gradient, Hessian at the true parameters, N = 2000), first run
- Log-likelihood: R -53079.9842913558, legacy -53079.9842913557 after the constant; gap 3.8e-11, relative 7e-16.
- Gradient and Hessian: all 194 education and labor parameters agree to about 1e-15 relative (median 2.5e-15),
  including all sigma, loading and beta entries. For the 96 measurement parameters legacy stage 0 returned
  exact zeros, so TestCode did not compute derivatives for group-0 models. Being resolved (see below).
- Timing at N = 2000, single core: legacy likelihood 1.59 s, gradient 2.42 s, Hessian 49.7 s;
  R likelihood + gradient + Hessian 523 s in one call (the per-call split is in T7).
- Legacy stage 5 (PredictFactors) aborts under MPI with MPI_ERR_TRUNCATE; it is run serially instead.

## T5, leg R (R posterior-mode scores fed to both integrators), N = 2000
- Same scores, two integrators: 272 parameters paired, max |estimate gap|/SE = 0.42 (`swesat_loading_3`), SE ratios
  within 2 percent. FAIL against the 0.01 SE criterion: the integrators are not the same given the same scores.
- Cause, from the scores alone: the point-count rules differ for 653 of 2000 observations (32.6 percent). Both use
  1 + 2 floor(SE/SD/0.5). R then sends any factor with SE > SD to 8 points centered at the prior mean (955 factor-
  observations here), while legacy keeps 5 importance-sampling points centered at the score, and its observation-
  level fallback (mean SE/SD > 1.5) fired for nobody. Mean points per observation: R 37.8, legacy 20.2 (full: 512).
- Against full quadrature (176 education parameters): R adaptive mean |gap|/SE 0.20, max 1.07; legacy adaptive
  mean 0.25, max 1.15. So adaptive integration at max 8 points moves estimates by about a fifth of an SE on average.
- Speed: legacy adaptive 3 s (9 iterations, 8 ranks); R adaptive 23 s (8 cores). Full quadrature: 69 s and 285 s.
- The reported log-likelihoods differ by 3487 because R's importance weight carries the SE/sigma jacobian.

## T4 note: legacy `SetIncludePriorFactorScore()` path is not usable
- The legacy ML score run finished 2000 observations in 2 s (serial). With `SetIncludePriorFactorScore()` the run
  produced 3 observations in 10 minutes and was stopped. HJV never used this option (`includePriorFactorScore = 0`
  everywhere), so the T4 "legacy with prior vs R" criterion cannot be evaluated. T4 compares legacy ML scores with
  R posterior-mode scores, both against the true factors.

## T6 scope (change from the plan)
- The plan said 20 replications at N = 5000. R's stage 1 and full-quadrature education stage take 3 to 4 minutes each
  at N = 2000 on 8 cores, so N = 5000 would need about 9 hours. T6 runs 20 replications at N = 2001 (about 3 minutes
  each) with the full-quadrature reference and stage 1 estimated by legacy only; T2 and T3 showed the two codes
  reach the same optimum to 1e-8, so R's factor scores are computed from the legacy stage-1 values placed in an R
  fit object. N = 5000 can follow if the N = 2001 results are close calls.

## T1a (measurement-only build), N = 2000: PASS. T1 complete.
- 96 free parameters. Log-likelihood gap 1.1e-10 (rel 3e-15); gradient max |g_R + g_L| = 7e-13 (rel 7e-14);
  Hessian max |H_R + H_L| = 3.5e-11 (rel 8e-12). With T1b (194 outcome parameters at 1e-15), the likelihood,
  gradient and Hessian code agree for every parameter type.

## T4, factor scores, N = 2000
- Legacy ML scores and R posterior-mode scores differ for 97 percent of people by more than 0.01; mean |diff|
  0.31, 0.24, 0.50 by factor; max 3.0, 2.2, 4.3. RMSE against the true factors: legacy ML 0.65, 0.58, 0.92;
  R posterior mode 0.39, 0.47, 0.57. The R scores are closer to the truth on every factor.
- Legacy SEs average 0.33, 0.53, 0.49 against R observation-only SEs of 0.55, 0.56, 0.86. The legacy SE is shrunk by
  factors of 0.8 until the likelihood ratio at +/- SE is at most 1, so it is not the inverse-Hessian SE.

## T5, leg L (legacy ML scores fed to both integrators), N = 2000
- Given the same scores, R adaptive and legacy adaptive are identical: all 176 education estimates agree to 1e-8.
  No legacy SE reaches 1, so neither fallback fires. Legacy SEs are below 0.5 for 99.9, 59 and 77 percent of people
  on factors 1 to 3, giving one point there and three points otherwise: 3.0 points per person on average against 512.
  For the 206 people (10 percent) with neither cognitive nor leadership measures the legacy SEs average 0.42, 0.62,
  0.51 while R's observation-only SEs average 1.14, 0.78, 1.56: the legacy 0.8-shrink guard makes weakly measured
  factors look precise, and the adaptive rule then integrates them with a single point.
  Combined with leg R, the only integrator difference is the fallback rule.
- Against full quadrature, the legacy production combination (ML scores, adaptive) moves the education estimates by
  0.49 SE on average and up to 4.45 SE (`swesat_loading_1`). With R posterior-mode scores the adaptive fits move by
  0.20 to 0.25 SE on average and at most 1.15 SE. Adaptive integration with 1 point is plug-in estimation.

## T7, legacy per-evaluation timing (single core, full 28-component system at the truth, 8 quadrature points)
- N = 2000: likelihood 1.59 s, likelihood + gradient 2.43 s, likelihood + gradient + Hessian 49.2 s (3 repeats, spread 0.03 s).
- N = 5000: 3.97 s, 6.07 s, 122.8 s. Linear in N. The Hessian dominates: about 20 times the gradient call.
- R per-evaluation timings, convergence timings, scaling and memory: pending (T7 still running).

## T7, R per-evaluation timing (single core, same system, same point), N = 5000, one repeat
- R: likelihood 12.9 s, likelihood + gradient 29.2 s, likelihood + gradient + Hessian 1313 s (290 free parameters).
- Legacy at N = 5000: 4.0 s, 6.1 s, 122.8 s. Ratios R / legacy: 3.2, 4.8 and 10.7.
- The first R N = 2000 line in t7_run.log (all zeros) is a timing-script bug (promise evaluated once); the N = 2000
  rerun with the corrected script runs after the other T7 steps.

## T7, time to convergence, N = 5000, 8 cores (machine otherwise idle)
- Legacy stage 1: 131 s, 38 Ipopt iterations. Legacy stage 2 (education then labor groups): 118 s, 8 + 13 iterations.
- R stage 1: 368 s, 12 nlminb iterations (2.8 times legacy). R education stage: pending.
- R education stage, N = 5000, 8 cores: 674 s, 6 nlminb iterations, against legacy's 118 s for both outcome groups
  (5.7 times). T2 and T3 repeated at N = 5000: pass (estimates to 7e-9, SEs to 5e-7, log-likelihood to 4e-7).
- Scaling, stage 1, N = 2000: legacy 394 s on 1 rank against 56 s on 8 ranks (7.0 times). R: pending.

## R package fix (November 1, 2026): previous_stage chaining
- `define_model_system()` now compares factor models through `.factor_spec()`, which drops the bookkeeping fields
  `variance_fixed`, `variance_value`, `variance_partially_fixed`, `fixed_variance_params`, `fixed_variance_values`;
  `variance_value` stores one value per factor. Regression test `test-previous-stage-chain.R`: 2 tests, 0 failures,
  run in final form. The existing previous_stage test files run after T6 on the idle machine.
- Legacy stage 1, N = 2000: 394 s on 1 rank, 96 s on 4, 56 s on 8 (speedups 4.1 and 7.0). R: pending.
- R stage 1, N = 2000: 1195 s on 1 core against 178 s on 8 (speedup 6.7; the 8-core run had another job alongside).
  Single core, R is 3.0 times legacy on this stage. R 4-core and memory: pending.
- R stage 1, N = 2000: 308 s on 4 cores (speedups 3.9 at 4, 6.7 at 8). Legacy at the same N: 394, 96, 56 s.
- Memory, stage 1, N = 5000, 8 cores, via `/usr/bin/time -l`: the figures are the launcher's peak RSS only
  (mpirun 37 MB, the Rscript master 201 MB), not the ranks or workers, so they do not compare the two codes.
  Wall times from the same runs: legacy 134 s (1048 s CPU), R 372 s (2916 s CPU).
- R per-evaluation timing, N = 2000, corrected script, median of 3: likelihood 5.15 s, + gradient 11.6 s,
  + Hessian 521.8 s. Legacy: 1.59, 2.43, 49.2 s. Ratios 3.2, 4.8, 10.6, the same as at N = 5000.

## T6 run log
- First launch failed at the R scoring step in every replication: `merge(tab, par)` produced `est.x`/`est.y`, so the
  legacy stage-1 values were never written into the template fit. Fixed (`t6_rep.R`), smoke-tested, relaunched from
  replication 1 at 18:5x. Replication 1 complete with all five estimators; R adaptive fits converged.

## T6, 20 replications at N = 2001, education stage (176 parameters), bias and RMSE in units of the full-quadrature SE
| estimator | mean bias | mean |bias| | RMSE | mean |dev from full| | max |dev from full| |
|---|---|---|---|---|---|
| full quadrature (legacy, reference) | -0.039 | 0.234 | 1.096 | 0 | 0 |
| legacy adaptive, legacy ML scores (legacy production) | -0.103 | 0.546 | 1.378 | 0.434 | 5.40 |
| legacy adaptive, R posterior-mode scores | -0.078 | 0.349 | 1.140 | 0.222 | 1.80 |
| R adaptive, R posterior-mode scores (R pipeline) | -0.071 | 0.312 | 1.121 | 0.177 | 1.49 |
| R adaptive, legacy ML scores | -0.103 | 0.546 | 1.378 | 0.434 | 5.40 |
- The two ML-score rows are identical, as T5 leg L predicted. The score type drives the result: ML scores raise mean
  |bias| from 0.23 to 0.55 SE and RMSE from 1.10 to 1.38. With posterior-mode scores the R fallback rule (per factor)
  does slightly better than the legacy rule (per person): 0.312 against 0.349 mean |bias|, max deviation 1.5 against 1.8.
- Largest biases of the legacy production estimator (mean z over 20 replications): swesat_loading_1 -6.74,
  advmath_loading_1 -4.93, adveng_loading_1 -4.20, HS_track_c3_loading_1 -2.68, swesat_sigma +2.29, apply_loading_1
  -2.16. Factor-1 loadings of outcome equations are attenuated. The R pipeline keeps all of these within about 3 SE
  (swesat_loading_1 -2.94, advmath_loading_1 -2.06) and most within 1 SE.
- The full-quadrature reference itself shows mean |bias| 0.23 SE and RMSE 1.10 at this sample size, with
  advmath_loading_1 at -2.15 and swesat_loading_1 at -2.53: finite-sample bias of the ML estimator, present in both codes.
- R adaptive non-convergence: 0 of 40 fits.

## Regression check for the previous_stage fix (idle machine, after T6)
- test-two-stage.R 1 test, test-stale-previous-stage.R 3 tests (1 warning), test-two-stage-se-types.R 7 tests,
  test-previous-stage-chain.R 2 tests: 13 tests, 0 failures, 0 errors. All seven validation steps are complete.

## T7 correction (November 2, 2026): the R timings used an unoptimized build
- Every R timing so far (T1 note, T3/T5 convergence times, T7 table) ran on `src/factorana.so` as compiled by
  `pkgload::load_all()`. pkgload calls `pkgbuild::compile_dll(debug = TRUE)`, whose flags are
  `-UNDEBUG -Wall -pedantic -g -O0`. The legacy build is -O2. Found after the user recalled that in February the R
  package estimated the measurement system slightly faster than legacy.
- Check: the February package (v1.0.2, commit 1cb3991) and v1.4.0 installed with `R CMD INSTALL` (-O2) into scratch
  libraries, timed with `t7b_r_timing.R` (single core, N = 2000, at the truth, medians of 3 for stage 1, one run for
  the full system; other single-core jobs were running, so absolute times carry about 30 percent noise):

  | Build | Stage 1 (96 free): loglik / +grad / +hess | Full system (290 free): loglik / +grad / +hess |
  |---|---|---|
  | legacy, -O2, idle machine (Nov 1) | 0.71 / 1.07 / 7.53 s | 1.59 / 2.42 / 49.7 s |
  | legacy, -O2, loaded machine (Nov 2) | 0.98 / 1.50 / 10.55 s | not rerun |
  | R v1.0.2 (Feb), -O2 | 0.58 / 1.16 / 9.26 s | 1.47 / 2.98 / 71.1 s |
  | R v1.4.0, -O2 | 0.58 / 1.17 / 9.44 s | 1.49 / 3.00 / 70.8 s |
  | R working copy 1.8.0, load_all build (-O0) | 2.55 / 5.81 / 104.8 s | 5.2 / 11.6 / 522 s (T7 table) |

  Both R -O2 builds return the same log-likelihood as the working copy (-34120.425305 stage 1, -53079.984291 full).
  The -O0 build is 4.4, 5.0 and 11.3 times slower than -O2 on stage 1, which reproduces the T7 ratios exactly.
- Consequence: the T7 table, the "3 to 6 times" budget in the report, and the R convergence times quoted in T3/T5
  are wrong by the -O0 factor. Legacy and R at -O2 are close to parity on the likelihood (R faster on stage 1),
  R about 1.2 times slower on the gradient and 1.4 times on the Hessian of the full system.
- Fix applied: `pkgbuild::clean_dll(); pkgbuild::compile_dll(debug = FALSE)` on the working copy (factorana.so shrank
  from 1.55 MB to 0.53 MB). `run_t7r.sh` redoes the R side of T7 on that build; T8 runs afterwards on it.
- No C++ code regression: v1.0.2, v1.4.0 and the current source give the same -O2 times, and the only C++ change
  between v1.4.0 and the current source is the optional per-observation score storage (off by default) plus the
  exploded-logit rank test.
- Caution for anyone repeating the check: `R CMD INSTALL .` on the working copy reused the -O0 objects already in
  `src/` (no compile lines in its log) and timed like the -O0 build (2.55 / 5.77 / 105 s). Use `--preclean`, or
  `pkgbuild::clean_dll()` first. The rebuilt working copy loaded through `load_all(compile = FALSE)` gives
  0.585 / 1.18 / 9.48 s on stage 1, equal to the v1.0.2 and v1.4.0 -O2 installs.

## T9 design (November 2, 2026): latent types and the joint final stage
- Production (`bin/prob_hjv.cc`) uses `TMinLkhd(..., 3 factors, 8 types, ...)`: measurement models fix their type
  intercepts at 0 (`norm[3..9] = 0`), and ONE final estimation group holds `AddTypesModel({"none","constant"})` (a
  logit over types with an intercept and free factor loadings) followed by every education and labor-market model with
  free type intercepts. The mini model had no types and split education and labor into two groups, so T1 to T8 never
  exercised the type code. The labor-stage question in the first report is moot under the production layout.
- Mini T9: `generate_data.R <N> <seed> <T>` draws type with P(type = t | f) = softmax(a_t + L_t f), adds deterministic
  type intercepts to every education and labor component (per alternative for logits), writes `*_t<T>` files and a
  `true_type` column. T = 3 for parity (344 parameters, 50 type-related, in the R full system), T = 8 for timing only.
- Legacy: `prob_hjv_mini.cc -DNTYPES=T` (binaries `prob_t9_*`). R: `build_mini_system(dat, 5, prev, ntypes = T)`
  (stage 5 = education + labor jointly, `use_types = TRUE` on every outcome component). Name map: legacy
  "Type Probability (Choice c)" -> `typeprob_c_intercept`, `type_c_loading_k`; "Typ j loading" in model m -> `m_type_(j+1)_intercept`.
- Steps (`run_t9.sh`): legacy stage 1 (typed build), legacy final stage from its default start (A) and from the truth
  (B), TestCode at the truth vs R (T1 criterion), R stage 1 and R final stage from default and truth starts, compare
  R vs A and R vs B (T3 criterion), per-evaluation timing at 3 and 8 types. Two starts because a 3-type mixture can
  have several local optima; the truth-start pair checks parity, the default-start pair checks whether the codes'
  own initializations land on the same optimum.

## T7 redo, R side on the -O2 build (`run_t7r.sh`, November 2)
- Per evaluation, single core, full system at the truth: N = 2000 (median of 3) 1.489 / 3.026 / 72.9 s; N = 5000 (one
  run) 2.961 / 8.627 / 160.0 s. Legacy (medians of 3): 1.59 / 2.43 / 49.2 s and 4.0 / 6.1 / 123 s.
- To convergence, 8 cores, N = 5000: stage 1 56.5 s (12 nlminb iterations) against legacy 131 s wall (Ipopt 123 s,
  38 iterations); education stage 76.0 s (6 iterations) against legacy Ipopt 79 s (118 s wall with the wage group).
- Scaling, stage 1, N = 2000: 1 / 4 / 8 cores 123.2 / 37.6 / 20.3 s against legacy 394 / 96 / 56 s wall
  (Ipopt 374 / 89 / 52). Speedup 1 to 8 cores: R 6.1, legacy 7.0.
- Adaptive education stage, N = 2000, 8 cores, R scores: 3.9 s wall against legacy 3 s wall (Ipopt 1.1 s).
- REPORT.md T7 section, results row and recommendation 1 rewritten accordingly.

## T8 (November 2): cost against accuracy of adaptive rules, posterior-mode scores, 20 replications at N = 2001
Same replications, stage-1 estimates and full-quadrature reference as T6. All 121 R fits converged (code 0). Points per
person computed from the factor-score SEs by each rule (full quadrature = 512). Seconds: legacy Ipopt time (education
group), R optimizer time (`optimization_time`, 8 workers), both on -O2 builds. Accuracy in units of the full-quadrature SE,
176 education parameters.

| Estimator | Code | Points/person | Seconds | Time / full | Mean abs bias | RMSE | Mean dev from full | Max dev |
|---|---|---|---|---|---|---|---|---|
| Full quadrature | legacy / R | 512 | 38.6 / 30.9 | 1 | 0.234 | 1.096 | 0 | 0 |
| ML scores, legacy rule (production) | legacy | 3.1 | 0.3 | 0.008 | 0.546 | 1.378 | 0.434 | 5.40 |
| Posterior mode, obs-only SE, legacy rule (no fallback fires) | legacy | 17.0 | 1.5 | 0.039 | 0.349 | 1.140 | 0.222 | 1.80 |
| Posterior mode, obs-only SE, R per-factor fallback, t 0.5 (T6 R pipeline) | R | 34.1 | 3.3 | 0.107 | 0.312 | 1.121 | 0.177 | 1.49 |
| Posterior mode, obs-only SE, R per-factor fallback, t 1.0 | R | 14.9 | 1.8 | 0.058 | 0.339 | 1.137 | 0.211 | 1.86 |
| Posterior mode, obs-only SE, per-person fallback (any SE > SD -> 512) | R | 156.7 | 11.8 | 0.382 | 0.283 | 1.107 | 0.140 | 1.06 |
| Posterior mode, posterior SE (include_prior = TRUE), t 0.3 | R | 35.3 | 3.2 | 0.104 | 0.201 | 1.076 | 0.109 | 1.22 |
| Posterior mode, posterior SE, t 0.5 | R | 8.1 | 1.4 | 0.045 | 0.281 | 1.104 | 0.141 | 1.22 |
| Posterior mode, posterior SE, t 1.0 (one point per person) | R | 1.0 | 0.9 | 0.029 | 0.395 | 1.170 | 0.274 | 2.22 |

- The posterior SE (`estimate_factorscores_rcpp(include_prior = TRUE)`) is the decisive change. It is bounded by the
  prior SD, so no fallback rule ever fires: a person with no measures has score 0 and SE 1 and gets 1 + 2 floor(1/t)
  points per factor centered at the prior with unit spread, which is standard quadrature with the IS weight equal to 1.
  Everyone else gets points in proportion to posterior uncertainty.
- Posterior SE, t 0.5: 8 points per person, 4.5 percent of the full-quadrature time, accuracy equal to the strict
  per-person fallback that costs 157 points (mean dev from full 0.141 against 0.140; max 1.22 against 1.06).
- Posterior SE, t 0.3: 35 points per person, 10 percent of the full time, and no worse than full quadrature itself on
  bias and RMSE (0.201 / 1.076 against 0.234 / 1.096; the difference is replication noise).
- The obs-only SE variants are dominated: the T6 R pipeline uses 34 points for a mean deviation of 0.177.
- One point per person (posterior SE, t 1.0) is a Laplace-type plug-in: 3 percent of the full time, mean deviation
  0.27 SE, maximum 2.2 SE. Cheaper than the production setting and far less biased than it, but t 0.5 at 8 points is
  the better trade.
- Production (ML scores, 3 points) stays the fastest and the most biased: mean deviation 0.43 SE, maximum 5.4 SE.
- `t8_summary.R` writes results/t8_summary_2001.csv and results/t8_long_2001.csv; per-replication fits in results/t8/rep*/.

## T9 results so far (November 2)
- Legacy limitation: with `ntypes > 1` and the type model in a skipped outcome group, `Est_measurementsys` throws
  `std::out_of_range` (type_model indexes past the model vector). Stage 1 therefore runs as an untyped model on the
  typed data (`prob_t9_s1u`, `-DDSUF="_t3"`), which is the same estimation problem; 54 s on 8 ranks.
- R package bug, fixed in 1.8.0: `initialize_factor_model_cpp()` allocated the type-probability parameters whenever
  the factor model had `n_types > 1`, while R adds them only when a component has `use_types = TRUE`. The typed
  stage 1 (factor model with 3 types, no typed component) failed with "Fixed values size mismatch". Fix in
  `src/rcpp_interface.cpp`: the typed-component pre-scan now runs before the constructor and `n_types` collapses to 1
  when no component uses types (also avoids looping over indistinguishable types). Test `test-types-unused.R`, 8 passes.
- Stage 1, typed factor model in R vs legacy untyped model on typed data: PASS. 96 parameters, max |diff| 5.1e-9,
  SE ratios within 4e-7, log-likelihood gap 1.8e-12 after the constant. R 20.4 s (8 cores, 13 iterations).
- Legacy final stage (3 types, education + labor jointly, 245 free outcome parameters): default start converges in
  28 Ipopt iterations, 561 s Ipopt time on 8 ranks (601 s wall), objective 49444.125. From the true parameters
  (init_par.txt) Ipopt stops at iteration 0 with "Invalid number in NLP function or derivative detected"; TestCode
  at the same parameters returns finite values (objective 49660.60, 58311 finite dump entries), so the failure is in
  the derivative Ipopt requests first, not in the likelihood. Not yet understood.
- T1 with 3 types at the truth: FAIL. R log-likelihood -53202.597 against legacy -53094.792 after the constant (gap
  107.8; both finite). Legacy stage-0 gradients for the measurement parameters are zero again (thisflag = 1 when
  outcome models are present), so only the log-likelihood is informative here. `t9_bisect.R` zeroes subsets of the
  type parameters on both sides to locate the difference.
- Per-evaluation timing, single core, N = 2000, 3 types (340 free): legacy 5.89 / 9.05 / 204 s, R 3.20 / 6.70 / 256 s.
- Bisection of the typed T1 gap (`t9_bisect.R`, log-likelihoods at the truth with subsets of the type parameters set
  to zero): no gap without type parameters, with type-probability parameters only, with linear or probit type
  intercepts only; the whole gap came from the multinomial logits (HS_track -2.1, application -13.9, switch_major
  -0.3; -107.8 with everything on). A single HS_track choice-1 intercept left R's log-likelihood unchanged, a single
  choice-3 intercept moved it as if applied to every alternative.
- Cause: a second R package bug. The parameter layout defines one type intercept per non-reference alternative
  (`<comp>_c<k>_type_<t>_intercept`), but `Model::Eval()` took one scalar per (model, type) and added it to every
  alternative's index, and the gradient and Hessian treated the block as holding n_types - 1 intercepts. Binary models
  were right; every logit with more than two alternatives was wrong in likelihood, derivatives and
  `fix_type_intercepts(choice = )`. This affects the production final stage (HS track, application, major switching).
- Fix (1.8.0): `Model::Eval()` takes a pointer to per-alternative intercepts; `FactorModel` fills them choice-major
  (`GetTypeInterceptIndex(ityp, imod, choice)`, `TypeInterceptBlocks()`), accumulates one gradient entry per
  alternative (the alternative's intercept-regressor gradient) and the Hessian blocks (diagonal, between alternatives
  of the same type, with factor variances, with base parameters); `rcpp_interface.cpp` and `optimize_model.R` fix
  type intercepts per alternative. After the fix all nine bisection variants agree with legacy to 1e-6 (printed
  precision); test files test-types, test-use-types, test-fix-type-intercepts, test-types-unused,
  test-two-stage-se-types: 0 failures. New `test-types-mnl.R` (likelihood sensitivity per alternative, FD gradient and
  Hessian, recovery, fix_type_intercepts(choice)).
- Legacy start values: `Est_outcomes` multiplies every value read from `init_par.txt` by `loadingMultiplier`
  (= 0.001), so a file holding the true values puts sigmas near 0 and Ipopt stops at iteration 0 with "Invalid number
  in NLP function or derivative". The same happens for the untyped model. Run B therefore uses init values scaled by
  1000. TestCode reads the same file without the multiplier.
- Package tests after the type fixes (NOT_CRAN=true, local): test-fix-type-intercepts 91 expectations, test-types-mnl 11,
  test-use-types 30, test-types 95, test-types-unused 8, test-two-stage-se-types 28: 0 failures, 0 errors, 0 warnings.
  A third repair came out of the new test: `initialize_parameters()` dropped a fixed per-alternative type intercept
  from the parameter vector while the C++ layout keeps the slot; it now keeps it with value 0, as for other models.
- Per-evaluation timing, single core, N = 2000, 8 types (legacy): 19.6 / 29.8 / 1146 s (likelihood / gradient / Hessian).
- T1 with 3 types after the fix (`t1_compare.R 2000 t3 outcome`): log-likelihood gap 1.4e-10 (relative 2.7e-15) over
  the whole 344-parameter system. Over the 244 free outcome parameters (legacy stage 0 returns zero derivatives for the
  measurement models when outcome models are present, and those are fixed in the final stage) the gradients agree to
  1.9e-13 relative and 59,524 of the 59,536 Hessian elements agree to 1e-6. The 12 that differ (6 symmetric pairs) are
  cross terms between a type intercept and a regressor in the three typed LINEAR components (swesat, wage1, wage2),
  e.g. wage1_type_3_intercept x wage1_x1: R -145.36, legacy -19.79. Arbiter: a central finite difference of the
  gradient, which both codes share to 1e-13, reproduces R's values to all printed digits (-145.3604, -3080.7511,
  -68.0392, -2086.5527, 158.0062). So the legacy Hessian is wrong on those cross terms (type "loadings" in the linear
  model); it does not move the optimum, but it perturbs legacy's Newton steps and the inverse-Hessian SEs of the type
  intercepts and regressors in typed linear outcomes.
- First typed R final-stage fits (before the next two repairs): default and truth starts both converged (code 0) to
  the same point, log-likelihood -52910.876, which is 32.6 below legacy's optimum (-52878.315 = -(49444.125 + const)),
  with swesat_sigma on its 0.01 bound. R's likelihood evaluated AT legacy's optimum is -52878.3149 with gradient
  3e-5, so legacy's optimum is a stationary point of R's likelihood too; the R optimizer worked on a mis-set vector.
- Cause (R package, fixed in 1.8.0): with `previous_stage`, `initialize_parameters()` reused the stage-1 vector as is,
  so the stage-5 vector lacked the 8 type-probability parameters (336 instead of 344). `estimate_model_rcpp()` then
  reconciled by name, and because `build_parameter_metadata()` named multinomial logit parameters `<comp>_beta_<cov>_alt<k>`
  while `initialize_parameters()` uses `<comp>_c<k>_<cov>`, the 93 logit parameters lost their values (and the
  reported names switched to the `_alt` form). Fixes: the type-probability block is now inserted after the factor-level
  parameters in the previous_stage path, and the metadata names follow the `_c<k>_` convention; both paths now give
  identical vectors on the typed and untyped systems (344 / 344, 276 / 276, 99 / 99). Tests: previous-stage-chain,
  two-stage, stale-previous-stage, two-stage-se-types, types-mnl, types-unused, fix-type-intercepts, exploded logit
  (two files), mlogit coding: 239 expectations, 0 failures.
- Per-evaluation timing, single core, N = 2000, 8 types (465 free parameters): R 10.9 / 23.4 / 1383 s against legacy
  19.6 / 29.8 / 1146 s (likelihood / gradient / Hessian). Both runs overlapped with other jobs on the machine, so
  the absolute times carry some contention; the ratios (R 0.56, 0.79 and 1.21 times legacy) match the untyped and
  3-type pattern: R faster on the likelihood and gradient, slower on the Hessian.
- Second typed R rerun (after the typeprob insertion and the metadata rename) still stopped 32.2 below legacy, and the
  truth start 18.1 below, with wage2_sigma = -0.754 (impossible under a 0.01 lower bound). Cause: R and C++ disagreed
  on the FREE parameter set, so bounds, gradient and Hessian slots were shifted. Two sources: (i) my metadata rename
  broke the `fix_coefficient()` lookup in setup_parameter_constraints(), which parsed the old `_beta_<cov>_alt<k>`
  names (R left HS_track_c3_x2 free, C++ fixed it: 177 vs 176 free on the untyped education stage); (ii) under
  `previous_stage` the C++ fixed EVERY factor-level parameter, including the eight type-probability parameters that the
  stage-1 anchor never had (R leaves them free): 245 vs 236 on the typed final stage. Both fixed; R and C++ now agree
  on all five systems checked (typed stage 5: 244, typed stage 1: 96, untyped stages 1/3/4: 96/176/18).
- Lesson recorded: whenever R-side naming or constraint code changes, compare `setup_parameter_constraints()$free_idx`
  with `extract_free_params_cpp(fm_ptr, seq_along(p))` before trusting a fit; a mismatch converges with code 0 to a
  wrong point.
- Affected test files after all constraint fixes (NOT_CRAN=true): previous-stage-chain 12, two-stage 11,
  stale-previous-stage 12 (1 expected warning), two-stage-se-types 55, types-mnl 11, types-unused 8,
  fix-type-intercepts 91, types 95, use-types 30, exploded-logit-missing-ranks 7, exploded-nested-logit 27,
  fixed-coefficients 33, mlogit-category-coding 5 expectations: 0 failures, 0 errors.
- Third typed R final-stage run (all fixes in): default start converges in 15 iterations, 429.5 s on 8 cores, to
  log-likelihood -52878.314907; truth start in 12 iterations, 330.6 s, to the same value. Legacy: A (default start)
  28 Ipopt iterations, 561 s; B (truth start) 13 iterations, 305 s; both objective 49444.125249 = the same log-likelihood
  (gap 1.1e-7 after the constant).
- Parameters: R (truth start) vs legacy B: 340 free parameters matched, max |diff| 6.7e-9, max |diff|/SE 0.0000,
  SE ratios within 4.0e-7: PASS at the T3 criterion. R (default start) vs legacy B: max |diff| 1.8e-6. Legacy A differs
  from B only by relabeling types 2 and 3: after swapping the labels every type-2/type-3 parameter agrees to 0.0e+00 and
  the non-type parameters are identical (typeprob intercepts A = (-0.0028, 1.0338), B = (1.0338, -0.0028)). So all
  four fits are one optimum up to the label permutation; R's default initialization lands on the truth's labeling here.
- Per-evaluation times with types (single core, N = 2000): 3 types (340 free) legacy 5.89 / 9.05 / 204 s, R
  3.20 / 6.70 / 256 s; 8 types (465 free) legacy 19.6 / 29.8 / 1146 s, R 10.9 / 23.4 / 1383 s. Joint typed final stage
  to convergence (3 types, 8 cores): legacy 561 s (28 it.), R 430 s (15 it.).
- Full package test suite on the final code (NOT_CRAN=true, pkgload build at -O2): 46 files, 265 tests, 1325 expectations,
  0 failures, 0 errors, 2 skipped, 3 warnings (the expected "Skipping stale previous_stage names" messages).

## T8 addendum (November 2): the threshold curve with the posterior SE (20 replications, N = 2001)
| threshold t | points / person | optimizer s | time / full | mean abs bias | RMSE | mean dev from full | max dev |
|---|---|---|---|---|---|---|---|
| 0.3 | 35.3 | 3.2 | 0.104 | 0.201 | 1.076 | 0.109 | 1.22 |
| 0.5 | 8.1 | 1.4 | 0.045 | 0.281 | 1.104 | 0.141 | 1.22 |
| 0.7 | 1.2 | 0.9 | 0.029 | 0.394 | 1.169 | 0.273 | 2.22 |
| 0.85 | 1.0 | 0.9 | 0.029 | 0.395 | 1.170 | 0.274 | 2.22 |
| 1.0 | 1.0 | 0.9 | 0.029 | 0.395 | 1.170 | 0.274 | 2.22 |
- With the posterior SE a factor gets 1 + 2 floor(SE / t) points (SE <= 1): at t = 0.5 a factor with SE in [0.5, 1) gets 3
  points and the clamped SE = 1 of an unmeasured person gets 5; at t = 0.7 almost every factor is at one point; at
  t >= 1 everyone is at one point (the floor), so thresholds above 1 change nothing.
- Going from 0.5 to the floor saves a third of an already small time (1.4 s to 0.9 s, 4.5 to 2.9 percent of full
  quadrature) and doubles the deviation from full quadrature (0.14 to 0.27 SE on average, 1.2 to 2.2 SE at most).
  The fixed per-person cost (every component evaluated at least once) dominates at that end.
- Hessians AT the converged typed optimum (`t9_hess_at_opt.R`, legacy TestCode and R evaluated at legacy run B's
  estimates): the same 12 elements differ, but now by at most 3.3e-5 (relative 8.2e-7). The legacy error is therefore a
  term proportional to the score of the typed linear component, which vanishes at the MLE. Consequences: SEs from the two
  Hessians at the optimum agree to 1.1e-7, legacy's reported SEs equal R's to 2.9e-7, and both codes converge to the
  same point (7e-9). The error only distorts Ipopt's curvature away from the optimum (at the truth, -20 against -145 on
  wage1_type_3_intercept x wage1_x1), which slows or misdirects Newton steps there. That is consistent with the
  convergence trouble seen in production and with the help that scaling the start values by 0.001 gave, but the mini
  model cannot prove that link.

## T8 addendum (November 2): why the one-point floor is 0.029 of full time in R but 0.008 in legacy
Single-core evaluation of the education-stage system (26 components, 176 free parameters, N = 2001, replication 1;
legacy TestCode with ADAPT builds, R `t8_eval_timing.R`), likelihood / gradient / Hessian seconds:

| Mode | Points / person | Legacy | R |
|---|---|---|---|
| Full quadrature | 512 | 1.57 / 2.44 / 50.5 | 0.95 / 1.60 / 22.9 |
| Adaptive, ML scores, t 0.5 (production) | 3.1 | 0.01 / 0.02 / 0.40 | 0.006 / 0.011 / 0.209 |
| Adaptive, posterior SE, t 0.5 | 8.1 | 0.02 / 0.04 / 0.92 | 0.016 / 0.027 / 0.431 |
| Adaptive, posterior SE, t 1.0 | 1.0 | 0.01 / 0.00 / 0.20 | 0.002 / 0.004 / 0.110 |

- The integration simplifies at least as well in R as in legacy: from full quadrature to one point the Hessian drops
  250-fold in legacy and 208-fold in R, the likelihood 157-fold and 475-fold, and R is about twice as fast as legacy
  on every row of this (fixed-measurement) system.
- Iterations: R takes 6 nlminb iterations for every adaptive variant and for full quadrature; legacy takes 10 Ipopt
  iterations. Per iteration on 8 workers / ranks: R 0.139 s at one point per person, legacy 0.033 s at three points.
- The gap is doParallel's per-call overhead. At t = 1.0 the R fit takes 1.01 s of optimizer time on ONE core and 0.83 s
  on eight workers (6 iterations each): the compute per iteration is about 0.12 s single-core, so eight workers cannot
  gain, and each iteration pays about 0.12 s for three foreach round trips that ship a 176 x 176 Hessian from every
  worker. Legacy's MPI reduce costs little, so its per-iteration time falls from about 0.21 s to 0.033 s. At t = 0.5
  eight workers give R 2.7x (3.80 s to 1.42 s), and at full quadrature the overhead is negligible.
- The two "time vs full" columns also have different denominators: legacy's full run is 10 iterations x 3.84 s, R's is
  6 iterations x 5.15 s.
- Consequence for HJV: the overhead is fixed per iteration (a few round trips plus Hessian serialization, which grows
  with the parameter count squared), while the compute per iteration grows with N, so at production size the adaptive
  stage runs at the compute ratio, near parity or better. The floor only matters when a whole stage takes a second.

## T8 at scale (November 2): N = 20,000, education stage, both codes (`run_t8_big.sh`, `t8_big_r.R`)
The N = 2,001 floor numbers above are at timer resolution and dominated by fixed costs; these replace them.
Stage 1 (8 cores / ranks): R 153.6 s (13 iterations), legacy 623 s (44 iterations). Scores: R posterior mode with posterior
SE 1.6 s on 8 cores, legacy ML scores 27 s serial.

Single-core evaluation of the education-stage system (176 free parameters), likelihood / gradient / Hessian seconds:

| Mode | Points / person | Legacy | R | R / legacy |
|---|---|---|---|---|
| Full quadrature | 512 | 16.7 / 24.9 / 505 | 9.5 / 16.4 / 237 | 0.57 / 0.66 / 0.47 |
| Adaptive, ML scores, t 0.5 (production) | 2.9 | 0.09 / 0.13 / 3.81 | 0.057 / 0.097 / 1.94 | 0.63 / 0.75 / 0.51 |
| Adaptive, posterior SE, t 0.5 | 7.9 | 0.24 / 0.37 / 8.76 | 0.148 / 0.254 / 4.15 | 0.62 / 0.69 / 0.47 |
| Adaptive, posterior SE, t 1.0 | 1.0 | 0.04 / 0.06 / 2.24 | 0.022 / 0.041 / 1.10 | 0.55 / 0.68 / 0.49 |

The adaptive rule simplifies the integration identically in the two codes: one Hessian evaluation falls 58-fold from
full quadrature to t 0.5 in both (505 to 8.76 s, 237 to 4.15 s) and about 220-fold to one point. R is about twice as
fast on every row.

Adaptive education stage to convergence, optimizer time (Ipopt seconds / nlminb optimization_time), 8 ranks / workers:

| Setting | Legacy (iterations) | R, 8 workers (iterations) | R, 1 core | R parallel gain |
|---|---|---|---|---|
| Posterior SE, t 0.5 (7.9 points) | 5.26 s (8) | 5.58 s (6) | 35.3 s | 6.3x |
| Posterior SE, t 1.0 (1 point) | 1.14 s (8) | 1.96 s (6) | 9.0 s | 4.6x |
| ML scores, t 0.5 (2.9 points, production) | 2.13 s (7) | 3.15 s (7) | not run | |

At this size the fixed per-iteration cost of doParallel is a minor share: eight workers give 6.3x at t 0.5 (1.2x at
N = 2,001 for one point), and the recommended setting runs at parity with legacy (5.6 against 5.3 s). The one-point
floor is still 1.7 times legacy (2.0 against 1.1 s) because per-iteration overhead remains visible when the compute per
iteration is about a second; it is irrelevant at the stage level. Compute per iteration scales with N times the points
per person (times components and types), the overhead with the number of iterations and the parameter count squared.

## Communication cost: doParallel (PSOCK) against Open MPI (November 2)
Micro-benchmark on this Mac, 8 workers / ranks, one optimizer call = send the parameter vector, return log-likelihood,
gradient and packed upper-triangle Hessian from every worker (R: `clusterCall` / `foreach`, R serialization over
sockets; MPI: `MPI_Bcast` + `MPI_Reduce`, shared memory).

| Payload | PSOCK round trip | Open MPI round trip | Ratio |
|---|---|---|---|
| 176 parameters (education stage): 8 x 125 KB | 6 to 8 ms (0.6 ms with a scalar return) | 0.083 ms | about 90x |
| 1,253 parameters (HJV): 8 x 6.3 MB | 99 ms (gradient-only call 0.9 ms) | 3.3 ms | about 30x |

- The package evaluates on workers with `clusterEvalQ` after shipping the parameters, so an nlminb iteration costs
  about ten round trips (objective and gradient evaluations in the line search plus one Hessian), about 0.1 s at
  176 parameters. That matches the per-iteration overhead measured at N = 2,001 (0.14 s per iteration on 8 workers
  against 0.12 s of single-core compute).
- At HJV size the Hessian transfer alone is about 0.1 s per iteration, against Hessian evaluations that take minutes
  for N in the hundreds of thousands with 8 types; a few tenths of a second per iteration is negligible there, and the
  gradient/objective round trips stay near a millisecond because their payload is small.

## T7c (November 9, 2026): 0.2.56 against 1.8.0 at the same point, and the first production-scale timings
- Why: on the server, the verbose benchmark block of 1.8.0 timed one parallel gradient evaluation of the v14f
  measurement system at 6.4 s against 4.4 s for 0.2.56, while the likelihood (3.0 against 3.1 s) and the Hessian
  (199 against 204 s) were unchanged.
- Setup (`t7c_version_timing.R`): both versions built from git at -O2 into scratch libraries (`git archive dcb2858`
  for 0.2.56, `ade1dde` for 1.8.0), mini measurement system at N = 20,000 (99 parameters, 96 free), every parameter
  set to the converged estimates in `results/r_s1_20000.rds`, single core, medians of 3 (Hessian once). For 0.2.56
  the script drops the `use_types` argument and skips `fix_factor_param()`, which that version lacks; with every
  loading free the identification rule fixes the variances at 1 in both versions, so the parameter vectors match.

| Evaluation, single core, N = 20,000 | 0.2.56 | 1.8.0 |
|---|---|---|
| Likelihood | 3.90 s | 3.92 s |
| Likelihood + gradient | 7.97 s | 7.84 s |
| Likelihood + gradient + Hessian (one run) | 64.5 s | 66.7 s |

- Both versions return the log-likelihood -336690.91807404 at that point. The evaluation kernel has no version
  regression: the gradient is 2 percent faster in 1.8.0 and the Hessian 3 percent slower, within the spread of
  single runs. The 1.7.1 in this Mac's default library (build flags unknown) gave 4.10, 8.17 and 66.3 s.
- Reading of the server gap: each server line is one parallel evaluation on 32 workers, so it carries one PSOCK
  round trip and single-measurement noise of the order of a second. The ratio of gradient to likelihood time is
  2.0 for both versions on the Mac, 2.15 for 1.8.0 on v14f and 2.0 on v16 on the server, but 1.43 for the 0.2.56
  server run, so the old server measurement is the outlier. Different compile flags between the two server installs
  would give the same pattern and cannot be excluded from here. The gradient is about 1 percent of an nlminb
  iteration, so nothing follows for the production runs.
- Production Stage 1 on the server (as reported from the runs, 32 cores, v14f data): legacy C++ 4332.56 s to
  convergence; factorana 0.2.56 3454.4 s and 1.8.0 3391.8 s, both to log-likelihood -1925381.1750, both from the
  initial log-likelihood -2144940.9523. Per-evaluation lines from the same runs (likelihood, gradient, Hessian):
  legacy 2.20, 4.93, 264.06 s; 0.2.56 3.08, 4.39, 203.94 s; 1.8.0 2.98, 6.45, 199.44 s. On the v16 data (25 percent
  more observations) 1.8.0 gives 3.77, 7.48, 278.47 s from the initial log-likelihood -2772135.4520, which is the
  scaling the sample size predicts.
- Open item: the legacy benchmark printed "Likelihood at initial par=1922051.8140", the negative log-likelihood at
  the legacy start values (`TMinLkhd.cc:3770`). That is 3329.4 below R's converged value. If the legacy start was a
  previously converged `meas_par.txt`, the two codes differ by a constant on this data, consistent with the February
  2026 agreement of the estimates to 3e-6; the legacy run's final objective decides it.

### T7c addendum (November 9, 2026): the per-observation Hessian buffer, 1.8.0 against 1.8.1
- Why: on the server the Stage 4 Hessian (3,553 parameters, 704 free, 105,913 observations, 32 workers) took
  452.06 s against 0.099 s for the likelihood, a ratio of about 4,600, while Stage 1 (307 parameters, 304 free) had a
  ratio of 67. The likelihood and gradient cost scale with the free parameters, the Hessian with the total count.
- Cause: `FactorModel::CalcLkhd()` declared `mixhess` (nparam x nparam doubles) and `mixgrad` (nparam) inside the
  observation and mixture loops, so every observation allocated and zero-filled a full-size buffer: 101 MB per
  observation in Stage 4, about 10.7 TB of zero-fill per Hessian. 1.8.1 (`442995c`) allocates both once per call
  next to `totalhess` and resets only the free and tied entries, as the `totalhess` zeroing already did.
- Correctness (`t7c_mixhess_timing.R <lib> <label> correctness`, `t7c_mixhess_compare.R`): 1.8.0 and 1.8.1 built at
  -O2 into scratch libraries, log-likelihood, gradient and packed Hessian compared element by element at the same
  parameters in ten scenarios (fixed-heavy `previous_stage` with total = 5.3 x free, all free, equality constraints,
  adaptive quadrature, `n_types = 2`, `nmix = 2`, and combinations). All ten are bitwise identical, `identical()` TRUE,
  largest absolute difference 0. Test suite on the edited source: 1320 passed, 0 failed, 2 pre-existing skips.
- Timing (single core, -O2, medians of 3 for L and G and 2 for H, two passes for the first three models):

| Model | nparam / nfree | L 1.8.0 / 1.8.1 | G 1.8.0 / 1.8.1 | H 1.8.0 / 1.8.1 | H/L |
|---|---|---|---|---|---|
| fixed-heavy, N = 5,000, 120 indicators | 672 / 15 | 1.14, 1.12 / 1.15, 1.14 s | 1.38, 1.36 / 1.39, 1.39 s | 4.36, 4.42 / 3.32, 3.23 s | 3.9 to 2.9 |
| fixed-heavy, N = 2,000, 40 indicators | 245 / 15 | 0.175, 0.173 / 0.175, 0.172 s | 0.217, 0.212 / 0.220, 0.216 s | 0.521, 0.512 / 0.514, 0.503 s | 3.0 to 2.9 |
| all free, N = 2,000 | 245 / 240 | 0.178, 0.171 / 0.259, 0.176 s | 0.348, 0.339 / 0.346, 0.341 s | 4.68, 4.58 / 4.71, 4.59 s | 26.5 to 26.1 |
| fixed-heavy, N = 1,000, 60 indicators x 56 covariates | 3,519 / 15 | 0.303 / 0.296 s | 0.465 / 0.449 s | 10.17 / 2.99 s | 33.6 to 10.1 |

- The 0.259 s likelihood in the all-free pass 1 is on a code path the change does not touch (iflag 1 allocates
  neither buffer) and pass 2 gives 0.176 s, so it is noise. Likelihood and gradient are unchanged within noise
  everywhere. The Hessian saving scales with nparam^2 x nobs: about 1.0 s per Hessian at nparam 672 and N = 5,000,
  7.2 s at nparam 3,519 and N = 1,000, nothing measurable at nparam 245.
- Process totals for the 3,519-parameter model (`/usr/bin/time -l`, 4 L + 3 G + 2 H): 1.8.0 24.01 s real, 17.42 user,
  6.38 sys, max RSS 601 MB; 1.8.1 9.55 s real, 9.16 user, 0.20 sys, max RSS 686 MB. The system time was the kernel
  zero-filling and reclaiming the per-observation buffer. The 85 MB RSS increase is the one persistent buffer that
  replaces the transient one. Page reclaims did not grow with the allocations (89,790 against 95,900), so the macOS
  allocator recycled the same pages.
- Not measured, Linux: glibc serves requests above its 32 MB threshold cap with a fresh `mmap` and `munmap`, so on
  the server each observation also paid about 25,000 page faults. The Mac numbers therefore understate the server
  saving. At 50 to 100 GB/s of aggregate bandwidth the 10.7 TB zero-fill alone is 100 to 200 s of the 452 s Stage 4
  Hessian. The first Stage 4 run under 1.8.1 on the server gives the measured number and belongs in this section.
- Storing the working Hessians by free position (five persistent nparam^2 buffers, 100 MB each in Stage 4, against
  704^2 doubles or 4 MB) would cut per-worker memory but not time on this evidence, since the churn and not the
  persistent buffers was the cost. Not implemented.

## T10 (November 10, 2026): the simulation stage, legacy `Simulate()` against `simulate_factor_model(layout = "legacy")`
- Why: the HJV post-processing (`mc_simulation_bootstrap_processing_v4.R`) reads the C++ `simulation_data.csv` by column
  name and rebuilds choices from its detail columns (`_Vobs`, `_Vend`, `_Vfac<k>`, `_Vtyp<t>`, `_eps`). factorana 1.8.2
  adds `layout = "legacy"`, which returns that table in memory (a data.table) and writes the same file format, except
  that a missing value is `NA` where the C++ file has -9999. The R package reads and writes only `NA` as missing.
- Setup (`run_t10.sh`, `t10_sim_compare.R`): mini model with 3 types, N = 2000 base rows, the legacy typed estimates of
  T9 run A as parameters (`results/legacy_s2t3A_2000/fullmodel_par.txt`, 344 parameters), 100,000 simulated units in
  each code. The C++ problem file is generated from `prob_hjv_mini.cc` (stage 4) with `AllModel_Detailsim()`, the
  endogenous regressors declared as in `bin/prob_hjv.cc` (advmath, adveng and the HS_track dummies, in 15 models) and
  `SetSimModelOrder({advmath, adveng, HS_track})`. The R run declares the same links through the `endogenous` field
  and passes `component_order = c("advmath", "adveng", "HS_track")` and `index_var = "id"`.

| Check | Result |
|---|---|
| Legacy parameters mapped to R parameters by (model, variable) through `legacy_param_table()` | 344 of 344, none left over on either side |
| Header line of the two files | identical (363 columns) |
| Field format per column, first 2,000 lines | identical: 44 columns `%10d`, 319 columns `%10.5f`, every line 4,355 characters with the trailing space |
| Column means, largest difference in standard errors | 2.29, no column above 3 (0.27 percent of 363 is 1 column by chance) |
| Column standard deviations, ratio R to C++ | 0.9905 to 1.0085 |
| Missing values | none in either file (the C++ code writes -9999, the R writer `NA`) |
| Kolmogorov-Smirnov on the 214 continuous columns | smallest p-value 0.036, none below 0.01 |

- Legacy rules that the run confirms and the R legacy layout follows. Every model is simulated for every unit: `_miss`
  is 1 when the base row's indicator is off, and the outcome is simulated all the same (shares of code 1 agree, for
  example `swesat` 42,402 in C++ against 42,644 in R of 100,000). The ranked `application` model is one multinomial draw
  over the 5 alternatives, since `TModel::Sim()` has no rank loop. The type model is written first as `sim_TypeProb_*`.
  `fullmodel_par_varlist.txt` uses `<model>_ch<j>` only for logits with more than three alternatives: the 3-type
  `TypeProb` repeats the plain name for both non-reference types.
- Not covered by this run: an ordered probit component, threshold bins of a linear producer (`LastModel_SetXtileThresh`,
  R `endogenous_bins`), a missing covariate (code 2) and rank-share corrections. The mini model has none of them. They
  rest on the C++ source and on `tests/testthat/test-simulate-legacy.R`.
- Speed, single core, 100,000 units. The C++ program takes 5.7 s for 100,000 units and 0.6 s for 1,000, so about 5.1 s
  for the simulation and the 436 MB file together (it formats each value as it draws it, and the two were not timed
  apart). R takes 1.3 s to simulate the table in memory, 13.0 s to write the CSV and 5.4 s to write the compressed
  `.rds` (144 MB). For the same file the C++ code is about 2.5 times faster. The R figure that matters for the HJV
  post-processing is the 1.3 s, since that script can take the table from memory. Before 1.8.2 the R simulator looped
  over units for linear and probit components and needed 84.4 s for 20,000 units of the untyped 28-component system,
  against 0.15 s now.
- Found on the way, fixed in 1.8.2: a multinomial logit with type intercepts could not be simulated (the simulator looked
  up `<comp>_type_<t>_intercept` where the parameters are per alternative), and an endogenous covariate was replaced by
  its simulated value in every later component, where the legacy code replaces it only in the declaring models.
- For the HJV run itself: `bin/estimate_hjv.R` now declares the `LastModel_SetEndogenousReg` links of
  `bin/prob_hjv.cc` and defines the `sgpa9` thresholds {0, 0.5, 1.0} for `endogenous_bins`. The simulation call still
  needs the `Detailsim` list and the `SetSimModelOrder` list of that file, `index_var = "lopnr"`, a model system built
  from components defined after the declarations were added, and data with -9999 recoded to `NA`.

## T11 (November 30, 2026): a quasi-Newton start for `nlminb` (`run_t11.sh`, `t11_qn_timing.R`)
- Why: in the production runs one analytical Hessian costs as much as 2,011 gradients in Stage 3 (4177.434 / 2.077) and
  2,793 gradients in Stage 6 (8034.643 / 2.877), and `nlminb` with a Hessian evaluates one per iteration. factorana 1.8.5
  adds `estimate_model_rcpp(quasi_newton_start = TRUE)`: phase 1 is `nlminb` with the analytical gradient and no
  `hessian` argument (PORT then keeps its own quasi-Newton approximation), phase 2 is the usual `nlminb` with the
  analytical Hessian from the point phase 1 reached. Same bounds, same iteration and evaluation limits, default
  tolerances in both phases.
- 1.8.5 also evaluates a Hessian once per point in every `nlminb` run: the first iteration reuses the benchmark Hessian
  (log on) and the standard errors reuse the Hessian of the last iteration. A plain run with g gradient evaluations
  evaluated g + 2 Hessians in 1.8.4 with the log on and evaluates g now.
- Setup: 8 cores, `verbose = TRUE`, wall time of the whole call, one run per cell. The library is an `R CMD INSTALL`
  (-O2) build of the 1.8.5 source in a scratch directory (`R/optimize_model.R` and `R/print_results.R` identical to the
  working tree, checked with `cmp`). The logs show "1.8.4" because `DESCRIPTION` was bumped after that build. The
  machine was not idle (the user's own R session and a browser were running), and the per-evaluation times of the two
  runs of a case differ by up to 20 percent (`s1_20000`: log-likelihood 1.119 s against 0.896 s).
- Cases: `s3a_20000` is the education stage with adaptive quadrature (posterior-mode scores, threshold 0.5) at
  N = 20,000. `s3_5000` is the education stage at full quadrature, N = 5,000. `s1_20000` is the measurement system from
  the default start values at N = 20,000. `s5t3_2000` is the joint final stage with 3 types at N = 2,000.

| Case | Free | L, G, H per evaluation (s) | H / G | Plain `nlminb`: iterations, Hessians, wall | Quasi-Newton start: phase 1 iterations (f, g), phase 1 time, Newton iterations, Hessians, wall | Wall ratio |
|---|---|---|---|---|---|---|
| `s3a_20000` | 176 | 0.030, 0.050, 0.736 | 14.7 | 6, 7, 8.3 s | 303 (317, 304), 26.5 s, 1, 2, 30.4 s | 3.66 |
| `s3_5000` | 176 | 0.464, 0.759, 10.870 | 14.3 | 6, 7, 86.5 s | 340 (361, 341), 431.9 s, 1, 2, 459.1 s | 5.31 |
| `s1_20000` | 96 | 1.119, 1.625, 12.023 | 7.4 | 13, 13, 202.2 s | 687 (716, 688), 1579.5 s, 1, 2, 1611.9 s | 7.97 |
| `s5t3_2000` | 244 | 0.569, 1.026, 27.080 | 26.4 | 15, 16, 468.3 s | 506 (585, 507), 895.5 s, 1, 2, 990.8 s | 2.12 |

- Same optimum in all four cases. Every fit has convergence 0. The log-likelihoods agree to the six printed decimals,
  the estimates differ by at most 1.64e-06 standard errors (`s5t3_2000`), and the standard errors differ by at most
  1.39e-06 in relative terms. Phase 1 ended with "relative convergence (4)" in every case, within 8e-06 log-likelihood
  units of the optimum, so phase 2 took one Newton step and two Hessians (at its start point and at the point after the
  step, which also gives the standard errors).
- On the mini model the quasi-Newton start is slower, by a factor of 2.12 to 7.97, because a Hessian costs only 7 to 26
  gradients there. The break-even is the Hessian cost at which the extra function and gradient evaluations equal the
  Hessians saved: 97, 111, 105 and 58 gradients in the four cases (for `s3_5000`: 356 extra function evaluations at
  0.464 s plus 336 extra gradients at 0.759 s is 420.2 s, over 5 Hessians saved is 84.0 s, or 111 gradients). The
  production ratios of 2,011 and 2,793 are 18 to 48 times those break-even values.
- The mini-model counts at the production per-evaluation times (an illustration, since the counts of a production stage
  are not measured). Stage 3 with the `s3_5000` counts: plain 7 x (0.592 + 2.077 + 4177.434) = 29,261 s (8.13 hours),
  quasi-Newton start 361 x 0.592 + 341 x 2.077 + 2 x 4180.103 = 9,282 s (2.58 hours). Stage 6 with the same counts: 56,268 s
  (15.63 hours) against 17,327 s (4.81 hours). Stage 6 with the `s5t3_2000` counts: 128,615 s (35.73 hours) against
  17,972 s (4.99 hours).
- What is not measured: the number of quasi-Newton iterations at production size. The mini cases need 1.7 to 7.2
  iterations per free parameter (303 / 176 to 687 / 96), and the count does not follow the number of free parameters
  (the 96-parameter measurement system needs the most). Phase 1 is bounded by the 5,000 function evaluations of the
  existing limit, which is at most 13,345 s in Stage 3 (5,000 x 2.669, the cost of 3.19 Hessians) and 18,120 s in
  Stage 6 (5,000 x 3.624, the cost of 2.26 Hessians). At the limit phase 2 starts from the point reached.
- Shape of phase 1. In the two education cases the log-likelihood is within 0.01 of the optimum after 178 and 185
  iterations, and the remaining 125 and 155 iterations bring it to the default tolerance. The measurement system is
  the hard case for the quasi-Newton update: it is more than 10 log-likelihood units below the optimum until iteration 589 of 687.
  `quasi_newton_max_iter` caps phase 1 for a user who wants to hand over earlier.
- Files: `results/t11/<case>_<mode>.log` and `.rds`, `results/t11/t11_fits.csv`, `results/t11_run.log`.

## T12 (December 8, 2026): a finite-difference Hessian from the analytical gradient (`run_t12.sh`, `t12_fd_hessian.R`)
- Why: a Hessian built by differencing the analytical gradient costs one gradient per free parameter (forward
  differences) or two (central), whatever the analytical Hessian costs. In production one analytical Hessian costs
  2,011 gradients in Stage 3 and 2,793 in Stage 6 (T11), so the question is whether the differenced Hessian is accurate
  enough for `nlminb` and for the standard errors.
- Setup: the four cases of T11, the `R CMD INSTALL` (-O2) build of the committed 1.8.5 source. One process holds the
  C++ model for the whole sample, and L, G and H are timed there on one core. The gradients of a differenced Hessian run
  in forked children, 6 at a time. Steps: `sqrt(eps) * max(1, |x|)` forward, `eps^(1/3) * max(1, |x|)` central. The
  result is the average of the difference matrix and its transpose. The harness reproduces the T11 log-likelihood at
  the estimates and at the start values in all four cases (to the six and four printed decimals).
- Measures: "scaled error" is the largest element error in units of `sqrt(|H_ii H_jj|)`. "SE gap" is the largest relative
  difference between the standard errors of the differenced and the analytical Hessian. "Step gap" is the relative
  Euclidean distance between the two Newton steps at the default start values.

| Case | Free | L, G, H on one core (s) | H / G | Forward: core-seconds (n x G), ratio to H, wall on 6 cores | At the estimates, forward: scaled error, SE gap | At the estimates, central: scaled error, SE gap | At the start values, forward: scaled error, step gap |
|---|---|---|---|---|---|---|---|
| `s3a_20000` | 176 | 0.142, 0.248, 3.992 | 16.1 | 43.6, 10.9, 8.2 s | 4.21e-08, 6.20e-08 | 2.20e-10, 1.09e-10 | 2.75e-07, 4.37e-06 |
| `s3_5000` | 176 | 2.402, 4.128, 57.514 | 13.9 | 726.5, 12.6, 128.0 s | 4.27e-08, 6.88e-08 | 1.89e-10, 1.06e-10 | 1.64e-07, 2.46e-06 |
| `s1_20000` | 96 | 4.268, 8.176, 68.872 | 8.4 | 784.9, 11.4, 151.1 s | 2.12e-07, 9.85e-08 | 2.58e-10, 1.23e-10 | 9.13e-05, 5.48e-05 |
| `s5t3_2000` | 244 | 3.286, 5.932, 150.939 | 25.4 | 1447.4, 9.6, 260.0 s | 6.28e-08, 8.66e-07 | 4.55e-10, 1.74e-09 | 6.83e-06, 1.47e-04 |

- `nlminb` from the default start values with the analytical gradient and the forward-difference Hessian, under the
  bounds and limits of `estimate_model_rcpp()`, against the T11 run with the analytical Hessian:

| Case | Differenced Hessian: convergence, iterations (f, g), Hessians, wall on 6 cores | Analytical Hessian (T11): iterations (f, g) | Log-likelihood gap | Estimate gap (SE) | SE gap |
|---|---|---|---|---|---|
| `s3a_20000` | 0, 6 (7, 7), 7, 59.4 s | 6 (7, 7) | 1.22e-09 | 3.73e-11 | 2.61e-08 |
| `s3_5000` | 0, 6 (7, 7), 7, 1024.5 s | 6 (7, 7) | 5.82e-11 | 1.23e-10 | 6.36e-08 |
| `s1_20000` | 0, 15 (23, 15), 15, 2338.6 s | 13 (21, 13) | 3.26e-09 | 9.37e-07 | 5.91e-08 |
| `s5t3_2000` | 0, 15 (20, 16), 16, 4478.9 s | 15 (20, 16) | 2.91e-11 | 2.27e-09 | 1.08e-06 |

- The differenced Hessian is accurate enough for both uses. All four runs have convergence 0, three take the iteration
  and evaluation counts of the analytical run, and the measurement system takes 15 iterations against 13. The estimates
  differ from the analytical run by at most 9.37e-07 standard errors, and the standard errors from the forward
  differences by at most 1.08e-06 in relative terms. Central differences bring the SE gap to 1.74e-09 or less at twice
  the cost.
- On the mini model the differenced Hessian is the slower one, by a factor of 9.6 to 12.6, because an analytical
  Hessian costs only 8 to 25 gradients there and the differenced one costs 96 to 244. The rule is general: forward
  differences are cheaper when H / G exceeds the number of free parameters. In production H / G is 2,011 (Stage 3)
  and 2,793 (Stage 6), so they are cheaper for a stage with fewer free parameters than that. One forward-difference
  Hessian costs 207.7 s per 100 free parameters in Stage 3 (100 x 2.077) and 287.7 s in Stage 6 (100 x 2.877), against
  4,177 s and 8,035 s for the analytical one. The free-parameter counts of the production Stages 3 and 6 are not
  recorded in these notes, so the production ratio is not computed here.
- What is not measured: accuracy at production size (more parameters, more observations, weaker identification of some
  parameters), and a differenced Hessian inside the package. The script calls `stats::nlminb` directly with the
  package's likelihood and gradient.
- Files: `results/t12/t12_fd.csv`, `results/t12/<case>.rds`, `results/t12_run.log`.

## T13 (December 8, 2026): `nlminb` without any Hessian, `use_hessian = "never"` (`run_t13.sh`, `t13_no_hessian.R`)
- Why: a bootstrap sample needs point estimates only, and in production one analytical Hessian costs 2,011 gradients in
  Stage 3 and 2,793 in Stage 6 (T11). factorana 1.8.7 adds `estimate_model_rcpp(use_hessian = "never")`: the
  quasi-Newton run of T11 (analytical gradient, no `hessian` argument) is the whole estimation, the call evaluates no
  Hessian, and the result has no standard errors. The question is how close that run ends to the fit with the Hessian.
- Setup: the four cases of T11 from the same default start values, against the T11 fits with the analytical Hessian
  (`results/t11/<case>_newton.rds`). The library is an `R CMD INSTALL` (-O2) build of the 1.8.5 C++ source with the R
  code of `use_hessian`, in a scratch directory, so the logs show "1.8.5". Default tolerances, bounds and limits of
  `estimate_model_rcpp()`. The runs used 2 or 4 cores while other jobs ran on the machine, so the wall times are not
  comparable with T11 (8 cores) or across cases.

| Case | Free | Convergence, message | Iterations (f, g) | Hessians | Log-likelihood gap | Estimate gap (SE): largest, parameter, median | Largest gradient element at the end | Cores, wall |
|---|---|---|---|---|---|---|---|---|
| `s3a_20000` | 176 | 0, relative convergence (4) | 311 (327, 312) | 0 | 2.47e-06 | 1.26e-03, `HS_track_c3_intercept`, 8.91e-05 | 2.22e-02 | 2, 78.2 s |
| `s3_5000` | 176 | 0, relative convergence (4) | 335 (355, 336) | 0 | 2.07e-06 | 1.17e-03, `HS_track_c3_intercept`, 9.58e-05 | 1.45e-02 | 2, 1242.2 s |
| `s1_20000` | 96 | 0, relative convergence (4) | 698 (743, 699) | 0 | 1.30e-05 | 4.27e-03, `g_gpahs_HS_track4`, 1.55e-04 | 7.45e-02 | 4, 2257.9 s |
| `s5t3_2000` | 244 | 0, relative convergence (4) | 495 (544, 496) | 0 | 2.19e-06 | 1.67e-03, `HS_track_c3_type_3_intercept`, 1.90e-04 | 1.26e-02 | 4, 1326.9 s |

- The run without a Hessian ends at the optimum of the run with it, to a precision that suits point estimates. All four
  fits have convergence 0 and evaluate no Hessian. The log-likelihood is at most 1.30e-05 below the T11 value
  (`s1_20000`), the largest estimate gap is 4.27e-03 standard errors, and the median gap is 8.91e-05 to 1.90e-04 standard
  errors. The gap is larger than the 1.64e-06 standard errors of the two-phase run in T11, because no Newton step follows.
- For a bootstrap the gap is small against the sampling variation of the estimates. An optimization error of 4.27e-03
  standard errors that is independent across samples raises a bootstrap standard error by a factor of
  sqrt(1 + 0.00427^2) = 1.000009. The independence across samples is an assumption and is not tested here.
- Counts. The runs take 1.8 to 7.3 iterations per free parameter (311 / 176 to 698 / 96), as phase 1 of T11 did (303,
  340, 687 and 506 iterations there against 311, 335, 698 and 495 here). The two sets of runs differ in the number of
  workers, which changes the order of summation of the likelihood. Whether that explains the 5 to 11 iterations of
  difference is not tested.
- The mini-model counts at the production per-evaluation times (an illustration, as in T11, since the counts of a
  production stage are not measured). Stage 3 with the `s3_5000` counts: 355 x 0.592 + 336 x 2.077 = 908 s (0.25
  hours), against 29,261 s (8.13 hours) for plain `nlminb` and 9,282 s (2.58 hours) for the quasi-Newton start. Stage 6
  with the `s5t3_2000` counts: 544 x 0.747 + 496 x 2.877 = 1,833 s (0.51 hours), against 128,615 s (35.73 hours) and
  17,972 s (4.99 hours).
- What is not measured: a bootstrap sample started at the full-sample estimates (`init_params`), which is the
  production use and should need fewer iterations than a run from the default start values, and the iteration count at
  production size. A `"never"` run that stops at a limit returns its convergence code without the eigenvector restart.
- Package tests: `tests/testthat/test-use-hessian.R` (7 tests, 85 expectations).
- Files: `results/t13/<case>_never.log` and `.rds`, `results/t13/t13_fits.csv`, `results/t13_run.log`.

### T13 addendum (December 8, 2026): a bootstrap sample started at the full-sample estimates (`t13b_bootstrap_start.R`, `t13c_fixed_hessian.R`)
- Why: the production use of a run without a Hessian is the bootstrap, where each sample starts at the full-sample
  estimates (`init_params`). The question is how many evaluations such a sample needs with the Hessian, without it,
  and with the full-sample Hessian handed to `nlminb` as a constant.
- Setup: the -O2 build of the 1.8.7 source. Samples 1 to 5 of `generate_bootstrap_samples(dat, R = 20, seed = 13)` for
  the adaptive education stage (`s3a_20000`, 176 free parameters), and samples 1 and 2 for the measurement system at
  N = 5,000 (`s1_5000`, 96 free parameters, full-sample fit `results/r_s1_5000.rds`). `bootstrap_fit_sample()` runs each
  sample with `use_hessian = "always"` (the reference) and `"never"`, on 2 and 3 cores. The third run calls
  `stats::nlminb` directly on one core, with the analytical gradient and `hessian = function(x) solve(cov_free)` of the
  full-sample fit, under the bounds and limits of `estimate_model_rcpp()`. Its harness reproduces the log-likelihood of
  the reference fit at the reference estimates within 3e-09 in all seven samples.
- Simplification: the fixed earlier stage and the factor scores of `s3a_20000` are those of the full sample in every
  run. A production bootstrap takes them from the sample's own earlier fits.
- The start is a typical bootstrap distance from the optimum: the median parameter starts 0.62 to 0.92 standard errors
  away, and the farthest one 2.5 to 4.2.

| Case | Samples | With the Hessian: iterations, Hessians | Without (`"never"`): iterations (f, g) | Full-sample Hessian fixed: iterations (f, g) | Estimate gap to the run with the Hessian (SE), largest per sample: `"never"` | Fixed |
|---|---|---|---|---|---|---|
| `s3a_20000` | 5 | 3, 4 in every sample | 255 to 366 (275 to 379, 256 to 366) | 4 (5, 5) in every sample | 1.23e-03 to 2.34e-03 | 4.74e-05 to 2.68e-04 |
| `s1_5000` | 2 | 5, 5 and 6 | 567 and 596 (580 and 619, 568 and 596) | 8 and 9 (9 and 11, 9 and 10) | 1.04e-03 and 1.48e-03 | 6.55e-04 and 9.68e-04 |

- Every run has convergence 0, and the runs without a Hessian end with "relative convergence (4)". The log-likelihood
  gap to the reference is 2.0e-06 to 7.0e-06 for `"never"` and 1.9e-08 to 1.1e-06 for the fixed Hessian.
- The good start does not shorten the quasi-Newton run. From the full-sample estimates it takes 255 to 366 iterations
  in `s3a_20000`, against 311 from the default start values (T13), and 567 and 596 in the measurement system. The
  quasi-Newton approximation of the Hessian starts from scratch in every run, wherever the parameters start.
- The full-sample Hessian as a constant replaces that approximation with a matrix that is already close to the
  Hessian of the sample. The run then takes 5 gradients in `s3a_20000` and 9 or 10 in `s1_5000`, evaluates no Hessian,
  and ends closer to the reference than the `"never"` run in all seven samples.
- The sample counts at the production per-evaluation times of Stage 3 (an illustration, as in T11), per bootstrap
  sample with the `s3a_20000` counts: with the Hessian 4 x (0.592 + 2.077 + 4177.434) = 16,720 s (4.64 hours), without
  it 337.2 x 0.592 + 325.2 x 2.077 = 875 s (0.24 hours, mean counts of the five samples), and with the full-sample
  Hessian fixed 5 x (0.592 + 2.077) = 13.3 s.
- What is not measured: the fixed Hessian at production size and in a model with types, samples whose earlier-stage
  parameters and scores are their own (which moves the Hessian of a later stage away from the full-sample one), and a
  fixed-Hessian option inside the package. `nlminb` judges convergence with the Hessian it is given, and the largest
  gradient element at the end of the fixed-Hessian runs is 2.4e-03 to 4.7e-02.
- Files: `results/t13/t13b_bootstrap_start.csv`, `results/t13/t13c_fixed_hessian.csv`,
  `results/t13/boot_<case>_<always|never>/sample_<b>.rds`, `results/t13/t13b_s3a.out`, `results/t13/t13b_s1.out`.

## T14 (December 8, 2026): the simulation of bootstrap samples, units drawn from each sample (`t14_bootstrap_simulation.R`)
- Why: a bootstrap replicate re-estimates the model on a resample of the men, and its simulation should draw the
  simulated men from that resample. `simulate_factor_model()` without `weights` draws them from every row of the data,
  as the legacy `TMinLkhd::Simulate()` does, so the simulated covariates are the same in every replicate. (The legacy
  code never reads the bootstrap frequencies in its draw. With `UseWeights()` it accepts a drawn row with probability
  weight / largest weight, `libraries/TMinLkhd.cc`, lines 3230 to 3260. The mini model has no weight variable, so its
  rows are drawn with one probability. Since 1.8.8 the R function also draws in proportion to the weight variable of
  a model that has one.) 1.8.7 adds
  `bootstrap_simulate_sample()`, which passes the frequencies of the sample as `weights`. The questions are whether
  the common random numbers survive the weighted draw, and how much simulation noise the draw of men adds to a
  standard deviation taken across samples.
- Setup: the model and parameters of T10 (mini model with 3 types, 28 components, 344 parameters, N = 2,000 base
  rows, the legacy typed estimates). The parameters are held fixed, so every difference across samples comes from
  the men drawn. 200 samples from `generate_bootstrap_samples(dat, R = 200, seed = 14, id_var = "id")`, each simulated
  in the legacy layout with the same seed, at n = 1, 4, 16 and 64 times N units. One core, the 1.8.7 source.
- Common random numbers. In a simulation of 20,000 units, the 42 columns that hold draws (3 factors, 2 type
  indicators, 37 shock columns) are identical in the simulation of the full sample, of sample 1 and of sample 2. No
  unit of sample 1 comes from a row with frequency 0, and 0.03 percent of its units have the row they have in the
  full-sample simulation. In 1.8.6 two weighted simulations shared these draws, and a weighted and an unweighted
  simulation shared none.

| Statistic (value at n = 64 N) | SD across samples at n = N | 4 N | 16 N | 64 N | Ratio of 4 N to 64 N | 16 N to 64 N |
|---|---|---|---|---|---|---|
| Share in track 4 (0.2102) | 0.00382 | 0.00217 | 0.00127 | 0.00106 | 2.05 | 1.20 |
| Share applying (0.5428) | 0.00545 | 0.00348 | 0.00247 | 0.00219 | 1.59 | 1.13 |
| Mean `wage1` (1.975) | 0.00389 | 0.00314 | 0.00275 | 0.00273 | 1.15 | 1.01 |
| Mean `wage1` in track 4 (2.434) | 0.01119 | 0.00597 | 0.00355 | 0.00245 | 2.44 | 1.45 |
| Mean `wage1` in track 4, type 1 (2.594) | 0.01441 | 0.00822 | 0.00470 | 0.00302 | 2.73 | 1.56 |
| Share in track 4 and type 1 (0.0823) | 0.00193 | 0.00102 | 0.00059 | 0.00037 | 2.78 | 1.60 |

- Without `weights` every sample returns the same table at fixed parameters, so each of these standard deviations is
  0. With the frequencies they are positive: this is the sampling variation of the covariates that the unweighted
  simulation leaves out. With 200 samples a standard deviation has a standard error of about 5 percent of its value
  (1 / sqrt(2 x 199) = 0.050).
- The draw of men adds simulation noise that the common random numbers do not remove. Unit `i` keeps its factors and
  shocks, but it takes the covariates of another man in each sample, and a discrete outcome then changes for part of
  the units. The variance across samples is close to a + c / n. A least-squares line through the four variances gives,
  for the share in track 4, a standard deviation of 0.00098 at infinite n and c = 0.0275 (16.5 percent of the variance
  of the indicator, 0.2102 x 0.7898 = 0.1660). For the share applying it gives 0.00220 and c = 0.0502 (20.2 percent of
  0.5428 x 0.4572 = 0.2482). The noise is larger for statistics conditional on a simulated choice (the three
  track-4 rows) than for the mean wage of all units.
- Two yardsticks for the size. First, against the covariate part itself the noise is large at small n: at n = 4 N the
  standard deviation of the track-4 share is 2.05 times its value at n = 64 N. Second, against the sampling variance
  of a share observed in N men, p (1 - p) / N, it is small: c / n is at most p (1 - p) / n, so the noise is at most
  N / n of that variance, and 16.5 to 20.2 percent of that bound for the two shares here. At infinite n the standard
  deviation of the track-4 share is 0.107 of the binomial standard deviation at N = 2,000 (0.00098 against
  sqrt(0.1660 / 2000) = 0.00911), and that of the share applying is 0.198 of it (0.00220 against 0.01114).
- For a production run the bound is N / n with the run's own numbers: a simulation of n = 7 N units puts the noise
  at no more than 0.14 (1 / 7) of the sampling variance of the corresponding share.
- What is not measured: a bootstrap in which each sample is re-estimated. T14 holds the parameters fixed, so it gives
  the covariate part and the simulation noise, and not their size next to the variation of the estimates.
- Speed: 200 samples of 128,000 units take 199 s on one core (1.0 s per sample).
- Files: `results/t14/t14_bootstrap_simulation.csv`, `results/t14/t14.out`.
