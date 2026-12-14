# factorana 1.8.11

## Bug fixes

* **A fixed parameter holds the value of its definition, whatever the starting
  values hold.** The C++ model takes the value of a fixed parameter from the
  vector it is built with, and `estimate_model_rcpp()` built it from
  `init_params`. A start vector with another value at a fixed position
  therefore replaced the fixed value, and the fit converged with code 0 and
  reported the start value. Four kinds of fixed parameter were affected: a
  coefficient fixed by `fix_coefficient()`, a type intercept fixed by
  `fix_type_intercepts()`, a parameter held fixed through `previous_stage`, and
  a factor variance that no loading identifies. In a check with a coefficient
  fixed at 1.5 and a start value of 0.9, the fit held 0.9. The values are now
  taken from the model definition before any C++ model is built: the value of
  `fix_coefficient()` or `fix_factor_param()`, 0 for a fixed type intercept, the
  estimate of `previous_stage`, and 1 for a factor variance that no loading
  identifies. A parameter tied by an equality constraint follows its primary,
  as before. A fit started without `init_params`, or from the estimates of an
  earlier fit of the same model, is unchanged.
* **A later stage of a bootstrap sample keeps the earlier stage of its own
  sample.** A later stage of a sample is chained on the sample's own earlier
  fit (`previous_stage = fit1_b`). Started from the full-sample estimates of
  that stage (`init_params = full_fit2$estimates`), it held the full-sample
  values of the earlier stage. In a check with two stages, 600 rows and 40
  samples, 40 of 40 second-stage fits held the full-sample first-stage values.
  Across those fits the standard deviation of each first-stage parameter was 0
  (0.034 to 0.078 across the first-stage fits of the samples), and the
  bootstrap standard error of the second-stage loading was 0.028 against 0.036
  for fits started from the package's own values. The two starts now give the
  same fit in 40 of 40 samples (largest difference in the log-likelihood
  5e-12). **Sample fits of a later stage that were made with 1.8.10 or earlier
  from such a start need to be estimated again.** Such a fit can be recognized:
  its estimates at the parameters of the earlier stage equal the full-sample
  values, not those of the sample's own earlier fit. A later stage started
  without `init_params` was right.
* **A loading fixed at a nonzero value other than 1 leaves the factor variance
  free, in R as in the C++ model.** `initialize_parameters()` treated the
  variance as identified only by a loading fixed at 1, and the C++ model by any
  loading fixed at a nonzero value. With a loading fixed at 0.5 and no
  `init_params`, R held 8 free parameters and the C++ model 9, and the fit
  returned its estimates one position off with convergence code 0 and two R
  warnings. Both now use the rule of the C++ model. The fit with a loading at
  0.5 is the fit with the loading at 1 in other units: the same
  log-likelihood, four times the factor variance and half the free loadings.
  Models whose fixed loadings are 0 or 1 are unchanged.
* `estimate_model_rcpp(evaluate_only = TRUE, verbose = TRUE)` stopped with an
  object-not-found error. It now runs.

## Changes

* **A factor variance that no loading identifies is fixed at 1.** A start value
  used to set it. `fix_factor_param(fm, c(factor_var_1 = v))` sets another
  normalization.
* `initialize_factor_model_cpp()` holds a coefficient fixed by
  `fix_coefficient()` and a type intercept fixed by `fix_type_intercepts()` at
  the value of their definition, whatever its `init_params` holds, as it
  already did for `fix_factor_param()`. It reads the values of `previous_stage`
  and of a fixed factor variance from the vector, which
  `estimate_model_rcpp()` sets first.
* With `verbose = TRUE`, `estimate_model_rcpp()` names the fixed parameters
  whose starting value was replaced. `init_params` itself is not changed.

## Tests

* `test-fixed-parameters-start-values.R` gives each kind of fixed parameter a
  start value other than its fixed value and requires the log-likelihood, the
  gradient and the reported estimates of the fit started at the fixed values.
  It covers `fix_coefficient()` and `fix_type_intercepts()` (also per
  alternative of a multinomial logit), `fix_factor_param()`, the fixed factor
  variance, an equality constraint, every parameter of a `previous_stage`, an
  estimation with one core and with two, a two-stage bootstrap sample, and a
  loading fixed at 0.5.

# factorana 1.8.10

## Bug fixes

* **`simulate_factor_model()` uses the type intercepts of a structural
  equation.** In an `SE_*` structure with `n_types > 1` the simulator did not
  read `se_intercept_type_<t>`, so every type had the outcome factor of the
  reference type. The type of a unit is now drawn from the factors without that
  intercept, as the likelihood computes the type probabilities, and the outcome
  factor of the unit is then shifted by the intercept of its type. In a check
  with 200,000 simulated units and an intercept of 2.0 for type 2, the
  regression of the outcome factor on the input factor and the type-2 indicator
  gives 2.004 for the indicator (it gave 0.004). The shift draws no random
  number.
* **`simulate_factor_model()` uses the quadratic and interaction factor terms
  of a component.** A component with `factor_spec = "quadratic"`,
  `"interactions"` or `"full"` was simulated from its linear factor terms only.
  The index now holds `<comp>_loading_quad_<k>` times the square of factor `k`
  and `<comp>_loading_inter_<j>_<k>` times the product of factors `j` and `k`,
  for every component type. In a check with 200,000 simulated units, the
  regression of a linear outcome on the factors and their products gives 0.226,
  0.036 and -0.297 for true second-order loadings of 0.227, 0.034 and -0.296 (it
  gave -0.000, 0.002 and -0.000). The legacy layout holds the sum of these terms
  in the detail column `sim_<name>_Vfacprod`, after the `_Vfac<k>` columns, for
  these components only.
* **`simulate_factor_model()` simulates an SE structure with a mixture of
  normals.** The simulator stopped on such a model (`factor_var_1` not found).
  It now draws the input factors from the mixture and the residual of the
  structural equation from one normal, as the likelihood does.
* **A start value does not replace the value of `fix_factor_param()`, and the
  caller's vector of start values is not changed.** With `init_params` holding
  another value than the fixed one, the C++ initializer wrote the fixed value
  into the vector it received, which was the caller's own vector. A one-core
  fit therefore changed that vector in place, and a parallel fit reported the
  start value as the estimate of the fixed parameter although the likelihood
  used the fixed value. In a check with a parameter fixed at 0 and a start
  value of -0.125, the two-core fit reported -0.125 with the log-likelihood of
  the one-core fit, and it now reports 0. The fixed value is now set in R on a
  copy, and the C++ initializer works on a copy of the vector. Fits whose start
  values hold the fixed value, such as the estimates of an earlier fit of the
  same model, are unchanged.

## Changes

* `estimate_model_rcpp(evaluate_only = TRUE)` names the gradient, the Hessian
  and `par_free` by parameter.
* For the same seed, a model without typed SE intercepts, second-order factor
  terms or an SE mixture simulates the data of 1.8.9: 14 of 14 comparisons
  (seven model systems, two layouts) are identical.

## Known issue

* **The analytical gradient of an SE structure with a mixture of normals is
  wrong for the mixture parameters.** At one parameter vector with 4,000 rows,
  the analytical gradient of `mix2_factor_var_1` and of `mix1_factor_mean_1` is
  exactly 0 where central differences of the log-likelihood give 26.0 and 30.7,
  and the two disagree for `mix1_factor_var_1` (53.9 against 27.9) and
  `mix1_logweight` (-1.2 against 16.6). The gradient of `se_linear_1` agrees
  (117.240 against 117.241), and so does the log-likelihood value with the
  simulated data. Such a model should not be estimated until the derivatives
  are corrected. The two skipped tests in `test-mixture.R` state this cause.

## Tests

* `test-simulate-every-parameter.R` changes each parameter of a model in turn
  and requires the simulated data to change, for eleven model systems and both
  layouts. On the 1.8.9 simulator it flags the typed SE intercepts and the
  second-order loadings, and the SE mixture stops. The file also scores
  simulated data with the likelihood at the parameters of the simulation. With
  4,000 units, the statistic is 44.3 for the SE structure with types (28
  degrees of freedom, 0.999 critical value 56.9) and 68.1 for the components
  with a `factor_spec` (79 degrees of freedom, critical value 123.6). Data from
  the 1.8.9 simulator give 997 and 1,031.
* `test-fix-factor-param.R` has a case with a start value other than the fixed
  value, with one core and with two.

# factorana 1.8.9

## Bug fixes

* **A parallel fit with factor-mean covariates or SE covariates is the one-core
  fit.** With `num_cores > 1` each worker builds its model from its own block
  of rows, and the C++ initializer centered a covariate of the factor model
  (`factor_covariates`, `se_covariates`) at its mean over the rows it received.
  The factor mean was therefore centered within each block, and the parallel
  likelihood was another function than the one-core likelihood. The centering
  values are now computed once over all rows in `estimate_model_rcpp()` and
  passed to every worker. In a check with 2,000 rows, one factor-mean covariate
  and four workers, the four-core estimates now equal the one-core estimates to
  2e-16 in either row order. Before the fix, rows in random order gave a
  log-likelihood 0.64 lower at the same parameters and estimates within 0.02
  standard errors of the one-core fit. Rows sorted by the covariate gave a
  log-likelihood 433 lower, a factor variance of 0.910 against 0.610 (11.3
  standard errors) and a coefficient of 0.717 against 0.633 (4.1 standard
  errors), with convergence code 0 in both fits. A covariate that is constant
  within a block of rows (a 0/1 variable in sorted data) stopped the parallel
  fit with a near-zero variance error, and it is now estimated. A model
  without such covariates is unchanged, and so is every one-core fit.
* **`simulate_factor_model()` uses the covariates of the factor model.** The
  simulator drew every factor with mean zero, so a model with
  `factor_covariates` or `se_covariates` was simulated without them. The factor
  mean of a unit is now shifted by the covariates of its base row, as in the
  likelihood, and the standard layout carries these covariates. In a check with
  200,000 simulated units, the regression of the simulated factor on the two
  covariates gives 0.600 and -0.496 for true coefficients of 0.6 and -0.5 (it
  gave 0.000 and 0.004). The shift draws no random number, so the draws of a
  model without such covariates are unchanged.

## Changes

* **The centering values belong to the fit.** A fit returns them in
  `covariate_centers` (`NULL` for a model without such covariates).
  `vcov_factorana()`, `estimate_factorscores_rcpp()` and
  `simulate_factor_model()` read them from the fit, so factor scores for a
  subset of the rows, or for one row, are the scores those rows get in the
  whole sample. A stage chained with `previous_stage` centers at the values of
  the earlier stage, whose fixed parameters were estimated with them.
  `estimate_model_rcpp(covariate_centers = )` sets the values, and
  `initialize_factor_model_cpp()` has the same argument for code that builds a
  model on a part of the sample.
* **A bootstrap sample is centered at the mean over its units.**
  `bootstrap_fit_sample()` centers a covariate at its mean over the units of
  the sample, counting a row as often as it was drawn, which is the centering
  of the fit on the expanded data (largest difference in the estimates 5.7e-13
  in a check with 400 rows). The mean over the distinct rows of the sample
  moved the intercepts by up to 0.0007 (0.01 standard errors) in that check.
* **A missing value in a factor-mean or SE covariate stops with an error.** The
  covariate enters the factor distribution of every observation, and a missing
  value made the likelihood missing.
* **`estimate_model_rcpp(evaluate_only = TRUE)` evaluates without optimizing.**
  The call returns the log-likelihood, the gradient and the Hessian at the
  starting values, from the functions the optimizer calls, so a parallel call
  evaluates them across its workers.

## Tests

* **One core against several.** `test-parallel-likelihood.R` evaluates the
  log-likelihood, the gradient and the Hessian at one parameter vector with
  one, two and three cores, on rows sorted by a covariate, for eight model
  systems: mixed component types with weights, two correlated factors,
  factor-mean covariates, a structural equation with covariates, latent types,
  a mixture of two normals, adaptive quadrature and components fixed by an
  earlier stage. Every element of the gradient and of the upper triangle of the
  Hessian is compared. With workers that center on their own rows, the two
  cases with covariates of the factor model fail and the other six pass.

# factorana 1.8.8

## Bug fixes

* **`simulate_factor_model()` draws the units of a weighted model in proportion
  to its weight variable.** The function read its `weights` argument only, so a
  model defined with `define_model_system(weights = )` was simulated from rows
  drawn with one probability. A call without `weights` now draws a row in
  proportion to the weight variable of the model. The legacy
  `TMinLkhd::Simulate()` draws the same way after `UseWeights()`: it accepts a
  drawn row with probability weight / largest weight. In a check with 600 rows
  and a weight that rises with the covariate, the mean covariate among 200,000
  simulated units is 0.772, against 0.768 for the weighted mean of the data. In
  1.8.7 it was -0.022, against -0.025 for the unweighted mean. `data` must hold
  the weight variable, and the function stops when it does not. The `weights`
  argument replaces the weight variable, and `weights = rep(1, nrow(data))`
  draws every row with the same probability. A model without a weight variable
  is simulated as in 1.8.7.

* **The fit of a bootstrap sample keeps the weight variable of the model.**
  `bootstrap_fit_sample()` replaced the weight variable with the frequencies of
  the sample, so the fit of a sample of a weighted model left the weights out.
  The weight of a row is now its frequency times the weight variable, as in the
  legacy likelihood, which multiplies the contribution of an observation by
  both. In the same check the estimates of a sample equal the fit on the
  expanded data (each row repeated by its frequency, with the weight variable)
  to 1.9e-11. In 1.8.7 they differed from it by up to 0.089, which is 2.2
  standard errors. `bootstrap_factorana()` and
  `bootstrap_factorana_multistage()` call the same function. Samples of a
  weighted model estimated with an earlier version need to be estimated again,
  and samples of a model without a weight variable are unchanged. The saved fit
  names the weight variable of its model in `bootstrap_model_weights`.

* **`bootstrap_simulate_sample()` draws a row in proportion to its frequency
  times the weight variable of the model.** These are the weights of the rows
  in the fit of the sample. In the check, the mean covariate among 200,000
  units simulated for one sample is 0.784, against 0.783 for the mean of the
  data weighted by frequency times weight and -0.043 for the mean weighted by
  frequency alone. The legacy simulation uses the weight variable in its draw
  and never the bootstrap frequencies. For a model without a weight variable
  the function draws by frequency, as in 1.8.7.

* **Correction of the 1.8.7 entry.** That entry said that a call of
  `simulate_factor_model()` without `weights` draws from every row of the data
  as the legacy `TMinLkhd::Simulate()` does. The legacy code draws every row
  with the same probability only for a model without a weight variable, and the
  entry now says so.

# factorana 1.8.7

## New features

* **`use_hessian` chooses how `nlminb` uses the analytical Hessian.**
  `estimate_model_rcpp(use_hessian = )` takes one of three values. `"always"`
  (the default) is the usual run, with one analytical Hessian per iteration.
  `"after_quasi_newton"` is the two-phase run of 1.8.5, and
  `quasi_newton_start = TRUE` remains a synonym for it. `"never"` makes the
  quasi-Newton run the whole estimation: `nlminb` receives the analytical
  gradient and no Hessian, and the call evaluates no Hessian at all. The result
  then has `NA` standard errors for the free parameters and no `cov_free`,
  `print()` and `summary()` say so, and `vcov_factorana()` stops with a message
  that names the option. The value is meant for fits that need the point
  estimates only, such as the fits of bootstrap samples, and
  `bootstrap_fit_sample(..., use_hessian = "never")` passes it on. A `"never"`
  run that does not converge returns its convergence code without the
  eigenvector restart, which needs a Hessian. In the four cases of the
  `validation/hjv_mini` model (96 to 244 free parameters) a `"never"` run from
  the default start values ends with convergence 0 after 311 to 698 iterations,
  at most 1.3e-05 log-likelihood units and 0.0043 standard errors from the run
  with the Hessian.

* **`bootstrap_simulate_sample()` simulates a bootstrap sample from its own
  observations.** `bootstrap_simulate_sample(object, data, samples, sample_id,
  ...)` reads the frequencies of sample `sample_id` from the saved table and
  passes them to `simulate_factor_model()` as `weights`. A simulated unit then
  takes its covariates from a row drawn in proportion to the number of times
  the row enters the sample, and a row the sample leaves out is never drawn.
  The function checks that `data` are the rows the samples were drawn for, and
  it stops when `object` is the fit of another sample. A call of
  `simulate_factor_model()` without `weights` draws the units from every row of
  the data, whatever sample the estimates come from, as the legacy
  `TMinLkhd::Simulate()` does (the legacy code draws a row in proportion to the
  weight variable of a model that has one, and with one probability
  otherwise). The simulated covariates are then the same in
  every sample, and a standard error taken over the samples leaves out their
  sampling variation. `simulate_factor_model()` now warns when it receives a
  fit of `bootstrap_fit_sample()` and no `weights`.

## Bug fixes

* **The factor, type and shock draws of `simulate_factor_model()` do not
  depend on `weights`.** A call with `weights` left the random-number stream at
  another point than a call without, because the two draws of the base rows
  read different amounts of it. With one seed, two weighted simulations shared
  every factor and shock draw, and a weighted simulation shared none with the
  unweighted one. The stream is now put where the unweighted draw leaves it. In
  a simulation of 20,000 units, unit `i` has the same factor, type and shocks
  in the simulation of the full sample and in the simulation of each bootstrap
  sample, and only the row that supplies its covariates differs. A call without
  `weights` returns what 1.8.6 returned. A call with `weights` draws the same
  rows as in 1.8.6 and other factors and shocks.

* **A factor-distribution parameter freed after a fixed stage has the right
  derivatives.** With `define_model_system(previous_stage = , free_params = )`
  and a factor structure other than the structural-equation ones, the
  components of the earlier stage were evaluated for their likelihood only.
  The gradient and Hessian of a freed factor variance or correlation then used
  derivative buffers left by another component. In the test model the
  analytical gradient of the freed variance was 5.88 against a
  finite-difference value of -10.86. The fixed components are now evaluated
  with their derivatives whenever a free factor variance, correlation, mixture
  or factor-mean parameter needs them. Fits that free no parameter of the
  factor distribution are unchanged, and so are structural-equation fits.

* **`free_params` rejects a parameter of an earlier-stage component.** The C++
  model keeps every parameter of a `previous_stage` component fixed, while the
  R side treated a component name in `free_params` as free. The two free sets
  then differed, and the fit returned convergence 0 at a wrong value (a loading
  of 0.526 against 0.822 in the earlier stage, in the test model).
  `define_model_system()` now stops and names the parameters. Parameters of the
  factor distribution are freed as before.

* **`print(summary(fit))` works for a coefficient fixed at 0.** The p-value of
  such a coefficient is missing, and the print method stopped with "missing
  value where TRUE/FALSE needed". The cell is now left empty.

## Performance

* **Fixed components no longer accumulate derivatives.** A component of an
  earlier stage contributes its likelihood only, unless a free parameter of the
  factor distribution needs its derivatives. Its gradient and Hessian blocks
  used to be accumulated into slots that are discarded afterwards. In the
  labor-market stage of the mini-HJV model (294 parameters, 18 free, 28
  components, N = 5,000, one core, `-O2`) a Hessian takes 4.02 s against 9.11 s
  and a gradient takes 2.81 s against 3.33 s, with identical values.

# factorana 1.8.6

## Bug fixes

* **Observation weights hold under adaptive quadrature.** The setup of adaptive
  quadrature reset every observation weight to 1, so a model with `weights` in
  `define_model_system()` and `factor_scores` in `estimate_model_rcpp()` was
  estimated without its weights. The weights are now kept, in a single process
  and on parallel workers. A weighted fit with adaptive quadrature equals the
  fit on the expanded data, as it does at full quadrature. Fits at full
  quadrature are unchanged.

* **An ordered probit no longer reads past its last threshold.** For an
  observation in the top category the likelihood read the parameter slot after
  the last threshold of its model. The value was never used, so no likelihood,
  gradient or estimate changes. When the ordered probit was the last model of
  the system, that slot lay one element past the end of the parameter vector,
  and the read could end the R session with a segmentation fault. The read has
  been in the code since November 2025.

* **`bootstrap_fit_sample()` accepts factor scores for all rows.** The function
  estimates on the rows a sample draws. `factor_scores`, `factor_ses` and
  `init_factor_scores` passed through `...` hold one row per row of `data`, and
  the function now keeps the rows of the drawn observations. Such a call used
  to stop with a size mismatch.

## Changes

* **The bootstrap samples are drawn once and saved as one table.**
  `generate_bootstrap_samples(dir = )` writes `bootstrap_samples.rds`, whose
  `weights` matrix has one row per observation and one column per sample
  (named `"1"` to `"R"`), each cell the number of times the observation enters
  the sample. The call stops when the directory already holds that file, and
  `overwrite = TRUE` draws again. `bootstrap_factorana()` and
  `bootstrap_factorana_multistage()` read the saved file in a later call on the
  same directory and draw nothing, so a restarted run continues with the
  samples of its finished fits. They stop when the saved samples do not fit the
  call (number of rows, `R`, `cluster`, `seed` or `id_var`).

* **`id_var` ties the samples to the rows of the data.**
  `generate_bootstrap_samples(id_var = "id")` stores the identifier of each
  row, and `bootstrap_fit_sample()` stops when the data it receives have other
  identifiers or another row order. Both drivers take `id_var`. A
  `factorana_boot_samples` object prints its size and the first rows and
  columns of the table.

# factorana 1.8.5

## New features

* **`nlminb` can start with a quasi-Newton phase.**
  `estimate_model_rcpp(quasi_newton_start = TRUE)` runs `nlminb` in two
  phases. The first phase uses the analytical gradient and the quasi-Newton
  approximation of the Hessian that `nlminb` builds from successive gradients,
  so it evaluates no Hessian. The second phase starts at the point the first
  one reached and uses the analytical Hessian, as `optimizer = "nlminb"` does
  on its own, and the result reports its convergence code. The option is for
  models in which one Hessian evaluation costs as much as many gradient
  evaluations. `quasi_newton_max_iter` caps the iterations of the first phase,
  which otherwise runs under the limits and the default tolerances of the
  second.

  The log numbers the iterations of each phase ("Quasi-Newton iteration",
  then "Iteration"), and the checkpoint file is saved at each iteration of the
  first phase. The result holds the first phase in `quasi_newton`: iterations,
  evaluations, convergence code, message, log-likelihood and seconds.
  `iterations` and `evaluations` describe the second phase. With this option
  the benchmark of the evaluation times leaves out the Hessian, and the log
  gives the time of the first Hessian evaluation of the second phase.

## Changes

* **A Hessian is evaluated once per point.** `nlminb` evaluates the Hessian at
  the estimates in its last iteration, and the standard errors now use that
  Hessian. With `verbose = TRUE` the first iteration uses the Hessian of the
  benchmark, which is evaluated at the starting values. A run of `nlminb`
  therefore evaluates one Hessian fewer than before, and two fewer with the
  log on. When the last Hessian of the optimizer belongs to another point, the
  standard errors evaluate it at the estimates as before. The result holds
  the number of Hessian evaluations of the call in `hessian_evaluations`.

# factorana 1.8.4

## Changes

* **The output of an estimation states its quadrature.**
  `estimate_model_rcpp()` prints the number of quadrature points per factor in
  its log, above the benchmark of the evaluation times, and stores it in the
  result as `quadrature` (a list with `n_points`, `adaptive` and `threshold`).
  `print()` and `summary()` of a result show the same line. With adaptive
  quadrature (the factor scores of an earlier stage are passed) the line gives
  the most points an observation can get per factor and the threshold. A result
  saved by an earlier version has no `quadrature` element and prints without
  the line.

* **`nlminb` logs one line per iteration.** With `verbose = TRUE`,
  `estimate_model_rcpp()` prints the iteration number, the log-likelihood, the
  largest absolute gradient and the minutes since the optimization started,
  once at the starting point and once at each point `nlminb` moves to. The
  line comes from the gradient evaluation, which returns the log-likelihood of
  its point. The trace of `nlminb` itself, which printed every parameter value
  at each iteration, is off.

* **`read_checkpoint()` restarts an estimation from its checkpoint.** It reads
  the file that `estimate_model_rcpp()` writes to `checkpoint_file` each time
  the Hessian is evaluated at the best point so far, and returns the
  parameters to pass as `init_params`, with the log-likelihood and the time of
  the save. Given the model system of the restart, it stops unless the
  parameter names are those of the model and the parameters held fixed from a
  previous stage have the values of that stage, because fixed parameters take
  their values from `init_params`. The checkpoint is now written to a
  temporary file and renamed, so a run stopped during the save leaves the
  previous checkpoint, and the third line of its header is labeled
  `Checkpoint` (the count of saves) in place of `Iteration`.

# factorana 1.8.3

## Bug fixes

* **Type intercepts took their derivatives from the first covariate.** A type
  intercept shifts the linear predictor of its component as the coefficient of
  the component's constant does, and `FactorModel.cpp` takes its gradient and
  Hessian from the slots of that coefficient. It read the slots of the first
  covariate, which is the constant only when the constant is listed first. For
  a typed component that lists another covariate first, the likelihood was
  right and the gradient and Hessian elements of every type intercept were
  wrong, in linear, probit and multinomial logit components, in one stage or
  with `previous_stage`, and with full or adaptive quadrature. An optimizer
  that uses these derivatives can stop without converging, as `nlminb` did on
  the education stage of the HJV model. On a four-equation
  example with covariates `c("x1", "intercept")` the type-intercept gradient
  differed from central differences by up to 9.5 and the Hessian by up to 171,
  against 1e-7 for every other parameter. Every earlier typed test, and the
  `validation/hjv_mini` model, listed the constant first.

  `define_model_component()` now finds the covariate that equals 1 in every
  row the component uses and stores its name in `type_intercept_covariate`,
  and the C++ reads the position from it. The constant can sit anywhere in
  `covariates`. A typed component without a constant is an error at
  definition. A typed component defined with an earlier version carries no
  name: it is accepted when all of its parameters are fixed (a
  `previous_stage`), and otherwise the C++ stops and asks for it to be defined
  again. Typed fits from 1.8.2 or earlier in which a typed component does not
  list its constant first should be estimated again.

  `tests/testthat/test-type-intercept-constant-position.R` covers the constant
  in second position (gradient and Hessian against finite differences, and
  equality of the likelihood and its derivatives across covariate orders).

## Known issues

* **Typed ordered probit.** An ordered probit has no constant among its
  covariates (the thresholds absorb it), so its type intercept still takes its
  derivatives from the first covariate, and they differ from finite
  differences. The likelihood is right. This version does not change it.

# factorana 1.8.2

## New features

* **Ranked (exploded) multinomial logit in simulation.** `simulate_factor_model()`
  now simulates a component with a multi-column `outcome`, which previously stopped
  with "not yet supported". The draw mirrors the rank loop of `Model::EvalLogit()`
  in `src/Model.cpp`. At each rank the utility of a non-reference alternative is
  `X beta_a + lambda_a f` plus any type intercept and any rank-share correction,
  one alternative is drawn from those available and written to that rank's outcome
  column, and with `exclude_chosen = TRUE` the drawn alternative leaves the choice
  set for later ranks (with `exclude_chosen = FALSE` the set is the same at every
  rank). Rank-share corrections are read from the `(num_choices - 1) * nrank`
  columns that follow `rankshare_var` in `data`, by column position as the
  likelihood reads them, with `NA` treated as 0. The
  block is copied into the simulated data in the same order, so the data can be
  re-estimated with the same model system.

  The new argument `fill_ranks` decides which rank columns a simulated unit fills.
  The default `"base"` fills the ranks in which the resampled base row holds a
  valid choice, so the simulated data keep the observed distribution of the number
  of ranked alternatives, and `"all"` fills every rank. An unfilled rank is `NA`,
  which the likelihood skips. With `detail = TRUE` each rank adds
  `<comp>_r<r>_Vobs_alt<a>` (the utility of alternative `a`, correction included)
  and `<comp>_r<r>_prob_C<j>` (the probability of alternative `j` over the
  alternatives available at that rank, 0 for an excluded alternative).

  `fill_ranks = "first"` reproduces the legacy `TModel::Sim()`, which has no rank
  loop: one multinomial draw over all alternatives goes to the first outcome
  column and the other rank columns stay `NA`, so a re-estimation on the simulated
  data uses rank 1 only. The utilities follow the likelihood at rank 1, so a
  rank-1 rank-share correction is applied when `rankshare_var` is set. The legacy
  simulation ignores that correction, and the HJV application model has none, so
  the two agree there.

  A rank column cannot be an endogenous regressor. A component whose `endogenous`
  argument names a rank column of a ranked component now stops with a message
  saying so. Tests in `tests/testthat/test-simulate-exploded.R` recover the
  parameters of a five-alternative, three-rank model with `exclude_chosen = TRUE`,
  with `exclude_chosen = FALSE` and with a rank-share block, each within 3.5
  standard errors under strict `nlminb` convergence at 48 quadrature nodes, and
  check that the first-choice draws match the logit probabilities at the true
  parameters.

* **Legacy layout for simulated data.** `simulate_factor_model(layout = "legacy")`
  returns the table that the legacy C++ `TMinLkhd::Simulate()` wrote to
  `simulation_data.csv`, so that code written for that file runs on the returned
  object in place of `fread("simulation_data.csv")`. The table is a `data.table`
  when that package is installed. Its columns are the index (`index_var`, or
  `xid`), the type-probability model under the name `TypeProb`, one block per
  component (`sim_<name>_miss`, the detail columns `_Vobs`, `_Vend`, `_Vfac<k>`,
  `_Vtyp<t>` and `_eps`, the choice probabilities, and the outcome `sim_<name>`),
  the factors `sim_fac<k>`, the type indicators `sim_type<t>` and `sim_flag`. The
  outcome of every component can be rebuilt from its detail columns. `detail` now
  also accepts a character vector of component names, the counterpart of the
  per-model `LastModel_Detailsim()`, and the new `component_order` is the
  counterpart of `SetSimModelOrder()`.

  Two options save the table. `csv_file` writes it in the format of the C++ file
  through the new `write_legacy_simulation_csv()`: names separated by a comma and
  a space, `%10d` for integer columns, `%10.5f` for the others, and a trailing
  space on each data line. A missing value is written as `NA`, where the C++
  file has `-9999`. `rds_file` writes a compressed R file with `saveRDS()` and
  also works for the standard layout. The
  new `legacy_param_table()` returns the parameters under the model and variable
  names of `fullmodel_par_varlist.txt`, which is the table that post-processing
  code for the C++ output builds by merging that file with `fullmodel_par.txt`.

  The legacy layout follows three rules of the C++ simulation that the standard
  layout does not. First, every component is simulated for every unit
  (`simulate_unevaluated = TRUE`). `sim_<name>_miss` is 1 for a unit whose base
  row does not evaluate the component, and the outcome is simulated all the same.
  A unit with a missing covariate (`NA`) or a missing producer has code 2 and a
  missing block. Second, a covariate named
  `<outcome>_miss` of a declared endogenous producer is set to 0. Third, a ranked
  logit component is simulated with one draw over all alternatives
  (`fill_ranks = "first"`). `simulate_unevaluated = TRUE` is also available in
  the standard layout.

  The new argument `endogenous_bins` ports the legacy `LastModel_SetXtileThresh()`.
  It gives thresholds for the simulated outcome of a linear producer, and the
  consumers that declare that outcome read the bin dummies `<outcome>1`, ...,
  `<outcome>K`, where the bin is 1 plus the number of thresholds strictly below
  the simulated value. It works in both layouts.

  We checked the layout against the C++ program on the mini-HJV model of
  `validation/hjv_mini` with three types (28 components, 344 parameters, the same
  parameters and 100,000 simulated units in each code). The header of the R file
  equals the header of the C++ file, all 363 columns have the same field format,
  each of the 344 parameters maps between `legacy_param_table()` and the C++
  `fullmodel_par_varlist.txt`, and the largest difference between column means is
  2.3 standard errors. With the same `seed`, the legacy layout and the standard
  layout hold the same draws. The C++ comparison did not cover `endogenous_bins`,
  an ordered probit component or a missing covariate, which rest on the C++
  source and on the tests in `tests/testthat/test-simulate-legacy.R`.

## Changes

* **`NA` is the only missing value.** The package no longer reads -9999, the
  missing code of the legacy C++ data files, as missing. A missing rank-share
  correction is `NA` and counts as 0 in the likelihood, where a value at or
  below -9998 used to count as 0. `define_model_component()` stops when the
  rank-share block of a component still holds such a value, and
  `simulate_factor_model(simulate_unevaluated = TRUE)` stops when a covariate
  does, since the value would enter the index as a number. Recode -9999 to `NA`
  in the data. Unused ranks of a ranked logit are unaffected: any value outside
  `1..num_choices` skips the rank, as before.

## Bug fixes

* `simulate_factor_model()` stopped with "parameter '<comp>_type_2_intercept' not
  found" for a multinomial logit component with `use_types = TRUE` and more than
  two alternatives. The type intercepts of such a component are per alternative
  (`<comp>_c<a>_type_<t>_intercept`, since 1.8.0), and the simulation looked up
  the single-index name before it reached the logit branch.

* An endogenous covariate is now replaced by its simulated value only in the
  components that declare its producer through `endogenous`. A component that
  used the covariate without declaring it also read the simulated value when it
  ran after the producer. The legacy `SetEndogenousRegs()` substitutes only in
  the declaring models.

* When several components share an outcome variable, the first one listed is
  the producer of an endogenous regressor with that name, as in the legacy
  code, and only its simulated outcome is fed forward. The last one listed
  used to win.

* A model declared with `n_types > 1` in which no component uses types is
  simulated without types, as it is estimated since 1.8.0. The simulation
  stopped for a missing `typeprob_2_intercept`.

## Performance

* `simulate_factor_model()` computes the index of linear, probit and ordered
  probit components for all units at once, where it looped over units, and it
  resamples only the columns of `data` that the simulation reads. On the
  28-component mini-HJV model a standard-layout simulation of 20,000 units took
  84.4 s before and 0.15 s after, with identical output for the same seed.

# factorana 1.8.1

## Performance

* **No per-observation Hessian buffer in `FactorModel::CalcLkhd()`.** The
  per-mixture-component accumulators `mixgrad` (nparam) and `mixhess`
  (nparam x nparam) were declared inside the observation and mixture loops, so
  every observation allocated and zero-filled a full-size Hessian buffer. The
  cost grows with the square of the total parameter count, fixed parameters
  included, and dominated second-stage Hessians with many fixed parameters
  (HJV Stage 4: 3,553 parameters, 704 free, 101 MB per observation, about
  10.7 TB of zero-fill per Hessian). Both buffers are now allocated once per
  call next to `totalhess`, and the mixture loop resets only the free and
  tied entries, as the `totalhess` zeroing already did. Results are bitwise
  identical (log-likelihood, gradient and Hessian) across fixed-heavy,
  all-free, equality-constrained, adaptive, typed and mixture models. On a
  3,519-parameter model with 15 free parameters and 1,000 observations the
  Hessian fell from 10.2 s to 3.0 s at -O2, and the Hessian-to-likelihood
  ratio from 34 to 10. Smaller models are unchanged within timing noise.

# factorana 1.8.0

## New features

* **Endogenous regressors in simulation.** `simulate_factor_model()` can now feed
  a component's *simulated* outcome into another component's covariates, porting
  the legacy C++ `TModel::SetEndogenousRegs` / `Sim` mechanism. Declare the link
  on the consuming component with the new `endogenous` argument of
  `define_model_component()`, naming the producer component's outcome(s):

  ```r
  # B's covariate `yA` is the simulated outcome of component A
  mB <- define_model_component("B", data, "yB", fm,
          covariates = c("intercept", "yA"), model_type = "linear",
          loading_normalization = NA_real_, endogenous = "yA")
  ```

  A linear or probit producer feeds its value into a covariate of the same name.
  A discrete producer (multinomial logit or ordered probit) named `nm` with `K`
  categories feeds the one-hot dummies `nm1`, ..., `nmK`. Each dummy equals 1 when
  the simulated category equals its index. A bare `nm` covariate receives the
  integer category. Components are simulated in dependency order, so their listing
  order does not matter. A cyclic dependency is an error. A missing producer
  outcome gives `NA` in its consumers.

  Estimation treats the endogenous regressor as an observed column. With linear
  indicators and no excluded covariates, a consumer that loads on its producer's
  factor needs at least four indicators on that factor.

## Bug fixes

* **Multinomial logit with latent types used one type intercept for all alternatives.**
  The parameter layout defines one type-specific intercept per non-reference alternative
  (`<comp>_c<k>_type_<t>_intercept`), but `Model::Eval()` received a single value per type
  and added it to every alternative's index, and the gradient and Hessian treated the block as
  if it held `n_types - 1` intercepts. With more than two alternatives the typed likelihood,
  its derivatives and `fix_type_intercepts(choice = )` were therefore wrong (binary models and
  binary logit were unaffected). Found by comparing against the legacy C++ code on a simulated
  model with three types. The intercepts are now applied, differentiated and fixed per
  alternative, and `initialize_parameters()` keeps a fixed per-alternative intercept in the
  parameter vector (value 0) instead of dropping it, so the R and C++ layouts agree.
  Regression test: `tests/testthat/test-types-mnl.R`.

* **Typed components after an untyped `previous_stage`.** `initialize_parameters()` reused the
  previous stage's parameter vector as is, so when a later stage added components with
  `use_types = TRUE` the vector lacked the type-probability parameters, `estimate_model_rcpp()`
  fell back to by-name reconciliation, and the multinomial logit parameters (named differently
  by `build_parameter_metadata()`) lost their starting values and constraints. On a simulated
  three-type model the fit stopped 32.6 log-likelihood units below the optimum that the legacy
  code reached, with a residual standard deviation on its lower bound. The type-probability
  block is now inserted after the factor-level parameters, and the metadata names for
  multinomial logit parameters follow the user-facing `<comp>_c<k>_...` convention, so both
  paths produce identical names (the `fix_coefficient()` lookup parses that convention). On the
  C++ side `initialize_factor_model_cpp()` fixed every factor-level parameter under
  `previous_stage`, including a type-probability block that the earlier stage never had; those
  parameters now stay free when the anchor carries no `typeprob_*` name, so R and C++ agree on
  the free-parameter set (checked on typed and untyped two-stage systems).

* **`n_types > 1` without typed components.** `initialize_factor_model_cpp()` allocated the
  type-probability parameters whenever the factor model had `n_types > 1`, while the R side
  adds them only when some component has `use_types = TRUE`. The first stage of a typed
  pipeline (measurement system without type intercepts, outcome stage with them) therefore
  failed with "Fixed values size mismatch", and a stage that did run looped over types that
  could not differ. The C++ side now collapses to one type when no component uses types.
  Regression test: `tests/testthat/test-types-unused.R`.

* **Exploded logit: missing ranks** (`src/Model.cpp`). The likelihood now tests each
  rank's value before converting it to an integer. A missing rank (`NA`), or a value
  outside 1 to `num_choices`, is skipped as an unused rank. Converting `NA` to an
  integer was undefined behavior in C++. Results for valid ranks are unchanged.

* **Evaluation indicators must be 0 or 1** (`define_model_component()`). The
  function now stops when an evaluation indicator holds any other value, `NA`
  included. The C++ likelihood skips a row only when its indicator is 0, while the
  R checks used only the rows equal to 1. A value such as 2 or `NA` let a row into
  the likelihood unchecked. The check runs once, when the component is defined.

## Bug fixes

* `define_model_system(previous_stage = )` can now be chained: a fit produced with
  `previous_stage` is accepted as `previous_stage` by a later stage. The function
  stores bookkeeping fields (`variance_fixed`, `variance_value`) in the factor model
  it returns, and the factor-model identity check compared those too, so a third
  stage failed with "Factor model in previous_stage must be identical". The check
  now compares the specification only. `variance_value` also holds one value per
  factor instead of the first factor only. Regression test in
  `test-previous-stage-chain.R`.

# factorana 1.7.1

## Bug fixes

* `robust_se()` now returns a *named* vector, as documented. It previously
  computed `sqrt(pmax(0, diag(V)))`, and `pmax()` copies attributes from its
  first argument (the scalar `0`), which dropped the parameter names; name-based
  indexing of the result then silently returned `NA`. Fixed by ordering the
  parameter vector first (`sqrt(pmax(diag(V), 0))`), with a regression test on
  the naming contract.

## Usability

* `define_model_component()`: `covariates` now defaults to `NULL`, so a pure
  measurement item no longer needs `covariates = NULL` spelled out. The
  documentation also makes the factor-assignment convention explicit (the
  length-`n_factors` `loading_normalization` vector: `0` off-factor, `1` anchor,
  `NA` free), and adds a `factor_index` convenience argument for assigning an
  item to a single factor (`factor_index = 2, loading_normalization = 1` is
  shorthand for `c(0, 1, 0)` in a 3-factor model).

* `vcov_factorana()` now verifies that the `data` it is given matches the data
  the model was fit on (same rows, same order) via a lightweight fingerprint
  stored on the fit, and errors with a clear message otherwise. This catches the
  "right shape, wrong rows" case that the free-parameter-count check could not.

# factorana 1.7.0

## New features

* `simulate_factor_model()` generates data from a fitted or fully specified
  factorana model, following the legacy simulation algorithm: for each
  simulated unit a base row is drawn from `data` (with optional weights) to
  supply the covariates, the latent factor(s) are drawn from the model's
  unconditional distribution, the latent type is drawn from the type model, and
  each component's outcome is drawn from its model given the covariates and
  factors. Output is "full detail" like the legacy `simulation_data.csv`: the
  resampled covariates, the drawn factors (and type / mixture component when
  present), and per component the linear predictor, the shock, the choice
  probabilities, and the simulated outcome. The outcome column is named after
  the component's outcome variable so the simulated data is directly
  re-estimable with the same model system.

  Supported: all four model types (linear, probit, binary and multinomial
  logit, ordered probit); latent types (`n_types > 1`); mixtures of normals
  (`n_mixtures > 1`); and the correlated and structural-equation
  (`SE_linear`/`SE_quadratic`/`SE_interactions`/`SE_full`) factor structures.
  Validated by parameter recovery (simulate from known parameters, re-estimate,
  recover) for every model type and factor structure. Endogenous regressors and
  the goodness-of-fit mode are not yet implemented.

# factorana 1.6.0

## New features

* Bootstrap inference, designed for the "estimate one stage at a time, across
  many bootstrap samples, on a compute cluster" workflow (matching the legacy
  backend). Resampling uses integer frequency weights (cluster or row
  multiplicities) rather than physically duplicating rows: estimating with
  these weights is numerically identical to estimating on the expanded data
  (verified) and reuses the existing per-observation weight machinery, so a
  cluster drawn k times simply gets weight k with no duplicate-id bookkeeping.

  Four building blocks, all restartable and distributable:

  - `generate_bootstrap_samples()` draws and persists the resampling weights
    once (reproducible across nodes and restarts).
  - `bootstrap_fit_sample()` estimates one stage for one sample and writes
    `stage_dir/sample_<id>.rds`; it skips if that file exists, so each
    (stage, sample) is an idempotent unit of work to scatter across a cluster
    and resume after interruptions. Zero-weight rows are dropped and the rest
    carry their integer frequency weight; set `previous_stage` for later stages
    to chain each replicate on its own earlier-stage fit.
  - `collect_bootstrap()` reads the finished samples and returns the bootstrap
    covariance, bootstrap standard errors, and percentile confidence intervals.
  - `bootstrap_factorana()` is a single-node convenience driver over the above;
    `bootstrap_factorana_multistage()` drives a chained multi-stage bootstrap in
    one call (looping samples x stages, chaining each replicate on its own
    earlier stage, skipping later stages when an earlier one fails to converge).

  For panel / two-stage models the bootstrap is the honest route to standard
  errors that account for first-stage (measurement) uncertainty, which the
  sandwich estimator omits.

# factorana 1.5.0

## New features

* Robust and cluster-robust standard errors via a new post-hoc
  `vcov_factorana(object, data, type = c("hessian", "robust", "cluster"),
  cluster = ...)`, with a `robust_se()` convenience wrapper. The estimator is
  the sandwich `V = H^{-1} B H^{-1}`: the bread `H^{-1}` is the inverse observed
  information already computed at fit time, and the meat `B` is built from the
  per-observation scores of the marginal (factor-integrated) log-likelihood
  (`B = sum_i g_i g_i'` for robust, `B = sum_c s_c s_c'` for cluster). A new C++
  routine (`evaluate_obs_scores_cpp`) returns the per-observation score matrix;
  it reuses the score already formed inside the likelihood and is only computed
  on request, so estimation speed is unchanged. Validated against
  `sandwich::vcovHC` and `sandwich::vcovCL` on a GLM-equivalent model to within
  machine precision.

  Notes: one factorana row is one independent unit whose measurements are
  integrated jointly over the latent factors, so clustering is meaningful only
  when a cluster groups several rows (households, schools, or stacked
  person-wave rows in a long-format second stage); with one row per cluster the
  cluster estimator reduces to the robust one. For two-stage fits these
  standard errors treat the first-stage parameters and plug-in factor scores as
  known and so understate uncertainty; a both-stages bootstrap (planned) is the
  honest route there.

# factorana 1.4.1

## Bug fixes

* Ordered probit now rejects mis-coded outcomes at component construction
  instead of silently corrupting the likelihood at estimation. The C++
  ordered-probit evaluator uses the outcome value directly as the category
  index (1..num_choices) and indexes the threshold parameters by it, but the
  component does not store its data and the estimation pipeline does not recode
  the outcome. A value above num_choices therefore read threshold parameters
  out of bounds (into the next component's parameters), and a 0-indexed value
  was off by one, in both cases producing a wrong log-likelihood with no error.
  `define_model_component()` now requires an exact contiguous 1..num_choices
  coding on the evaluation subset and stops with an actionable message
  (naming the offending value or empty category) otherwise. The previous
  category-count check only caught a subset of these cases.

* Multinomial logit: fixed a spurious "longer object length is not a multiple
  of shorter object length" warning in the contiguous-outcome check, which
  recycled vectors of different lengths. The check now compares lengths first.
  Standard multinomial logit already rejected non-contiguous, 0-indexed, and
  empty-category codings; regression tests now lock that behavior in alongside
  the new ordered-probit guard.

Note: native support for *estimating* ordered-probit or multinomial-logit
models with one or more empty categories (warn-and-collapse rather than error)
is not yet implemented; it requires recoding the outcome to a contiguous set in
the estimation pipeline, since the component does not retain its data.

# factorana 1.4.0

## New features

* `define_factor_model()` gains two structural-equation factor structures
  that add cross-product (interaction) terms between input factors, giving
  parity with the `factor_spec = "interactions"` / `"full"` options already
  available for observed components:

  - `factor_structure = "SE_interactions"`: linear plus cross-product terms,
    `f_out = a + sum_j a_j f_j + sum_{a<b} a_ab f_a f_b + epsilon`.
  - `factor_structure = "SE_full"`: linear, quadratic, and cross-product
    terms together.

  The cross-product coefficients are named `se_interaction_<a>_<b>` for input
  factors `a < b` (one per distinct pair, i.e. `choose(n_input, 2)` of them).
  The analytical gradient and Hessian integrate the cross-products through the
  same Gauss-Hermite quadrature already used for the linear and quadratic
  terms, preserving full-information consistency. `fix_factor_param()`,
  equality constraints, `se_covariates`, latent types, and two-stage
  `previous_stage` estimation all work with the new structures.

  Cross-product terms require at least two input factors (`n_factors >= 3`).
  With a single input factor there are no distinct pairs to interact, so
  `"SE_interactions"` silently downgrades to `"SE_linear"` and `"SE_full"` to
  `"SE_quadratic"` with a one-line message, mirroring the `factor_spec`
  downgrade behavior of `define_model_component()`.

# factorana 1.3.4

## Test infrastructure

* `tests/testthat/test-interaction-factors.R`: the two FD-vs-analytical
  numerical checks for the 3-factor linear model with full second-order
  terms (Tests 21 and 22) now call `skip_on_cran()`, matching the rest
  of the file (every other test there already skips on CRAN). The
  analytical gradient and Hessian are unchanged; the tests still run
  locally and on win-builder, so developer correctness coverage is
  preserved.

  Reason: under alternative BLAS implementations (ATLAS in particular)
  the finite-difference reference accumulates floating-point round-off
  differently, which on one element of the analytical Hessian pushed
  the max relative error from roughly 0.98e-3 to 1.02e-3 against a
  1e-3 tolerance. The analytical Hessian itself is correct; the
  discrepancy is in the FD reference, not in factorana. This change
  prevents the spurious failure flagged on the CRAN ATLAS check farm.

# factorana 1.3.3

## Bug fixes

* The 1.3.2 warn-and-skip for stale `previous_stage` / `init_params`
  names was incomplete: `setup_parameter_constraints()` emitted the
  warning and skipped the stale slots in its per-parameter branch
  logic, but the unfiltered `full_init_params` vector was still passed
  to the C++ estimator, which errored with
  `"Fixed values size mismatch"` because `SetParameterConstraintsWithValues`
  enforces `init_values.size() == nparam`.

  `estimate_model_rcpp()` now reconciles `full_init_params` with the
  current model's canonical parameter layout before any C++ call:
  stale names (present in the anchor but not in the current model) are
  dropped with a single warning that lists the first 10 offending
  names, and missing names (present in the current model but not in
  the anchor) are filled from a fresh `initialize_parameters()` pass.
  Works for both initializer-built and user-supplied `init_params`.

  Triggering scenario: anchor a Stage 2 model on a Stage 1 result, and
  Stage 2 has fewer components than Stage 1 (e.g., because 1.3.1's
  warn-and-skip on `define_model_component()` dropped a component
  whose `evaluation_indicator` is all zero for the current wave).
  Reported by the MH-trap pipeline at the wave-to-wave handoff.

# factorana 1.3.2

## Changes in behavior

* `setup_parameter_constraints()` now warns once and skips
  `previous_stage` / `init_params` parameter names that are not in the
  current model, instead of detonating inside the per-parameter branch
  logic. This mirrors the warn-and-skip applied to
  `define_model_component()` in 1.3.1: panel-data pipelines that build
  one anchor and reuse it across waves with slightly different
  component lists no longer crash on the names the current model does
  not recognize. The warning lists the first 10 stale names and a
  total count.

  Migration: callers that rely on the prior error to detect typos in
  previous_stage anchors should grep for the new
  `"Skipping N previous_stage / init_params name(s)"` warning.

# factorana 1.3.1

## Changes in behavior

* `define_model_component()` previously errored with
  `"Evaluation subset has zero rows"` when its `evaluation_indicator`
  selected no rows. This was a pipeline-halting failure mode for panel
  data with wave- or cohort-specific item availability, where a given
  component contributes nothing in some waves but should simply be
  dropped. The function now emits a warning and returns `NULL` in that
  case. `define_model_system()` filters NULL entries out of the
  `components` list automatically; an end-to-end pipeline that builds
  many components and lets some come back empty no longer needs to
  branch around it. The hard error remains for the truly-empty-input
  case (data already has zero rows before the eval filter).

  `fix_coefficient(NULL, ...)` returns `NULL` silently so chained
  component-mutation calls propagate the skip without crashing.

  Migration: callers that catch the old error message should switch
  to checking `is.null()` on the component or to letting
  `define_model_system()` filter NULLs.

# factorana 1.3.0

## New features

* `fix_factor_param(factor_model, name, value)` constrains a parameter in
  the latent-factor distribution (factor variances, SE-equation slopes /
  intercept / type-specific intercepts / residual variance,
  type-probability intercepts and loadings, factor-mean covariate
  coefficients, SE covariate coefficients) to a fixed value at model-
  definition time. The fixed parameter appears in `result$estimates` at
  the user-supplied value with `result$std_errors == 0` and is excluded
  from the optimizer's free-parameter vector.

  The most common use case is setting a `type_<t>_loading_<k>` to 0 when
  factor `k` is known a priori not to enter the type-probability model
  (e.g., regime-switching models where one latent dimension drives the
  regime probability and others do not). Estimating such a loading free
  leaks identification, walks the optimizer along a flat ridge, and
  inflates the standard errors of the remaining type-model parameters.

  API: single-fix and named-vector batch forms,
  `fix_factor_param(fm, "type_2_loading_2", 0)` or
  `fix_factor_param(fm, c(type_2_loading_2 = 0, type_2_loading_3 = 0))`.
  Pass `value = NA_real_` to release a previously fixed parameter.
  Idempotent at 0 for the SE-outcome-factor type loading (auto-fixed
  there); errors on any non-zero value for that slot. Overrides the
  auto-fix of non-identified factor variances.

  When combined with `define_model_system(previous_stage = ...,
  free_params = ...)`: `fix_factor_param()` always wins. A name listed in
  both `free_params` and `fix_factor_param()` stays fixed, with a
  one-time warning per conflict to surface accidental misuse. A value in
  `previous_stage$estimates` for the same name is overridden, with an
  informational warning.

  `print(factor_model)` echoes the fixed factor-distribution parameters.

## Bug fixes

Bundles the parameter-mapping bug fixes that were committed but never
shipped to CRAN (1.2.1 + 1.2.2 + 1.2.3 in the local history). All three
addressed silent-wrong-estimate paths when `factor_structure = "SE_linear"`
or `"SE_quadratic"` was combined with `n_types > 1` and either
`se_covariates` or `factor_covariates`:

* R/C++ parameter-ordering desync. The R initializer
  (`R/initialize_parameters.R`,
  `R/optimize_model.R::build_parameter_metadata`) and the C++
  `FactorModel` constructor disagreed on whether type-model parameters
  (`typeprob_*_intercept`, `type_*_loading_*`) come before or after
  `factor_mean_*` and `se_cov_*`. The R side now matches the
  constructor: factor_var → SE → typeprob/type_loading → factor_mean →
  se_cov.

* `src/rcpp_interface.cpp::initialize_factor_model_cpp`: `param_offset`
  and `type_param_start` recomputed in the constructor-true order so
  the auto-fix logic for the outcome-factor type loading writes to the
  right slot.

* `src/FactorModel.cpp::SetFactorMeanCovariates`: `factor_mean_param_start`
  is now `nparam` at the call site (the actual append point), not a
  precomputed offset that ignored typeprob / mixture slots.

* `src/rcpp_interface.cpp::initialize_factor_model_cpp` un-fix loop:
  the name-to-index map for `define_model_system(previous_stage = ...,
  free_params = ...)` recognized only `factor_var_*`, `mix_*`,
  `se_intercept`, `se_linear_*`, `se_quadratic_*`,
  `se_intercept_type_*`, and `se_residual_var`. Names like
  `typeprob_*_intercept`, `type_*_loading_*`, `factor_mean_*_*`, and
  `se_cov_*` silently failed the lookup and stayed fixed in C++ while
  R's `setup_parameter_constraints` correctly marked them free. The
  optimizer ran on a smaller free-set than R expected, and R's
  `estimates[free_idx] <- estimates_free` recycled, producing a clean
  k-cycle of repeated values across covariates and type params.
  Reported as the MH-trap regime model "7-cycle" (17 free
  factor-distribution slots collapsing to 7 unique values).

* `src/rcpp_interface.cpp` `equality_constraints` map had the same
  coverage gap and a `typeprob_<t>_intercept` -> `type_<t>_intercept`
  rename typo. Beyond making equality constraints on those names
  unrecognised, the missing factor_mean and se_cov slots also caused
  the iterator to under-count factor-level positions, so equality
  constraints on component-level loadings, sigmas, or thresholds were
  silently bound to factor-distribution slots whenever
  `factor_covariates` or `se_covariates` were used.

Regression tests at:
  `tests/testthat/test-two-stage-se-types.R::"Constrained re-run via
  free_params: SE-cov / typeprob / type_loading slots get distinct
  values"`,
  `tests/testthat/test-equality-constraints.R::"equality_constraints +
  se_covariates does not corrupt component idx mapping"`, and
  `tests/testthat/test-fix-factor-param.R::*` for the new feature.

# factorana 1.2.3

Combined release covering the parameter-mapping bugs introduced by the
SE_linear / SE_quadratic + n_types > 1 + se_covariates / factor_covariates
combinations. Bundles the 1.2.1 fixes (R/C++ parameter-ordering desync,
factor_mean_param_start collision, and the un-fix loop name-coverage gap
that produced a clean k-cycle of recycled values when callers used
`define_model_system(previous_stage = ..., free_params = ...)` against a
matching SE structure) with the 1.2.2 fix (equality_constraints map
name-coverage gap, which silently bound component-level constraints to
factor-distribution slots when factor_covariates or se_covariates were
also present). See the 1.2.1 and 1.2.2 sections below for full
descriptions and regression-test pointers.

# factorana 1.2.2

## Bug fixes

* `src/rcpp_interface.cpp::initialize_factor_model_cpp` parameter-name to
  index map for the `equality_constraints` lookup had the same name-coverage
  gap as the un-fix loop fixed in 1.2.1. The factor-level portion of the
  map enumerated only `factor_var_*`, `mix_*`, `se_intercept`, `se_linear_*`,
  `se_quadratic_*`, `se_intercept_type_*`, and `se_residual_var`. It also
  contained `type_<t>_intercept` (which is a typo: the actual parameter
  is named `typeprob_<t>_intercept`), and was missing every
  `type_<t>_loading_<k>`, `factor_mean_<k>_<cov>`, and `se_cov_<cov>` entry.
  Beyond making equality constraints on those names unrecognised, the
  missing factor-mean and SE-covariate slots caused the iterator to under-
  count factor-level positions, so every component-level index added to the
  map after the factor block was off by `(n_factor_mean + n_se_cov)`. As a
  result, equality constraints on component-level loadings, sigmas, or
  thresholds silently bound to factor-distribution slots whenever
  `factor_covariates` or `se_covariates` were used.

  The map is now built in the same constructor-true layout used by the
  un-fix loop and the FactorModel constructor:
  `factor_var* -> [factor_corr_*] -> mix_means / mix_logweight -> se_*
   -> typeprob_*_intercept / type_*_loading_* -> factor_mean_<k>_<cov>
   -> se_cov_<cov> -> component model params`. A regression test in
  `tests/testthat/test-equality-constraints.R` constructs an SE_linear +
  `se_covariates = c("X")` model with equality_constraints tying
  cross-wave loadings and sigmas, and asserts that tied parameters share
  values to 1e-10 (binding the correct measurement slots) and that
  `se_cov_X` recovers its DGP value (slot is not shifted).

# factorana 1.2.1

## Bug fixes

* `factor_structure = "SE_linear"` (or `"SE_quadratic"`) combined with
  `n_types > 1` and either `se_covariates`, `factor_covariates`, or both,
  silently scrambled gradients, Hessians, and final parameter estimates
  due to a parameter-layout disagreement between the R initializer and
  the C++ `FactorModel` constructor. The C++ constructor laid out
  parameters as
  `[factor_var, se_*, typeprob/type_loading, factor_mean_*, se_cov_*, model]`
  while the R initializer (`R/initialize_parameters.R`,
  `R/optimize_model.R::build_parameter_metadata`) laid them out as
  `[factor_var, se_*, factor_mean_*, se_cov_*, typeprob/type_loading, model]`.
  Every gradient and Hessian element involving a covariate slot or a type-model
  slot was permuted, and the final `result$estimates` named vector held values
  belonging to the wrong slots. The R initializer and `build_parameter_metadata`
  now place type-model parameters immediately after the SE block, before
  `factor_mean_*` and `se_cov_*`, matching the C++ constructor.

* `src/rcpp_interface.cpp::initialize_factor_model_cpp` computed
  `param_offset` and `type_param_start` in the same incorrect order
  (covariates before type params) used by the R initializer. The
  `param_fixed_vec` and the auto-fix logic for the outcome-factor type
  loading were therefore writing to the wrong indices, marking
  `se_cov_*` slots as fixed instead of `type_*_loading_<n_factors>`. The
  offsets are now computed in the same constructor-true order so the
  fixed-vs-free bookkeeping aligns with the actual parameter positions.

* `src/FactorModel.cpp::SetFactorMeanCovariates` set
  `factor_mean_param_start = n_input_factors + nse_param` (or `nfac` for
  non-SE structures), which assumed no type-model or mixture parameters
  preceded the factor-mean block. Whenever `n_types > 1` or
  `n_mixtures > 1` was used together with `factor_covariates`, the
  factor-mean block start collided with the typeprob / mixture-mean
  block. The start index is now `nparam` at the time of the call, which
  is the actual append point.

* `src/rcpp_interface.cpp::initialize_factor_model_cpp` un-fix loop for
  `define_model_system(previous_stage = ..., free_params = ...)` in the
  matching-structure path used a `fac_name_idx` map that recognized only
  `factor_var_*`, `mix_*`, `se_intercept`, `se_linear_*`,
  `se_quadratic_*`, `se_intercept_type_*`, and `se_residual_var`.
  Names like `typeprob_*_intercept`, `type_*_loading_*`,
  `factor_mean_*_*`, and `se_cov_*` silently failed the lookup and
  remained fixed on the C++ side while the R-side
  `setup_parameter_constraints` correctly marked them free. The C++
  optimizer then ran on a smaller free-set than R expected, and R's
  `estimates[free_idx] <- estimates_free` triggered vector-recycling,
  producing a perfect k-cycle of repeated values across the
  longer-than-actual R free index. Reported by the MH-trap regime model
  (17 free factor-distribution slots collapsed to 7 unique values). The
  name-to-index map now covers every factor-distribution parameter type
  in the constructor-true layout. A regression test guards the
  matching-structure / `free_params` path with `se_covariates` plus
  `n_types > 1`.

# factorana 1.2.0

## Bug fixes

* Stage-2 SE workflow (`define_model_system(..., previous_stage = ...)`
  with `factor_structure = "SE_linear"` or `"SE_quadratic"`) was
  silently fixing `typeprob_*_intercept` and `type_*_loading_*`
  parameters when the previous stage already had `n_types > 1`. The
  `factor_dist_patterns` regex list in `define_model_system()`
  enumerated only `factor_var_*`, `se_*`, `chol_*`, and
  `factor_mean_*` as factor-distribution parameters, so typeprob and
  type-loading slots fell through into `measurement_params` and were
  forced to their Stage 1 values. The C++ initialization correctly
  left those parameters free. The disagreement scrambled the mapping
  between the C++ free-parameter vector and the R-side `free_idx`:
  `evaluate_likelihood_rcpp()` extracted 7 free gradient entries from
  C++ and scattered them into a 5-slot R map, shifting every value
  past position 5. The result was a Hessian whose SE x SE sub-block
  looked permuted (max rel_err ~1.67, previously flagged as the "TEST
  4 known issue"). Added `^typeprob_` and `^type_[0-9]+_loading_` to
  the pattern list; now the two sides agree that those are
  factor-level free parameters. Also matches `TEST 1`'s explicit
  expectation that typeprob and input-factor type loadings stay free
  in Stage 2.

* Type-probability mixture contribution to the Hessian on the
  `d^2 L_mix / d(sigma^2_k)^2` diagonal was missing two terms in
  `FactorModel::CalcLkhd` (section 3b):
  1. The cross term `2 * dpi_t/d(sigma^2_k) * dL_t/d(sigma^2_k)` was
     added only once rather than twice. The off-diagonal code
     correctly added both orderings of the cross term; the `k == l`
     branch kept a "we only add once due to symmetry in sum" comment
     that was wrong. On the diagonal the two orderings coincide so
     the correct behavior is a factor of 2.
  2. The chain-rule second derivative of the type probability through
     the GH scaling of the input factor itself: when `f_k = sigma_k *
     x_q`, the full diagonal second derivative of `pi_t` w.r.t.
     `sigma^2_k` is
     `d^2(pi)/d(f_k)^2 * (df_k/d(sigma^2_k))^2 +
      d(pi)/d(f_k) * d^2(f_k)/d(sigma^2_k)^2`.
     Only the first term was being accumulated; the
     `d(pi)/d(f_k) * d^2(f_k)/d(sigma^2_k)^2` term is now added when
     `k == l`.
  In combination with the free/fixed mapping fix, the Stage-1
  with-types to Stage-2 SE_linear Hessian FD max rel_err dropped from
  1.67 to ~8e-6 at `n_quad = 12`, reaching machine precision at
  `n_quad >= 24`. The previously skipped TEST 4 in
  `test-two-stage-se-types.R` has been re-enabled as a regression
  guard.

# factorana 1.1.8

## Minor changes

* `define_model_component()`: the no-intercept sanity warning now fires
  only when the caller has NOT explicitly opted out of an intercept via
  `intercept = FALSE`. The explicit opt-out is a deliberate choice
  (common in validation and shape-only tests and in ordered-probit
  setups where the intercept is absorbed into the cutpoints); treating
  it as a candidate for the misspecification warning produced noise
  without signal. Accidental omissions (`intercept` left at its default
  of `TRUE`, but no intercept covariate provided) still trigger the
  warning.

* Attempted re-enable of the Stage-1-with-types / Stage-2-SE_linear
  Hessian FD placeholder (`test-two-stage-se-types.R` TEST 4): still
  fails after the v1.1.7 Hessian accumulation fix (max err ~1.7 on
  the SE x SE sub-block, gradient passes). The remaining mismatch is
  a separate issue in how the type-probability model interacts with
  SE_linear under `previous_stage`, not covered by the general
  accumulation fix. Re-skipped with an updated comment.

# factorana 1.1.7

## Bug fixes

* Analytical Hessian now accumulates correctly under equality
  constraints. Previously `FactorModel::CalcLkhd` iterated over
  `freeparlist` for its Hessian contribution loops, which skipped
  equality-tied (derived) parameters. The subsequent
  `ExtractFreeHessian` aggregation had no tied-position values to sum
  into the primaries, so the analytical Hessian at primary x primary
  positions missed the `d^2L / d(primary) d(derived)`, `d^2L /
  d(derived) d(primary)`, and `d^2L / d(derived) d(derived)` terms.
  This produced analytical zeros at positions where finite differences
  (with equality enforced at reinitialisation) reported magnitudes of
  10 to 50, meaning SE estimates under equality constraints were
  biased. Fix: iterate over `gradparlist` (free plus tied) in the
  Hessian loops and symmetrise `full_hessL` before
  `ExtractFreeHessian`. Validated by the now-passing Stage 1 FD tests
  in `test-dynamic-single-factor.R` (linear max_err ~2.5e-6, oprobit
  Hessian max_err ~3.3e-6).

* The C++ name-to-index map for ordered-probit thresholds was looking
  up the field `n_categories` instead of the actual component field
  `num_choices`, so threshold equality constraints were silently
  dropped. Fixed in `rcpp_interface.cpp`. This was the root cause of
  the conv = 1 + "items to replace" warnings observed in the Mental
  Health Trap simulation's Stage 1 oprobit estimation.

## New features

* `define_dynamic_measurement()` for `model_type = "oprobit"` now
  ties only the threshold INCREMENTS (`_thresh_k` for
  `k = 2..K-1`) across periods and leaves `_thresh_1`
  period-specific, mirroring the linear strategy (tie sigmas, free
  intercepts). Patch contributed by an external agent on the MH Trap
  project.

* `define_dynamic_measurement()` now silently strips `"intercept"` /
  `"constant"` from `covariates` when `model_type = "oprobit"` (ordered
  probit absorbs the intercept into the cutpoints). The default
  `covariates = "intercept"` now works for every supported model type.

## New tests

* `test-se-models.R`: `.build_se_type_model` gains an
  `indicator_type` argument (`"linear"` or `"oprobit"`) and two new
  tests exercise single-stage `SE_linear + n_types = 2` FD (gradient
  and Hessian) with ordered-probit indicators.

* `test-two-stage-se-types.R`: TEST 3 adds an oprobit variant of the
  two-stage FD test at Stage 2 (analog of the linear TEST 2). The old
  TEST 3 known-issue placeholder is renumbered to TEST 4.

* `test-dynamic-single-factor.R`:
  * TEST 4: structural test for the oprobit wrapper path (equality
    constraints, no estimation).
  * TEST 5: oprobit Stage 1 converges cleanly with tied thresholds
    (regression guard for the threshold-name-lookup bug).
  * TEST 6-7: Stage 1 FD (gradient + Hessian) for the dynamic-measurement
    wrapper at a non-MLE parameter point, linear and oprobit. These
    tests actively exercise the Hessian-accumulation fix.
  * TEST 8: oprobit two-stage structural parameter recovery. Became
    feasible once the two C++ bugs were fixed; recovery of
    factor_var_1, se_intercept, se_linear_1, se_residual_var is
    within tolerance at n = 2500.

# factorana 1.1.6

## Bug fixes

* `define_dynamic_measurement()` with `model_type = "oprobit"` now ties
  only the threshold INCREMENTS across periods (`_thresh_k` for
  `k = 2..K-1`) and leaves `_thresh_1` period-specific. Previously all
  thresholds were tied, which forced any wave-to-wave shift in the
  latent factor mean into the factor variances and produced Stage 1
  convergence code 1 (false convergence) plus boundary warnings. The
  new behaviour mirrors the linear case: tie the scale (sigmas /
  threshold increments), leave the location (intercepts / thresh_1)
  period-specific. Patch contributed by an external agent working on
  the Mental Health Trap simulation, where Stage 1 convergence went
  from conv = 1 with `factor_var_1 = 4.06` / `factor_var_2 = 0.98` to
  conv = 0 with balanced variances.

* `define_dynamic_measurement()` now silently strips `"intercept"` or
  `"constant"` from `covariates` when `model_type = "oprobit"`. Ordered
  probit absorbs the intercept into the cutpoints, so factorana rejects
  an intercept covariate on oprobit components. The wrapper's default
  `covariates = "intercept"` now works for every supported model type
  without requiring the user to tailor it by model type.

## Tests

* `test-dynamic-single-factor.R` gains a structural test for the
  oprobit wrapper path that verifies: the intercept covariate is
  stripped, equality constraints contain only threshold increments
  `k = 2..K-1` (not `thresh_1`), `thresh_1` appears as a free
  parameter in every period, and `build_dynamic_previous_stage()`
  produces a dummy with no `_intercept` parameters and with the
  anchor-period `thresh_1` carried into every period's slot.
  Estimation-level recovery for oprobit is not asserted: the oprobit
  dynamic model is empirically fragile at moderate n and identification
  is tracked separately.

# factorana 1.1.5

## Bug fix

* `build_dynamic_previous_stage()` now handles oprobit, probit, and
  logit model types. Those types do not have explicit `_intercept`
  parameters (location is absorbed into cutpoints or the link
  function); the previous version would error when looking up a
  missing intercept. Linear behaviour is unchanged.

## Tests

* `test-dynamic-single-factor.R` gains a third test that exercises the
  wrapper plus Stage 2 `SE_linear` with `n_types = 2`. Types shift the
  period-2 factor mean via `se_intercept_type_2`. Recovery of the
  well-identified structural parameters (factor_var_1, se_linear_1,
  se_intercept_type_2, se_residual_var) is verified on a simulated
  DGP, with a more generous tolerance on `se_intercept` (which trades
  off against `typeprob_2_intercept` and `type_2_loading_1` when
  measurement information density is low).

# factorana 1.1.4

## New features

* New helper functions `define_dynamic_measurement()` and
  `build_dynamic_previous_stage()` encapsulate the standard workflow for
  estimating an SE_linear or SE_quadratic structural model on a single
  latent construct observed at two or more time points:
  - `define_dynamic_measurement()` builds the Stage 1 measurement model
    (a k-factor independent system with loadings and residual sigmas
    tied across periods via `equality_constraints`, measurement
    intercepts left period-specific).
  - `build_dynamic_previous_stage()` constructs a Stage 2
    `previous_stage` object that plugs the anchor-period (wave 1 by
    default) intercepts into every factor slot. This anchors the
    measurement level under the factor-identification convention
    `E[f_k] = 0` and lets the observed period-to-period mean shift in
    Y identify the structural intercept (alpha) in Stage 2.
  - Supports `model_type` of "linear", "oprobit", "probit", and
    "logit" with appropriate tying of thresholds (oprobit) or sigmas
    (linear).
* Refactored `tests/testthat/test-dynamic-single-factor.R` to use the
  wrapper; recovery results are unchanged.
* Refactored `vignettes/dynamic_structural.Rmd` to use the wrapper.

# factorana 1.1.3

## New tests and documentation

* New `tests/testthat/test-dynamic-single-factor.R` covers the standard
  workflow for estimating an SE_linear dynamic structural equation on a
  single latent construct measured at two time points:
  - Stage 1 fits a 2-factor independent measurement model with
    `equality_constraints` tying factor loadings and residual sigmas
    across periods but leaving measurement intercepts period-specific.
  - A dummy 2-factor `previous_stage` object is built that carries the
    wave-1 intercepts into both factor slots (discarding the wave-2
    intercepts, which absorb the structural-equation mean shift).
  - Stage 2 fits `SE_linear` and recovers the structural intercept
    `se_intercept` (alpha), slope `se_linear_1` (beta), residual
    variance `se_residual_var`, and input factor variance
    `factor_var_1`.
* New vignette `vignettes/dynamic_structural.Rmd` walks through the
  same workflow with executable code and explains the motivation for
  using wave-1 intercepts in Stage 2.
* Removed the parameter-recovery test from
  `test-two-stage-se-types.R` (its Stage-1-no-types ->
  Stage-2-with-types setup is not a canonical workflow); the shape
  test, FD gradient/Hessian test, and the skipped
  Stage-1-with-types known-issue placeholder remain in place.

# factorana 1.1.2

## Bug fixes

* Two-stage estimation with `previous_stage + SE_linear/SE_quadratic` and
  `n_types > 1` now correctly builds the Stage 2 parameter vector. Prior
  versions omitted the `typeprob_*` and `type_*_loading_*` slots, causing
  either a crash in `setup_parameter_constraints()` or silently mis-fixed
  parameters. The measurement-parameter filter in
  `initialize_parameters()` was also tightened so that factor-level type
  parameters from Stage 1 are no longer duplicated into the measurement
  block. Discovered during analysis of a structural model where types are
  introduced at Stage 2.

## Tests

* New `tests/testthat/test-two-stage-se-types.R` adds:
  - a shape test that verifies Stage 2 SE_linear + `n_types = 2` produces
    the expected parameter vector aligned with `build_parameter_metadata()`,
  - a finite-difference gradient and Hessian check at the DGP parameters,
  - a structural parameter recovery test (`se_linear_1`,
    `se_intercept_type_2`, `se_residual_var`, `factor_var_1`) with init
    `se_intercept = -0.5` (Stage 1 absorbs E[f2] into the measurement
    intercepts, so the MLE `se_intercept` is negative even if the DGP
    constant is 0), and
  - a skipped placeholder documenting a known Hessian-FD mismatch in the
    Stage-1-with-types -> Stage-2-SE_linear variant (not the common
    workflow; tracked for a future fix).

# factorana 1.1.1

## CRAN resubmission fixes
* Added method references (with DOIs) to the `DESCRIPTION` field: Heckman,
  Humphries & Veramendi (2016, 2018) and Humphries, Joensen & Veramendi (2024).
* Added `\value` (via `@return`) to all exported functions that were missing it,
  including `as_kv`, `estimate_and_write`, `write_model_config_csv`, the
  adaptive-quadrature and observation-weight setters, and every `print` method.
* Replaced `\dontrun{}` with runnable examples (`fix_coefficient`,
  `fix_type_intercepts`) or `\donttest{}` blocks (`results_table`,
  `results_to_latex`, `components_table`, `estimate_factorscores_rcpp`,
  `cleanup_parallel_workers`).
* `estimate_and_write()` and `write_model_config_csv()` no longer write to a
  default path; `results_dir` / `file` is now required (use `tempdir()` in
  examples and tests).
* Replaced the non-executing `introduction` vignette with two executable
  vignettes: `measurement_system` (two-factor CFA) and `roy_model` (sector
  choice with a latent ability factor).

## Bug fixes
* Fixed systematic-suite test that constructed an ordered-probit component
  with `intercept` in its covariates; this configuration is rejected (the
  intercept is absorbed into the cut points).

# factorana 1.0.2

## Improvements
* CRAN compliance fixes
* Added introductory vignette
* Improved test coverage for SE models, equality constraints, observation weights
* Documentation improvements: fixed adaptive integration formula in README
* Updated SE_linear example to use larger sample size for reliable convergence

# factorana 1.0.1

## Bug Fixes
* Fix binary logit initialization and add dedicated test

# factorana 1.0.0

## New Features
* Structural equation models (SE_linear, SE_quadratic) for causal factor relationships
* Mixture of normals factor distribution (n_mixtures = 1, 2, or 3)
* Equality constraints for measurement invariance via `equality_constraints` parameter
* Component-level type control via `use_types` parameter
* Observation weights for survey weights or importance sampling
* Checkpointing for long-running estimations via `checkpoint_file` parameter
* Exploded multinomial logit for ranked choice models
* Exploded nested logit with `exclude_chosen = FALSE`
* Rank-share corrections via `rankshare_var` parameter

## Core Features
* Multi-factor models with flexible loading normalization
* Linear, probit, ordered probit, and multinomial logit model components
* Analytical gradients and Hessians for fast convergence
* Parallel estimation via doParallel for large datasets
* Multi-stage (sequential) estimation with fixed early-stage parameters
* Adaptive integration for efficient two-stage estimation
* Factor interaction terms (quadratic and cross-product) via `factor_spec`
* Correlated two-factor models via `factor_structure = "correlation"`
