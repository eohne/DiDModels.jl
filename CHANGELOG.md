# Changelog

All notable changes to this project are documented here. The format is based on
[Keep a Changelog](https://keepachangelog.com/en/1.1.0/), and the project follows
[Semantic Versioning](https://semver.org/).

## [0.1.7]

### Added
- `fit_dcdh`, the de Chaisemartin and D'Haultfœuille (2024) event-study estimator.
  It ports the Stata command `did_multiplegt_dyn` (SSC, Distribution-Date 20260629)
  and follows the companion note on its variance estimators. It returns a new
  `DCDHModel` with event-study effects (`τ::0`, `τ::1`, …), placebos (`τ::-2`, …)
  and the average total effect (`Av_tot_eff`), together with the full covariance
  matrix of effects and placebos (Stata `e(V)`) and Stata's joint tests
  (`p_jointeffects`, `p_jointplacebo`).
  - Every option of the Stata command is available under the same name:
    `controls`, `weights`, `cluster`, `switchers`, `only_never_switchers`,
    `same_switchers`, `same_switchers_pl`, `normalized`, `normalized_weights`,
    `trends_nonparam`, `trends_lin`, `continuous`, `less_conservative_se` /
    `more_granular_demeaning`, `dont_drop_larger_lower`,
    `drop_if_d_miss_before_first_switch`, `effects_equal`, `predict_het` /
    `predict_het_hc2bm`, `design`, `date_first_switch`, `save_sample`, `by`,
    `by_path` and `bootstrap`. Data with several rows per group and period is
    collapsed as in Stata.
  - The treatment can be non-binary and non-absorbing (`d=`), or built from the
    first treatment period (`g=`) as for the other estimators.
  - The coefficient names follow the package's event-time convention, so
    `cumulative_effects`, `joint_pretrend_test` and the plotting functions work
    unchanged.
  - Coefficients, standard errors, the full covariance matrix, the joint tests
    and the option tables reproduce Stata run in double precision. The
    comparison covered every option, on the Favara and Imbs (2015) and Wolfers
    (2006) datasets and on synthetic panels. The bootstrap uses different random
    draws, so its standard errors agree only up to simulation noise.
  - `plot_comparison` accepts `:dcdh` in `models`; its default list is unchanged.
  - Unlike the R package DIDmultiplegtDYN 2.4.0, the exported covariance matrix
    is a valid (positive semi-definite) matrix that matches Stata.
  - `reset()` and `avg_time_periods` exist only in the development version on
    GitHub, not in the SSC release ported here, and are not available.

### Documentation
- `fit_bjs`, `fit_bjs_static` and `fit_bjs_dynamic` now state that
  `control_type` has no effect. As in Stata `did_imputation`, Y(0) is always
  imputed from all untreated observations (never-treated and not-yet-treated).

### Changed
- `cumulative_effects` now takes its critical value from the model, so the
  bounds match the model's own `confint` (normal for `DCDHModel`, a t-quantile
  as before for the other models).

### Fixed
- `fit_gardner_dynamic` printed the autosample warning even with `verbose=false`.
  It now follows `verbose`, as `fit_gardner_static` already did.

### Notes
- Non-breaking: existing calls to the other estimators produce identical results.

## [0.1.6]

### Added
- `compute_ses` keyword for `fit_bjs`, `fit_bjs_dynamic`, and `fit_bjs_static`
  (default `true`). With `compute_ses=false`, the estimator skips the expensive
  variance estimation — the iterative influence-weight orthogonalization and
  per-cluster score accumulation — and returns only point estimates. The
  covariance matrix is filled with `NaN`, so `coef`/`coefnames` remain valid while
  `vcov`/`stderror`/`pvalue`/`confint` return `NaN` (still StatsAPI-conformant).
  Point estimates, including pre-trend and control coefficients, are identical to a
  full fit. Intended for tight loops such as bootstrap / placebo simulations that
  only need coefficients; on the bundled test data the dynamic estimator runs about
  5x faster, with larger gains as the number of clusters/observations grows.

### Notes
- Non-breaking: `compute_ses` defaults to `true`, so existing calls are unchanged.

## [0.1.5]

### Added
- Exported accessors `clustervars`, `se_type`, and `vcov_type`, defined uniformly
  for all four model types (`TWFEModel`, `SunabModel`, `GardnerModel`, `BJSModel`).
  `clustervars(m)` returns the clustering variable(s) (empty when standard errors
  are robust/unclustered), `se_type(m)` returns `:robust` or `:cluster`, and
  `vcov_type(m)` returns the same `Vcov.*` object FixedEffectModels exposes on its
  `vcov_type` field. This lets table builders and other tooling detect the
  standard-error type and cluster variables generically.

### Fixed
- Multiway (e.g. two-way) clustering now works end to end for `fit_twfe_static`,
  `fit_twfe_dynamic`, and `fit_sunab`. Passing `cluster=(:a, :b)` (or a vector)
  previously computed the correct covariance matrix but errored when constructing
  the model; the result now stores every clustering variable. `fit_bjs` and the
  Gardner estimators remain single-cluster by design.

### Changed
- Each model now stores its clustering variables as a `Vector{Symbol}` (empty =
  robust) instead of a single `Symbol`. This is an internal representation change;
  the `fit_*` signatures, numerical results, and the StatsAPI interface are
  unchanged.
- `cumulative_effects` now propagates the requested confidence level through to
  its reported confidence intervals.

### Documentation
- Expanded the `fit_bjs`, `fit_bjs_static`, and `fit_bjs_dynamic` docstrings to
  describe the `project` (continuous) and `hetby` (discrete) heterogeneity options
  and when to use each, how they behave under `horizons` (per-horizon
  coefficients, e.g. `τ0_cons`/`τ<h>_<value>`), the full layout of the returned
  coefficient vector (pre-trends → treatment effects → controls), and the fact
  that pre-trend coefficients are never reshaped by `project`/`hetby`.

### Notes
- Non-breaking: existing calls produce identical results.

## [0.1.4]

### Performance
- Faster Gardner standard errors via a sparse fixed-effect Gram solve and
  single-pass clustering.
- Faster BJS estimation: hoisted scalar `DataFrame` indexing, function barriers,
  integer-based cluster grouping, fewer redundant copies, and an optional threaded
  influence-weight orthogonalization (identical results, lower wall-clock).
- Added a precompilation workload to cut first-call latency.

### Added
- Stata `did_imputation` and cross-package benchmark harnesses.

### Documentation
- README updates: corrected the stated Stata parity (~1e-7/1e-8), fairer
  idle-machine performance benchmarks, and fixed stale function names.

## [0.1.3]

### Added
- `project` option for `fit_bjs` (and the dynamic and static wrappers). This gives
  continuous treatment effect heterogeneity by reporting an OLS projection of the
  individual imputed effects onto the covariates you pass: an intercept `τ_cons` and
  a slope `τ_<var>` for each covariate, or one set per event time when combined with
  `horizons`. It mirrors the Stata `did_imputation` `project()` option.
- `hetby` option for `fit_bjs`. This gives discrete treatment effect heterogeneity by
  reporting a separate effect for each value of a grouping variable (up to 30 values),
  named `τ_<value>` or `τ<h>_<value>`. It mirrors the Stata `hetby()` option.
- `minn` option for `fit_bjs`. This suppresses coefficients whose effective sample
  size falls below the given threshold, which protects against misleadingly small
  standard errors on thin coefficients. It defaults to `0`, which keeps every
  coefficient. Setting `minn=30` reproduces Stata's default behaviour.

### Notes
- The new options are additive and do not change the results of existing calls. In
  particular `minn` defaults to `0`, so output is identical to previous versions
  unless you opt in.
- `project` and `hetby` cannot be used together, matching Stata.
- Point estimates and standard errors for every supported option combination, on both
  the single threaded and multithreaded backends, were checked against Stata
  `did_imputation` and agree to within a relative tolerance of 1e-4.

## [0.1.2]

- Earlier development releases of the BJS, Gardner, Sun-Abraham, and two-way fixed
  effects estimators.
