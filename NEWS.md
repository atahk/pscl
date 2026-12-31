# pscl 1.6.0

## ideal()

* `ideal()` now uses a new sampler, `.backend = "v6"`, by default. It
  targets the same posterior as before but is faster and mixes better.
  **Its random draws differ, so a script run with the same seed will not
  reproduce results from earlier versions exactly.** To reproduce them, use
  `.backend = "classic"` (except with `impute = TRUE`; see the bug fix
  below). The proposals of the new sampler are tuned
  during burn-in, so `burnin` should be at least a few hundred.

* New `n.chains` argument runs multiple independent MCMC chains. The
  return value gains class `"idealList"` when `n.chains > 1`; pass it
  to `idealToMCMC()` to obtain a `coda::mcmc.list` for convergence
  diagnostics. As with any Stan-style multi-chain run, the user is
  responsible for identification across chains; the only automatic
  alignment performed is a sign-flip at `d == 1` based on
  `cor(xbar)` against chain 1.

* New `mc.cores`, `seed`, and `chain.sd` arguments control parallel
  dispatch (forking via `parallel::mclapply()` on Unix, PSOCK
  `parallel::makeCluster()` on Windows), per-chain seeding, and the
  perturbation standard deviation applied to start values for chains
  2..`n.chains`.

* New `n.threads` argument enables within-chain OpenMP parallelism in
  the `.backend = "v5"` and `"v6"` implementations. The function warns when the
  total worker demand `min(mc.cores, n.chains) * n.threads` exceeds
  the number of physical cores reported by
  `parallel::detectCores(logical = FALSE)`. No auto-budgeting is
  performed.

* New `.backend` argument selects the C implementation of the Gibbs
  sampler: `"v6"` (the default), `"classic"` (the single-threaded sampler
  of earlier versions), or one of several intermediate rewrites, of which
  `"v5"` is an OpenMP-parallel version of the classic sampler. The
  argument is dotted because the option set may change between releases.

* How `"v6"` works: it samples each legislator's latent responses,
  uses them and discards them in a single pass, so the full latent
  matrix is never stored. It also adds steps that improve mixing without
  changing the posterior: parameter expansion, and Metropolis updates of
  each ideal point and each item's parameters with the latent responses
  integrated out. The gains are largest for legislators and items whose
  votes are almost all predictable. For a given `seed`, results do not depend on `n.threads`.

* New `.augment` argument, used by `"v6"`. `.augment = FALSE` drops data
  augmentation and updates parameters by Metropolis steps alone. The
  posterior is the same. It gave about 20% more effective draws per
  second for one-dimensional models of recent U.S. Houses, but was slower in
  most other settings, so the default is `TRUE`.

* New `startvals = "svd"` option, for data with many subjects, such as
  survey respondents or test-takers. It takes start values from the
  principal components of the items, without forming a matrix with a row
  and column for every subject. The default, `"eigen"`, now uses it when
  there are more than 1,000 subjects; start values for smaller problems are
  unchanged. For test data, where all items discriminate in the same
  direction, it also gives much better start values than `"eigen"`. An
  unrecognised `startvals` string is now an error.

* New vignette, `vignette("ideal-v6")`, compares the `"classic"` and
  `"v6"` backends: agreement, mixing and speed on three sets of roll calls.
  It also compares both with Stan, on effective draws per second.

* Fixed `impute = TRUE` in the `"classic"` backend. The
  cross-product of the discrimination parameters was reset to zero for
  each legislator, so ideal points were sampled with the wrong mean and
  variance. Analyses run with `impute = TRUE` in earlier versions should
  be re-run. The default, `impute = FALSE`, was not affected.

* Fixed the normal generator used by `.backend = "v5"`. Its ziggurat
  tables combined the 256-layer cut-off with the 128-layer area, giving
  draws with variance 1.06 and tails that were too heavy. Results from
  development versions that used `"v5"` should be re-run.

## hurdle() and zeroinfl()

* Replaced the deprecated `.Names` argument in calls to `structure()`,
  which gives a warning in the development version of R.

## Data

* Corrected the spelling of Justice Breyer's name in `sc9497` (it was
  "Bryer"), in `legis.names` and in the row names of `votes`. Code that
  selects this justice by name needs the new spelling. The votes are
  unchanged.

## Build

* `src/Makevars` and `src/Makevars.win` now propagate
  `$(SHLIB_OPENMP_CFLAGS)` so that the v5 and v6 backends can be compiled
  with OpenMP support where available.
