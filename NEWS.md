# pscl 1.6.0

## ideal()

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

* New (experimental, dotted) `.backend` argument selects the C
  implementation of the Gibbs sampler. The default `"classic"`
  preserves the long-standing single-threaded behaviour; `"v5"` is a
  rewritten OpenMP-parallel implementation that is several times
  faster on multi-core machines. The argument is dotted because the
  option set may change between releases.

* New `.backend = "v6"`. It samples each legislator's latent responses,
  uses them and discards them in a single pass, so the full latent
  matrix is never stored. It also adds parameter-expansion steps that
  improve mixing, chiefly for item parameters, without changing the
  posterior. For a given `seed`, results do not depend on `n.threads`.

* Fixed `impute = TRUE` in the default (`"classic"`) backend. The
  cross-product of the discrimination parameters was reset to zero for
  each legislator, so ideal points were sampled with the wrong mean and
  variance. Analyses run with `impute = TRUE` in earlier versions should
  be re-run. The default, `impute = FALSE`, was not affected.

* Fixed the normal generator used by `.backend = "v5"`. Its ziggurat
  tables combined the 256-layer cut-off with the 128-layer area, giving
  draws with variance 1.06 and tails that were too heavy. Results from
  development versions that used `"v5"` should be re-run.

## Build

* `src/Makevars` and `src/Makevars.win` now propagate
  `$(SHLIB_OPENMP_CFLAGS)` so that the v5 and v6 backends can be compiled
  with OpenMP support where available.
