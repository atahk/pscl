## pscl 1.6.0

This is an update of pscl 1.5.9. It fixes the two NOTEs on the CRAN check page for 1.5.9:
the deprecated `.Names` argument in calls to `structure()`, and registration of native routines
(`R_forceSymbols()` is now called).

The main change is a new default sampler in `ideal()`. The earlier one is available with
`.backend = "classic"`. See NEWS.md.

## Maintainer address

My address has changed from simon.jackman@sydney.edu.au to simon.jackman@canberra.edu.au, as my
affiliation has changed. I have confirmed the change in a separate email from the old address.

## Test environments

* macOS (arm64), R-devel, `R CMD check --as-cran`
* win-builder: R 4.6.2 and R-devel
* R-hub: Linux, Windows and macOS (arm64) with R-devel; Ubuntu with R-release; clang-asan; clang-ubsan; rchk; valgrind

## R CMD check results

0 errors | 0 warnings | 1 note

* The NOTE is for the change of maintainer address.

valgrind reports 352 bytes "possibly lost" in one block, allocated by `pthread_create()` when the OpenMP runtime
(libgomp) starts its threads. Nothing is definitely or indirectly lost.

## Parallel computation

Examples and default settings use one core. The package's tests use at most two.

## Reverse dependencies

We checked 101 packages on CRAN and Bioconductor that depend on, import or suggest pscl, comparing a pre-release build
of 1.6.0 with 1.5.9, and found no new problems. The two we found that call `ideal()`, lpmec and pumBayes, were checked again with the
new default sampler. Four of the 101 packages (HiCDCPlus, MethReg, scRecover and splatter) could not be tested,
because packages they need could not be installed.
