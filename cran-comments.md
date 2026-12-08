## Submission of 2.1.0

A feature release. It adds `mp_case()` and `evaluate_evidence()`, which
evaluate the genetic and non-genetic evidence of a missing-person case in
one call, and a `typed` argument to `marker_model()` that sums untyped
pedigree members out by variable elimination, so the exact engine reaches
pedigrees larger than a trio. It also fixes several bugs (see NEWS.md)
and replaces the README with a shorter introduction.

## Test environments

* local: Ubuntu 24.04, R 4.5.2, gcc 13 (`R CMD check --as-cran`)
* GitHub Actions (all passing): macOS arm64 and Windows (R release),
  Ubuntu (R devel, release, oldrel-1), Ubuntu arm64 (R release)

## R CMD check results

0 errors | 0 warnings | 0 notes attributable to the package.

The local run reports one note from the checking environment:

* `Compilation used the following non-portable flag(s): '-mno-omit-leaf-frame-pointer'`
  -- injected by the Debian/Ubuntu build of R through
  `/usr/lib/R/etc/Makeconf`; it does not appear in the package.

## Compiled code

A C++17 kernel reached through Rcpp and RcppArmadillo. OpenMP is
requested through `$(SHLIB_OPENMP_CXXFLAGS)` and every region touching
the runtime is guarded by `#ifdef _OPENMP`; the package builds and runs
single-threaded when OpenMP is unavailable, with identical results.

## Downstream dependencies

There are no reverse dependencies on CRAN.
