# Contributing to mispitools

## Working from a clone

```r
devtools::install_deps(dependencies = TRUE)  # forrel, pedprobr, Familias, ... are used by the tests
devtools::test()                             # the whole suite
devtools::test(filter = "app-")              # only the files whose name contains "app-"
```

`devtools::test()` sets `NOT_CRAN=true`, so it also runs the exhaustive cross-engine grids that are skipped on CRAN to keep the check under its time limit (see `tests/testthat/helper-cran.R`). Expect it to take a while.

## Continuous integration

Every push to `main` and every pull request runs `R CMD check` on macOS (arm64), Windows, and Ubuntu with R devel, release and oldrel, plus Ubuntu on arm64 (`.github/workflows/R-CMD-check.yaml`). The two arm64 jobs are there because the bug fixed in 2.0.1 only showed up on arm64, where the compiler fuses `a * b + c` into one multiply-add with a single rounding. x86-64 runners cannot catch that kind of bug.

## The Shiny app

`R/app_unified.R` holds the app's interface and wires inputs to outputs. Everything it computes or draws lives in `R/app_helpers.R` as plain `app_*()` functions, which can be called and tested without launching the app (`tests/testthat/test-app-*.R`). `shiny::testServer()` drives the server in tests, so no browser is needed. When you change the app, `Toys/Ibrahim/app_snapshot.R` records what it displays over a grid of inputs; run it before and after and compare:

```sh
Rscript Toys/Ibrahim/app_snapshot.R before.rds   # on main
Rscript Toys/Ibrahim/app_snapshot.R after.rds    # on your branch
Rscript -e 'all.equal(readRDS("before.rds"), readRDS("after.rds"))'
```

The app's calculators are deliberately simpler than the exported functions, so their numbers are not expected to match. They compute the LR of a single case rather than a simulated distribution, have no database error rate (the `erRs` and `erRa` of `lr_sex()` and `lr_age()`), take population ages as uniform over 1 to 80 years, and use a fixed hair colour table (Walsh et al. 2017).

## Pull requests

Exploratory work goes in `Toys/<your name>/`. Changes meant for the package come in as pull requests, one per change, and smaller is better. In the pull request, give the command you ran and paste its output, and say what you changed but could not verify. If something in the existing code looks wrong, open an issue with the file, the line, and a case that reproduces it.
