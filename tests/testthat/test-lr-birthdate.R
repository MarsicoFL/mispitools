# lr_birthdate() estimates each bin probability by the method of moments
# over Dirichlet draws, so with enough draws P(bin | H1) is close to
# alpha[bin] / sum(alpha).

test_that("open search LR is close to alpha[bin] / sum(alpha) over 1 / 7", {
  skip_if_not_installed("DirichletReg")
  old <- options(mispitools.suppress_deprecation = TRUE)
  on.exit(options(old), add = TRUE)
  alpha <- c(1, 4, 60, 11, 6, 4, 4)   # sum 90, 7 bins

  # 45 days apart falls in [30, 120), bin 4: LR ~ 7 * 11 / 90
  lr <- suppressMessages(lr_birthdate("1976-05-31", "1976-07-15", alpha = alpha,
                                      draw = 5000))
  expect_equal(lr, 7 * 11 / 90, tolerance = 0.02)

  # 29 days apart falls in [-30, 30), bin 3: LR ~ 7 * 60 / 90
  lr <- suppressMessages(lr_birthdate("1976-05-31", "1976-06-29", alpha = alpha,
                                      draw = 5000))
  expect_equal(lr, 7 * 60 / 90, tolerance = 0.02)
})

test_that("closed search stops with a clear message when a bin is empty", {
  skip_if_not_installed("DirichletReg")
  old <- options(mispitools.suppress_deprecation = TRUE)
  on.exit(options(old), add = TRUE)
  db <- sim_poi_prelim(casetype = "children", numsims = 200, seed = 1)
  # with the default dates, 3 of the 7 bins have no records here
  expect_error(lr_birthdate(type = 2, PrelimData = db),
               "no records in 3 of the 7 date-difference bins")
})

test_that("closed search is unchanged when every bin has records", {
  skip_if_not_installed("DirichletReg")
  old <- options(mispitools.suppress_deprecation = TRUE)
  on.exit(options(old), add = TRUE)
  db <- sim_poi_prelim(casetype = "children", numsims = 5000, seed = 1)
  # value from the version before the empty-bin check
  expect_equal(suppressMessages(lr_birthdate(type = 2, PrelimData = db)),
               6.799631, tolerance = 1e-6)
})
