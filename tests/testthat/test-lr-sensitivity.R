# lr_sensitivity() sweeps one parameter and returns the LR at each value.
# Every model behind it is a one-line ratio, so each case is written out by
# hand: (1 - eps) / P(match | H2) for a match, eps / P(mismatch | H2) for a
# mismatch.

test_that("lr_sensitivity returns the documented columns and grid", {
  out <- lr_sensitivity("sex", "eps", range = c(0.01, 0.2), steps = 20)

  expect_s3_class(out, "data.frame")
  expect_named(out, c("param_value", "LR", "log10_LR"))
  expect_equal(nrow(out), 20)
  expect_equal(out$param_value, seq(0.01, 0.2, length.out = 20))
  expect_equal(out$log10_LR, log10(out$LR))
})

test_that("sex: LR over the error rate and the frequency", {
  eps <- c(0.01, 0.1, 0.2)
  # default frequency 0.5
  m <- lr_sensitivity("sex", "eps", range = c(0.01, 0.2), steps = 3)
  expect_equal(m$param_value, c(0.01, 0.105, 0.2))
  expect_equal(m$LR, (1 - m$param_value) / 0.5)

  mm <- lr_sensitivity("sex", "eps", range = c(0.01, 0.2), steps = 3,
                       match = FALSE)
  expect_equal(mm$LR, mm$param_value / 0.5)

  # default eps 0.05
  f <- lr_sensitivity("sex", "freq", range = c(0.3, 0.7), steps = 5)
  expect_equal(f$LR, 0.95 / c(0.3, 0.4, 0.5, 0.6, 0.7))
  fm <- lr_sensitivity("sex", "freq", range = c(0.3, 0.7), steps = 5,
                       match = FALSE)
  expect_equal(fm$LR, 0.05 / c(0.7, 0.6, 0.5, 0.4, 0.3))
})

test_that("age: P(in range | H2) is 2 * range / 80", {
  # default range 6 -> 12 / 80 = 0.15
  e <- lr_sensitivity("age", "eps", range = c(0.05, 0.05), steps = 1)
  expect_equal(e$LR, 0.95 / 0.15)
  em <- lr_sensitivity("age", "eps", range = c(0.05, 0.05), steps = 1,
                       match = FALSE)
  expect_equal(em$LR, 0.05 / 0.85)

  r <- lr_sensitivity("age", "range", range = c(2, 10), steps = 3)
  expect_equal(r$param_value, c(2, 6, 10))
  expect_equal(r$LR, 0.95 / (c(4, 12, 20) / 80))
  # a wider interval is weaker evidence for a match
  expect_true(all(diff(r$LR) < 0))
})

test_that("hair: default frequency is 0.3", {
  h <- lr_sensitivity("hair", "eps", range = c(0.1, 0.1), steps = 1)
  expect_equal(h$LR, 0.9 / 0.3)
  hm <- lr_sensitivity("hair", "freq", range = c(0.1, 0.5), steps = 3,
                       match = FALSE)
  expect_equal(hm$LR, 0.05 / (1 - c(0.1, 0.3, 0.5)))
})

test_that("region: P(match | H2) is 1 / nreg", {
  # default nreg 6
  e <- lr_sensitivity("region", "eps", range = c(0.05, 0.05), steps = 1)
  expect_equal(e$LR, 0.95 * 6)
  em <- lr_sensitivity("region", "eps", range = c(0.05, 0.05), steps = 1,
                       match = FALSE)
  expect_equal(em$LR, 0.05 / (5 / 6))

  n <- lr_sensitivity("region", "nreg", range = c(2, 10), steps = 9)
  expect_equal(n$param_value, 2:10)
  expect_equal(n$LR, 0.95 * (2:10))
})

test_that("baseline values replace the defaults", {
  s <- lr_sensitivity("sex", "eps", range = c(0.1, 0.1), steps = 1,
                      baseline = list(freq = 0.4))
  expect_equal(s$LR, 0.9 / 0.4)

  a <- lr_sensitivity("age", "eps", range = c(0.1, 0.1), steps = 1,
                      baseline = list(range = 10))
  expect_equal(a$LR, 0.9 / (20 / 80))

  h <- lr_sensitivity("hair", "freq", range = c(0.2, 0.2), steps = 1,
                      baseline = list(eps = 0.1))
  expect_equal(h$LR, 0.9 / 0.2)

  g <- lr_sensitivity("region", "eps", range = c(0.1, 0.1), steps = 1,
                      baseline = list(nreg = 4))
  expect_equal(g$LR, 0.9 * 4)

  # the swept parameter wins over a baseline value for the same parameter
  w <- lr_sensitivity("sex", "eps", range = c(0.2, 0.2), steps = 1,
                      baseline = list(eps = 0.01))
  expect_equal(w$LR, 0.8 / 0.5)
})

test_that("default ranges follow the parameter", {
  expect_equal(range(lr_sensitivity("sex", "eps")$param_value), c(0.01, 0.20))
  expect_equal(range(lr_sensitivity("sex", "freq")$param_value), c(0.30, 0.70))
  expect_equal(range(lr_sensitivity("age", "range")$param_value), c(2, 15))
  expect_equal(range(lr_sensitivity("region", "nreg")$param_value), c(2, 10))
})

test_that("lr_sensitivity rejects unknown types and parameters", {
  expect_error(lr_sensitivity("eye", "eps"), "evidence_type must be one of")
  expect_error(lr_sensitivity("sex", "range"), "param must be one of: eps, freq")
  expect_error(lr_sensitivity("age", "freq"), "param must be one of: eps, range")
  expect_error(lr_sensitivity("region", "freq"), "param must be one of: eps, nreg")
})
