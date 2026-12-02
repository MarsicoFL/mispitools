# sim_mp_prelim() and sim_poi_prelim() draw random tables, so the exact
# values can't be worked out by hand. These tests check what can be: the
# columns, the ranges, cases where a probability of 0 or 1 makes the
# outcome certain, and proportions / means on a large sample against the
# numbers the arguments ask for. test-sim-prelim-types.R already checks
# the migrants column types.

n_big <- 20000

test_that("children tables have the documented columns", {
  mp <- sim_mp_prelim(casetype = "children", numsims = 50)
  expect_named(mp, c("POI-ID", "DBD", "Sex", "Month", "Birth place"))
  expect_equal(nrow(mp), 50)
  expect_equal(mp[["POI-ID"]], 1:50)
  expect_s3_class(mp$DBD, "Date")

  poi <- sim_poi_prelim(casetype = "children", numsims = 50)
  expect_named(poi, c("POI-ID", "DBD", "Sex", "Birth-type", "Region"))
  expect_equal(nrow(poi), 50)
  expect_equal(poi[["POI-ID"]], 1:50)
  expect_s3_class(poi$DBD, "Date")
})

test_that("the same seed gives the same table, another seed doesn't", {
  expect_identical(sim_mp_prelim(numsims = 100, seed = 7),
                   sim_mp_prelim(numsims = 100, seed = 7))
  expect_identical(sim_poi_prelim(numsims = 100, seed = 7),
                   sim_poi_prelim(numsims = 100, seed = 7))
  expect_identical(sim_poi_prelim("migrants", numsims = 100, seed = 7),
                   sim_poi_prelim("migrants", numsims = 100, seed = 7))
  expect_false(identical(sim_poi_prelim(numsims = 100, seed = 7)$DBD,
                         sim_poi_prelim(numsims = 100, seed = 8)$DBD))
})

test_that("scenario 2 birth dates are uniform over ext days", {
  start <- as.Date("1990/06/01")
  poi <- sim_poi_prelim(dateinit = "1990/06/01", scenario = 2, ext = 30,
                        numsims = n_big)
  days <- as.numeric(poi$DBD - start)
  expect_true(all(days >= 0 & days <= 30))
  # uniform on 0..30: mean 15, a third of them in the first 10 days
  expect_equal(mean(days), 15, tolerance = 0.02)
  expect_equal(mean(days < 10), 1 / 3, tolerance = 0.05)

  mp <- sim_mp_prelim(dateinit = "1990/06/01", scenario = 2, ext = 30,
                      numsims = n_big)
  days <- as.numeric(mp$DBD - start)
  expect_true(all(days >= 0 & days <= 30))
  expect_equal(mean(days), 15, tolerance = 0.02)
})

test_that("scenario 1 birth dates are ext times a gamma(12) number of days", {
  start <- as.Date("1975/01/01")
  # gamma with shape 12 and rate 1 has mean 12 and sd sqrt(12) = 3.46,
  # so with ext = 100: mean 1200 days, sd 346 days, never before dateinit
  for (f in list(sim_mp_prelim, sim_poi_prelim)) {
    days <- as.numeric(f(scenario = 1, ext = 100, numsims = n_big)$DBD - start)
    expect_true(all(days > 0))
    expect_equal(mean(days), 1200, tolerance = 0.01)
    expect_equal(stats::sd(days), sqrt(12) * 100, tolerance = 0.03)
  }
})

test_that("femaleprop of 1 or 0 gives only one sex", {
  for (f in list(sim_mp_prelim, sim_poi_prelim)) {
    for (ct in c("children", "migrants")) {
      expect_equal(unique(f(casetype = ct, femaleprop = 1, numsims = 200)$Sex),
                   "female")
      expect_equal(unique(f(casetype = ct, femaleprop = 0, numsims = 200)$Sex),
                   "male")
    }
  }
})

test_that("femaleprop sets the share of females", {
  for (f in list(sim_mp_prelim, sim_poi_prelim)) {
    for (ct in c("children", "migrants")) {
      sx <- f(casetype = ct, femaleprop = 0.3, numsims = n_big)$Sex
      expect_equal(mean(sx == "female"), 0.3, tolerance = 0.05)
    }
  }
})

test_that("regions follow region and regionprob", {
  # all mass on one region
  one <- c(0, 0, 1, 0, 0, 0)
  expect_equal(unique(sim_mp_prelim(regionprob = one, numsims = 200)[["Birth place"]]),
               "Africa")
  expect_equal(unique(sim_poi_prelim(regionprob = one, numsims = 200)$Region),
               "Africa")
  expect_equal(unique(sim_mp_prelim("migrants", regionprob = one, numsims = 200)$Region),
               "Africa")
  expect_equal(unique(sim_poi_prelim("migrants", regionprob = one, numsims = 200)$Region),
               "Africa")

  # custom names
  poi <- sim_poi_prelim(region = c("A", "B"), regionprob = c(0.25, 0.75),
                        numsims = n_big)
  expect_setequal(unique(poi$Region), c("A", "B"))
  expect_equal(mean(poi$Region == "B"), 0.75, tolerance = 0.02)

  # defaults: Asia and Oceania 0.1, the other four 0.2
  reg <- sim_poi_prelim("migrants", numsims = n_big)$Region
  expect_equal(mean(reg == "Asia"), 0.1, tolerance = 0.1)
  expect_equal(mean(reg == "Europe"), 0.2, tolerance = 0.1)
})

test_that("sim_poi_prelim birth types follow birthprob", {
  bt <- sim_poi_prelim(birthprob = c(0, 0, 1), numsims = 200)[["Birth-type"]]
  expect_equal(unique(bt), "unknown-adoption")

  # default c(0.09, 0.9, 0.01)
  bt <- sim_poi_prelim(numsims = n_big)[["Birth-type"]]
  expect_setequal(unique(bt), c("home birth", "hospital birth", "unknown-adoption"))
  expect_equal(mean(bt == "hospital birth"), 0.9, tolerance = 0.01)
  expect_equal(mean(bt == "home birth"), 0.09, tolerance = 0.1)
})

test_that("sim_mp_prelim months are 1 to 9, equally likely", {
  m <- sim_mp_prelim(numsims = n_big)$Month
  expect_setequal(unique(m), 1:9)
  expect_equal(mean(m == 1), 1 / 9, tolerance = 0.1)
  expect_equal(mean(m), 5, tolerance = 0.02)
})

test_that("migrants ages and heights", {
  poi <- sim_poi_prelim("migrants", numsims = n_big)
  # ages 4..70, uniform, mean (4 + 70) / 2 = 37
  expect_setequal(unique(poi$Age), 4:70)
  expect_equal(mean(poi$Age), 37, tolerance = 0.02)
  # heights normal with mean 170 and sd 15
  expect_equal(mean(poi$Height), 170, tolerance = 0.005)
  expect_equal(stats::sd(poi$Height), 15, tolerance = 0.03)

  mp <- sim_mp_prelim("migrants", numsims = n_big)
  # sim_mp_prelim draws ages 1..9 for migrants
  expect_setequal(unique(mp$Age), 1:9)
  expect_equal(mean(mp$Height), 170, tolerance = 0.005)
  expect_equal(stats::sd(mp$Height), 15, tolerance = 0.03)
})

test_that("sim_poi_prelim checks its arguments", {
  expect_error(sim_poi_prelim(casetype = "adults"), "casetype")
  expect_error(sim_poi_prelim(femaleprop = 1.5), "femaleprop")
  expect_error(sim_poi_prelim(femaleprop = -0.1), "femaleprop")
  expect_error(sim_poi_prelim(numsims = 0), "numsims")
  expect_error(sim_poi_prelim(region = c("A", "B"), regionprob = c(0.2, 0.3, 0.5)),
               "same length")
  expect_error(sim_poi_prelim(birthprob = c(0.5, 0.5)), "exactly 3")
})

test_that("sim_poi_prelim normalizes probabilities that don't sum to 1", {
  expect_warning(
    poi <- sim_poi_prelim(regionprob = c(0, 0, 0, 0, 0, 5), numsims = 100),
    "regionprob does not sum to 1"
  )
  expect_equal(unique(poi$Region), "Oceania")

  expect_warning(
    poi <- sim_poi_prelim(birthprob = c(2, 0, 0), numsims = 100),
    "birthprob does not sum to 1"
  )
  expect_equal(unique(poi[["Birth-type"]]), "home birth")
})
