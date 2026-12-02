# app_cpt_pop() and app_cpt_mp() build the two tables of the app's CPT tab.
# Every cell is a product of a few numbers, so the cases below are worked
# out by hand.

hair <- c(Black = 0.08, Brown = 0.45, Blonde = 0.30, Red = 0.07, Gray = 0.10)

test_that("app_cpt_pop matches the hand calculation", {
  out <- app_cpt_pop(propF = 0.51, MPa = 40, MPr = 6, propC = hair)
  # interval 34..46, P(T1) = 12 / 80 = 0.15
  sex_age <- c(`F-T1` = 0.51 * 0.15, `F-T0` = 0.51 * 0.85,
               `M-T1` = 0.49 * 0.15, `M-T0` = 0.49 * 0.85)
  expected <- outer(sex_age, hair)

  expect_equal(out, expected)
  expect_equal(out["F-T1", "Brown"], 0.51 * 0.15 * 0.45)
  expect_equal(sum(out), 1)
  expect_equal(colSums(out), hair)
})

test_that("app_cpt_pop clamps the age interval to [1, 80]", {
  p_t1 <- function(MPa, MPr) {
    out <- app_cpt_pop(0.5, MPa, MPr, hair)
    sum(out[c("F-T1", "M-T1"), ])
  }
  # 78 +/- 6 -> 72..80, 3 +/- 6 -> 1..9, both 8 / 80
  expect_equal(p_t1(78, 6), 8 / 80)
  expect_equal(p_t1(3, 6), 8 / 80)
  # the whole range is 79 / 80, so the 0.999 cap is not reached
  expect_equal(p_t1(40, 50), 79 / 80)
  # a zero-width interval hits the 0.001 floor
  expect_equal(p_t1(40, 0), 0.001)
})

test_that("app_cpt_mp matches the hand calculation", {
  out <- app_cpt_mp(MPs = "F", MPc = 2, eps = 0.1, epa = 0.2, epc = 0.08,
                    hair_names = names(hair))
  sex_age <- c(`F-T1` = 0.9 * 0.8, `F-T0` = 0.9 * 0.2,
               `M-T1` = 0.1 * 0.8, `M-T0` = 0.1 * 0.2)
  # 1 - epc for the MP's colour, epc / 4 for each of the others
  colour <- setNames(c(0.02, 0.92, 0.02, 0.02, 0.02), names(hair))
  expected <- outer(sex_age, colour)

  expect_equal(out, expected)
  expect_equal(out["F-T1", "Brown"], 0.6624)
  expect_equal(out["M-T0", "Black"], 0.0004)
  expect_equal(sum(out), 1)
})

test_that("app_cpt_mp for a male MP swaps the sex rows", {
  f <- app_cpt_mp("F", 4, 0.1, 0.2, 0.3, names(hair))
  m <- app_cpt_mp("M", 4, 0.1, 0.2, 0.3, names(hair))
  expect_equal(unname(m[c("M-T1", "M-T0"), ]), unname(f[c("F-T1", "F-T0"), ]))
  expect_equal(unname(m[c("F-T1", "F-T0"), ]), unname(f[c("M-T1", "M-T0"), ]))
})

test_that("app_cpt_mp with no errors puts all mass on one cell", {
  out <- app_cpt_mp("M", 5, 0, 0, 0, names(hair))
  expect_equal(out["M-T1", "Gray"], 1)
  expect_equal(sum(out), 1)
})

test_that("CPT ratio gives the same LR as the individual app_lr_* helpers", {
  pop <- app_cpt_pop(0.51, 35, 5, hair)
  mp <- app_cpt_mp("F", 2, 0.05, 0.05, 0.1, names(hair))
  lr <- mp / pop

  # observed female, in range, brown hair (the MP's colour)
  expect_equal(lr["F-T1", "Brown"],
               unname(app_lr_sex("F", "F", 0.05, 0.51) *
                      app_lr_age(35, 5, 33, 0.05) *
                      app_lr_hair(2, 2, 0.1, hair)))
  # observed male, out of range, red hair
  expect_equal(lr["M-T0", "Red"],
               unname(app_lr_sex("F", "M", 0.05, 0.51) *
                      app_lr_age(35, 5, 60, 0.05) *
                      app_lr_hair(2, 4, 0.1, hair)))
})

test_that("CPT tab reactives use the helpers with the tab's inputs", {
  skip_if_not_installed("shiny")
  shiny::testServer(mispitools_app(), {
    session$setInputs(cpt_MPs = "M", cpt_MPa = 78, cpt_MPr = 6,
                      cpt_MPc = "3", cpt_eps = 0.05, cpt_epa = 0.1,
                      cpt_epc = 0.2, cpt_propF = 0.4)
    expect_equal(cpt_pop(), app_cpt_pop(0.4, 78, 6, hair))
    expect_equal(cpt_mp(), app_cpt_mp("M", 3, 0.05, 0.1, 0.2, names(hair)))
  })
})
