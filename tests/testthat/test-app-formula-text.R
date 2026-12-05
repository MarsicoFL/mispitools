# Helpers behind the worked formulas of the individual evidence and
# combine tabs.

test_that("app_print_sex_formula shows both probabilities and the LR", {
  # match: P(F | H1) = 0.95, P(F | H2) = 0.4, LR = 0.95 / 0.4 = 2.375
  out <- capture.output(app_print_sex_formula("F", "F", 0.05, 0.4,
                                              app_lr_sex("F", "F", 0.05, 0.4)))
  expect_equal(out, c("Sex Evidence (match)",
                      "----------------------------------------",
                      "P(observed | H1) = 1 - eps = 0.95 ",
                      "P(observed | H2) = 0.4 ",
                      "LR = 2.375 "))

  # mismatch: P(M | H1) = 0.05, P(M | H2) = 0.6, LR = 0.05 / 0.6
  out <- capture.output(app_print_sex_formula("F", "M", 0.05, 0.4,
                                              app_lr_sex("F", "M", 0.05, 0.4)))
  expect_equal(out[1], "Sex Evidence (mismatch)")
  expect_equal(out[3], "P(observed | H1) = eps = 0.05 ")
  expect_equal(out[4], "P(observed | H2) = 0.6 ")
  expect_equal(out[5], "LR = 0.0833 ")
})

test_that("app_print_age_formula shows the interval and the LR", {
  # 40 +/- 5 covers 10 of 80 years: LR = 0.95 / 0.125 = 7.6
  out <- capture.output(app_print_age_formula(40, 5, 42, 0.05,
                                              app_lr_age(40, 5, 42, 0.05)))
  expect_equal(out, c("Age Evidence (in range)",
                      "----------------------------------------",
                      "MP age: 40 +/- 5 years",
                      "Observed: 42 years",
                      "P(in range | H1) = 1 - eps = 0.95 ",
                      "P(in range | H2) = 0.125 ",
                      "LR = 7.6 "))

  # outside: LR = 0.05 / 0.875
  out <- capture.output(app_print_age_formula(40, 5, 60, 0.05,
                                              app_lr_age(40, 5, 60, 0.05)))
  expect_equal(out[1], "Age Evidence (out of range)")
  expect_equal(out[5], "P(out of range | H1) = eps = 0.05 ")
  expect_equal(out[6], "P(out of range | H2) = 0.875 ")
  expect_equal(out[7], sprintf("LR = %s ", round(0.05 / 0.875, 4)))
})

test_that("app_print_hair_formula names the colours and the frequency", {
  freq <- c(Black = 0.08, Brown = 0.45, Blonde = 0.30, Red = 0.07, Gray = 0.10)
  labels <- c("1" = "Black", "2" = "Brown", "3" = "Blonde", "4" = "Red",
              "5" = "Gray/White")
  # mismatch, 5 colours: P(Red | H1) = 0.1 / 4, LR = 0.025 / 0.07
  out <- capture.output(app_print_hair_formula("2", "4", freq, labels,
                                               app_lr_hair(2, 4, 0.1, freq)))
  expect_equal(out, c("Hair Color Evidence (mismatch)",
                      "----------------------------------------",
                      "MP: Brown ",
                      "Observed: Red ",
                      "Population frequency: 0.07 ",
                      sprintf("LR = %s ", round(0.025 / 0.07, 4))))
})

test_that("app_print_comb_formula multiplies the selected LRs", {
  out <- capture.output(app_print_comb_formula(c(2, 0.5, 3)))
  expect_equal(out, c("2.00 x 0.50 x 3.00 ", "= 3.00 "))

  capture.output(res <- withVisible(app_print_comb_formula(c())))
  expect_false(res$visible)
  expect_equal(capture.output(app_print_comb_formula(c())),
               "No evidence selected")
})

test_that("individual and combine tabs print what the helpers print", {
  skip_if_not_installed("shiny")
  shiny::testServer(mispitools_app(), {
    session$setInputs(indiv_type = "age", indiv_MPa = 40, indiv_MPr = 5,
                      indiv_obsAge = 42, indiv_epa = 0.05)
    expect_equal(output$indiv_formula,
                 paste(capture.output(app_print_age_formula(
                   40, 5, 42, 0.05, 0.95 / 0.125)), collapse = "\n"))

    session$setInputs(comb_use_sex = TRUE, comb_use_age = FALSE,
                      comb_use_hair = TRUE,
                      comb_MPs = "F", comb_obsSex = "F", comb_eps = 0.05,
                      comb_MPa = 35, comb_MPr = 5, comb_obsAge = 30,
                      comb_epa = 0.05,
                      comb_MPc = "2", comb_obsC = "2", comb_epc = 0.1)
    expect_equal(output$comb_formula,
                 paste(capture.output(app_print_comb_formula(
                   c(0.95 / 0.51, 0.9 / 0.45))), collapse = "\n"))
  })
})

test_that("app_print_age_formula uses the interval the LR was computed on", {
  # 5 +/- 10 is clamped to [1, 15], 14 of 80 years, so
  # P(in range | H2) = 0.175 and LR = 0.95 / 0.175, not 0.95 / 0.25
  lr <- app_lr_age(5, 10, 8, 0.05)
  expect_equal(lr, 0.95 / 0.175)
  out <- capture.output(app_print_age_formula(5, 10, 8, 0.05, lr))
  expect_equal(out[6], "P(in range | H2) = 0.175 ")

  # 78 +/- 5 is clamped to [73, 80]: an observed 82 is out of range,
  # which is what the LR used (0.05 / (1 - 7 / 80))
  lr <- app_lr_age(78, 5, 82, 0.05)
  expect_equal(lr, 0.05 / (1 - 7 / 80))
  out <- capture.output(app_print_age_formula(78, 5, 82, 0.05, lr))
  expect_equal(out[1], "Age Evidence (out of range)")
  expect_equal(out[6], sprintf("P(out of range | H2) = %s ", round(1 - 7 / 80, 4)))

  # a range wider than the 80 years is clamped to [1, 80], 79 of 80 years
  out <- capture.output(app_print_age_formula(40, 50, 40, 0.05,
                                              app_lr_age(40, 50, 40, 0.05)))
  expect_equal(out[6], "P(in range | H2) = 0.9875 ")
})
