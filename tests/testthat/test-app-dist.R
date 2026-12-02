# app_lr_distributions(), app_calc_metrics() and app_roc() are behind the
# app's distribution and decision tabs. The tables here are 2 x 2 so all
# the numbers can be worked out by hand.

# column-major: cells are (pop, mp) = (0.2, 0.8), (0.3, 0.1), (0.1, 0.05), (0.4, 0.05)
pop <- matrix(c(0.2, 0.3, 0.1, 0.4), 2, 2)
mp <- matrix(c(0.8, 0.1, 0.05, 0.05), 2, 2)
# LRs 4, 1/3, 1/2, 1/8
log_lr <- log10(c(4, 1 / 3, 1 / 2, 1 / 8))

test_that("app_lr_distributions gives each cell's log10 LR and weight", {
  d <- app_lr_distributions(pop, mp)
  expect_equal(d$H1$x, log_lr)
  expect_equal(d$H1$w, c(0.8, 0.1, 0.05, 0.05))
  expect_equal(d$H2$x, log_lr)
  expect_equal(d$H2$w, c(0.2, 0.3, 0.1, 0.4))
})

test_that("app_lr_distributions drops zero cells and rescales the weights", {
  # P(D | H1) = 0 in the last two cells -> LR 0, log10 LR -Inf, dropped
  d <- app_lr_distributions(pop, matrix(c(0.8, 0.2, 0, 0), 2, 2))
  expect_equal(d$H1$x, log10(c(4, 2 / 3)))
  expect_equal(d$H1$w, c(0.8, 0.2))
  # H2 keeps 0.2 and 0.3 of the population, rescaled to 0.4 and 0.6
  expect_equal(d$H2$w, c(0.4, 0.6))

  # P(D | H2) = 0 -> LR set to NA, dropped
  d <- app_lr_distributions(matrix(c(0.5, 0.5, 0, 0), 2, 2), mp)
  expect_equal(d$H1$x, log10(c(1.6, 0.2)))
  expect_equal(d$H1$w, c(0.8, 0.1) / 0.9)
})

test_that("app_lr_distributions on the app's default case", {
  hair <- c(Black = 0.08, Brown = 0.45, Blonde = 0.30, Red = 0.07, Gray = 0.10)
  d <- app_lr_distributions(app_cpt_pop(0.51, 40, 6, hair),
                            app_cpt_mp("F", 2, 0.05, 0.05, 0.05, names(hair)))
  expect_equal(nrow(d$H1), 20)
  expect_equal(sum(d$H1$w), 1)
  expect_equal(sum(d$H2$w), 1)
  # the mean log LR is positive under H1 and negative under H2
  expect_gt(sum(d$H1$x * d$H1$w), 0)
  expect_lt(sum(d$H2$x * d$H2$w), 0)
})

d_small <- app_lr_distributions(pop, mp)

test_that("app_calc_metrics matches the hand calculation", {
  # threshold 0: only the LR 4 cell is positive
  m <- app_calc_metrics(d_small$H1, d_small$H2, 0)
  expect_equal(m$TPR, 0.8)
  expect_equal(m$FNR, 0.2)
  expect_equal(m$FPR, 0.2)
  expect_equal(m$TNR, 0.8)
  # (0.8 * 0.8 - 0.2 * 0.2) / sqrt(1 * 1 * 1 * 1)
  expect_equal(m$MCC, 0.6)

  # threshold -0.4: LR 4 and LR 1/2 (log10 -0.301) are positive
  m <- app_calc_metrics(d_small$H1, d_small$H2, -0.4)
  expect_equal(m$TPR, 0.85)
  expect_equal(m$FNR, 0.15)
  expect_equal(m$FPR, 0.3)
  expect_equal(m$TNR, 0.7)
  # (0.85 * 0.7 - 0.3 * 0.15) / sqrt(1.15 * 1 * 1 * 0.85)
  expect_equal(m$MCC, 0.55 / sqrt(1.15 * 0.85))
})

test_that("app_calc_metrics counts a value equal to the threshold as positive", {
  m <- app_calc_metrics(d_small$H1, d_small$H2, d_small$H1$x[1])
  expect_equal(m$TPR, 0.8)
  expect_equal(m$FPR, 0.2)
})

test_that("app_calc_metrics edge cases", {
  # above every value: nothing positive, MCC denominator is 0 -> MCC 0
  m <- app_calc_metrics(d_small$H1, d_small$H2, 1)
  expect_equal(c(m$TPR, m$FNR, m$FPR, m$TNR, m$MCC), c(0, 1, 0, 1, 0))

  empty <- data.frame(x = numeric(0), w = numeric(0))
  m <- app_calc_metrics(empty, d_small$H2, 0)
  expect_equal(m, list(TPR = NA, FNR = NA, FPR = NA, TNR = NA, MCC = NA))
})

test_that("app_roc gives the curve and AUC worked out by hand", {
  r <- app_roc(d_small$H1, d_small$H2)

  expect_equal(nrow(r$data), 100)
  # thresholds go from 0.1 below the smallest log10 LR to 0.1 above the largest
  expect_equal(r$data$th[1], log10(1 / 8) - 0.1)
  expect_equal(r$data$th[100], log10(4) + 0.1)
  expect_equal(c(r$data$FPR[1], r$data$TPR[1]), c(1, 1))
  expect_equal(c(r$data$FPR[100], r$data$TPR[100]), c(0, 0))

  # the corners of the curve, lowering the threshold one cell at a time:
  # (0, 0) -> (0.2, 0.8) -> (0.3, 0.85) -> (0.6, 0.95) -> (1, 1)
  pts <- unique(r$data[, c("FPR", "TPR")])
  expect_equal(nrow(pts), 5)
  expect_equal(sort(pts$FPR), c(0, 0.2, 0.3, 0.6, 1))
  expect_equal(sort(pts$TPR), c(0, 0.8, 0.85, 0.95, 1))

  # trapezoids: 0.2 * 0.4 + 0.1 * 0.825 + 0.3 * 0.9 + 0.4 * 0.975 = 0.8225
  expect_equal(r$AUC, 0.8225)
})

test_that("app_roc edge cases", {
  # same table under both hypotheses: every LR is 1, a single value
  d <- app_lr_distributions(pop, pop)
  r <- app_roc(d$H1, d$H2)
  expect_equal(r$AUC, 0.5)
  expect_equal(r$data, data.frame(th = 0, TPR = 1, FPR = 1))

  empty <- data.frame(x = numeric(0), w = numeric(0))
  r <- app_roc(empty, empty)
  expect_true(is.na(r$AUC))
  expect_equal(nrow(r$data), 0)
})

test_that("distribution and decision tabs use the helpers", {
  skip_if_not_installed("shiny")
  shiny::testServer(mispitools_app(), {
    session$setInputs(cpt_MPs = "F", cpt_MPa = 40, cpt_MPr = 6,
                      cpt_MPc = "2", cpt_eps = 0.05, cpt_epa = 0.05,
                      cpt_epc = 0.05, cpt_propF = 0.51, dec_threshold = 0.5)
    expect_equal(lr_dists(), app_lr_distributions(cpt_pop(), cpt_mp()))

    m <- app_calc_metrics(lr_dists()$H1, lr_dists()$H2, 0.5)
    expect_match(output$dec_metrics, sprintf("True Positive Rate:   %.3f", m$TPR),
                 fixed = TRUE)
    expect_match(output$dec_metrics, sprintf("MCC:  %.3f", m$MCC), fixed = TRUE)
  })
})
