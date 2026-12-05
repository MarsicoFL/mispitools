# Helpers behind the distribution tab's summaries and ROC curve and the
# decision tab's metrics and ROC curve.

# Two small distributions whose numbers are easy to follow by hand:
#   H1: log10 LR -1, 0, 2 with weights 0.25, 0.25, 0.5
#   H2: log10 LR -2, -1, 1 with weights 0.5, 0.25, 0.25
h1 <- data.frame(x = c(-1, 0, 2), w = c(0.25, 0.25, 0.5))
h2 <- data.frame(x = c(-2, -1, 1), w = c(0.5, 0.25, 0.25))

test_that("app_print_dist_stats prints the weighted mean and range", {
  out <- capture.output(app_print_dist_stats(h1, "Expected evidence weight favors H1"))
  # mean: -1 * 0.25 + 0 * 0.25 + 2 * 0.5 = 0.75
  expect_equal(out, c("Weighted mean log10(LR): 0.750 ",
                      "Range: [ -1.000 , 2.000 ]",
                      "",
                      "Expected evidence weight favors H1"))

  # mean: -2 * 0.5 - 1 * 0.25 + 1 * 0.25 = -1
  out2 <- capture.output(app_print_dist_stats(h2, "Expected evidence weight under H2"))
  expect_equal(out2[1], "Weighted mean log10(LR): -1.000 ")
  expect_equal(out2[2], "Range: [ -2.000 , 1.000 ]")

  # renderPrint() prints a visible return value, so this must return
  # invisibly or the tab shows a stray NULL under the message
  empty <- data.frame(x = numeric(0), w = numeric(0))
  capture.output(res <- withVisible(app_print_dist_stats(empty, "unused")))
  expect_false(res$visible)
  expect_equal(capture.output(app_print_dist_stats(empty, "unused")),
               "No data available")
})

test_that("app_print_metrics prints the four rates and the MCC", {
  # at threshold 0: TP = 0.25 + 0.5, FN = 0.25, FP = 0.25, TN = 0.75
  # MCC = (0.75 * 0.75 - 0.25 * 0.25) / sqrt(1 * 1 * 1 * 1) = 0.5
  m <- app_calc_metrics(h1, h2, 0)
  out <- capture.output(app_print_metrics(m, 0))
  expect_equal(out, c("At threshold log10(LR) = 0 ",
                      "========================================",
                      "",
                      "True Positive Rate:   0.750 ",
                      "False Positive Rate:  0.250 ",
                      "False Negative Rate:  0.250 ",
                      "True Negative Rate:   0.750 ",
                      "",
                      "MCC:  0.500 "))
})

test_that("app_roc_plot draws the ROC table and reports the AUC", {
  roc <- list(data = data.frame(th = c(3, 1, -3), TPR = c(0, 0.5, 1),
                                FPR = c(0, 0, 1)),
              AUC = 0.75)
  p <- app_roc_plot(roc)
  expect_s3_class(p, "ggplot")
  expect_equal(p$labels$title, "ROC Curve (AUC = 0.750)")
  expect_equal(p$labels$x, "False Positive Rate (1 - Specificity)")
  expect_equal(p$labels$y, "True Positive Rate (Sensitivity)")

  line <- ggplot2::layer_data(p, 1)
  # geom_line sorts by x; within FPR = 0 the original order is kept
  expect_equal(line$x, c(0, 0, 1))
  expect_equal(line$y, c(0, 0.5, 1))

  empty <- list(data = data.frame(th = numeric(0), TPR = numeric(0),
                                  FPR = numeric(0)), AUC = NA)
  p0 <- app_roc_plot(empty)
  expect_equal(ggplot2::layer_data(p0, 1)$label, "Insufficient data")
})

test_that("app_dec_roc_plot marks the ROC point nearest the threshold", {
  roc <- list(data = data.frame(th = c(-2, 0, 1, 3), TPR = c(1, 0.75, 0.5, 0),
                                FPR = c(1, 0.25, 0.25, 0)),
              AUC = 0.8125)
  # 0.8 is closest to th = 1, the third row
  p <- app_dec_roc_plot(roc, 0.8)
  expect_equal(p$labels$title, "ROC Curve (AUC = 0.812)")
  expect_equal(p$labels$subtitle,
               "Red point: current threshold (log10(LR) = 0.8)")
  for (layer in 2:3) {
    pt <- ggplot2::layer_data(p, layer)
    expect_equal(c(pt$x, pt$y), c(0.25, 0.5))
  }
  expect_equal(ggplot2::layer_data(p, 2)$colour, "#e53e3e")
  expect_equal(ggplot2::layer_data(p, 3)$colour, "white")

  empty <- list(data = data.frame(th = numeric(0), TPR = numeric(0),
                                  FPR = numeric(0)), AUC = NA)
  expect_equal(ggplot2::layer_data(app_dec_roc_plot(empty, 0), 1)$label,
               "Insufficient data")
})

test_that("distribution and decision tabs print what the helpers print", {
  skip_if_not_installed("shiny")
  shiny::testServer(mispitools_app(), {
    session$setInputs(cpt_propF = 0.5, cpt_MPa = 40, cpt_MPr = 5,
                      cpt_MPs = "F", cpt_MPc = "2", cpt_eps = 0.05,
                      cpt_epa = 0.05, cpt_epc = 0.05, dec_threshold = 1)
    hair <- c(Black = 0.08, Brown = 0.45, Blonde = 0.30, Red = 0.07,
              Gray = 0.10)
    d <- app_lr_distributions(app_cpt_pop(0.5, 40, 5, hair),
                              app_cpt_mp("F", 2, 0.05, 0.05, 0.05, names(hair)))
    expect_equal(output$dist_stats_h1,
                 paste(capture.output(app_print_dist_stats(
                   d$H1, "Expected evidence weight favors H1")), collapse = "\n"))
    expect_equal(output$dec_metrics,
                 paste(capture.output(app_print_metrics(
                   app_calc_metrics(d$H1, d$H2, 1), 1)), collapse = "\n"))
  })
})
