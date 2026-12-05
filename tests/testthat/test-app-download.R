# The distribution tab's PDF download.

test_that("the distribution download saves the plot shown on screen", {
  skip_if_not_installed("shiny")
  hair <- c(Black = 0.08, Brown = 0.45, Blonde = 0.30, Red = 0.07, Gray = 0.10)
  d <- app_lr_distributions(app_cpt_pop(0.5, 40, 5, hair),
                            app_cpt_mp("F", 2, 0.05, 0.05, 0.05, names(hair)))

  saved <- NULL
  real_plot <- app_dist_plot
  local_mocked_bindings(app_dist_plot = function(distH1, distH2, ...) {
    p <- real_plot(distH1, distH2, ...)
    saved <<- p
    p
  })

  shiny::testServer(mispitools_app(), {
    session$setInputs(cpt_propF = 0.5, cpt_MPa = 40, cpt_MPr = 5,
                      cpt_MPs = "F", cpt_MPc = "2", cpt_eps = 0.05,
                      cpt_epa = 0.05, cpt_epc = 0.05)
    saved <<- NULL
    path <- output$dl_dist_plot
    expect_true(file.exists(path))
    expect_equal(rawToChar(readBin(path, "raw", 4)), "%PDF")
  })

  # what went into the PDF is the weighted histogram of the log10 LRs
  # themselves, the same as on screen (the old download plotted
  # log10 of the positive values of both columns, weights included)
  expect_false(is.null(saved))
  expect_equal(ggplot2::layer_data(saved, 1),
               ggplot2::layer_data(app_dist_plot(d$H1, d$H2), 1))
  expect_equal(saved$data$logLR, c(d$H1$x, d$H2$x))
  expect_equal(saved$data$w, c(d$H1$w, d$H2$w))
})
