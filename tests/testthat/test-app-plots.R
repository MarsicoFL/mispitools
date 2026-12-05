# app_cpt_plots() and app_dist_plot() draw the CPT tab heatmaps and the
# distribution tab histogram. These tests check the data, layers and
# labels of the ggplot objects, not how they look.

cells <- list(c("F-T1", "F-T0"), c("Black", "Brown"))
# column-major: cells are (pop, mp) = (0.2, 0.8), (0.3, 0.1), (0.1, 0.05), (0.4, 0.05)
pop <- matrix(c(0.2, 0.3, 0.1, 0.4), 2, 2, dimnames = cells)
mp <- matrix(c(0.8, 0.1, 0.05, 0.05), 2, 2, dimnames = cells)

test_that("app_cpt_plots shows both tables and log10 LR", {
  p <- app_cpt_plots(pop, mp)
  expect_s3_class(p, "patchwork")
  expect_length(p, 3)

  expect_equal(p[[1]]$data$value, c(0.2, 0.3, 0.1, 0.4))
  expect_equal(p[[2]]$data$value, c(0.8, 0.1, 0.05, 0.05))
  # LRs 4, 1/3, 1/2, 1/8
  expect_equal(p[[3]]$data$value, log10(c(4, 1 / 3, 1 / 2, 1 / 8)))
  expect_equal(as.character(p[[3]]$data$Var1), c("F-T1", "F-T0", "F-T1", "F-T0"))
  expect_equal(as.character(p[[3]]$data$Var2), c("Black", "Black", "Brown", "Brown"))
})

test_that("app_cpt_plots titles, labels and cell text", {
  p <- app_cpt_plots(pop, mp)

  expect_equal(p[[1]]$labels$title, "P(D | H2)")
  expect_equal(p[[1]]$labels$subtitle, "Reference population")
  expect_equal(p[[2]]$labels$title, "P(D | H1)")
  expect_equal(p[[2]]$labels$subtitle, "If person IS the MP")
  expect_equal(p[[3]]$labels$title, expression(log[10](LR)))
  expect_equal(p[[3]]$labels$subtitle, "Evidence weight")

  for (i in 1:3) {
    expect_equal(p[[i]]$labels$x, "Hair Color")
    geoms <- unname(vapply(p[[i]]$layers, function(l) class(l$geom)[1], ""))
    expect_equal(geoms, c("GeomTile", "GeomText"))
  }

  # probability scales run from 0 to 1.1 x the largest cell
  expect_equal(p[[1]]$scales$get_scales("fill")$limits, c(0, 0.44))
  expect_equal(p[[2]]$scales$get_scales("fill")$limits, c(0, 0.88))

  # three decimals for probabilities, two for log10 LR
  expect_equal(ggplot2::layer_data(p[[1]], 2)$label,
               c("0.200", "0.300", "0.100", "0.400"))
  expect_equal(ggplot2::layer_data(p[[3]], 2)$label,
               c("0.60", "-0.48", "-0.30", "-0.90"))
})

test_that("app_cpt_plots shows 0 where P(D | H2) is 0", {
  pop0 <- pop
  pop0["F-T0", "Brown"] <- 0
  p <- app_cpt_plots(pop0, mp)
  expect_equal(p[[3]]$data$value, c(log10(4), log10(1 / 3), log10(1 / 2), 0))
})

d <- app_lr_distributions(pop, mp)

test_that("app_dist_plot bins the weighted log10 LRs", {
  p <- app_dist_plot(d$H1, d$H2)

  geoms <- unname(vapply(p$layers, function(l) class(l$geom)[1], ""))
  expect_equal(geoms, c("GeomBar", "GeomVline"))
  expect_equal(ggplot2::layer_data(p, 2)$xintercept, 0)

  # bins are 0.25 wide and centred on multiples of 0.25:
  #   log10 LR  0.602 -> 0.5,  -0.477 -> -0.5,  -0.301 -> -0.25,  -0.903 -> -1
  h <- ggplot2::layer_data(p, 1)
  h <- h[h$count > 0, ]
  expect_equal(h$xmax - h$xmin, rep(0.25, 8))

  h1 <- h[h$fill == "#2171b5", ]
  expect_equal(h1$x, c(-1, -0.5, -0.25, 0.5))
  expect_equal(h1$count, c(0.05, 0.1, 0.05, 0.8))

  h2 <- h[h$fill == "#cb181d", ]
  expect_equal(h2$x, c(-1, -0.5, -0.25, 0.5))
  expect_equal(h2$count, c(0.4, 0.3, 0.1, 0.2))
})

test_that("app_dist_plot labels, bin width and empty input", {
  p <- app_dist_plot(d$H1, d$H2)
  expect_equal(unique(p$data$Hypothesis),
               c("H1: Person IS the MP", "H2: Person is NOT the MP"))
  expect_equal(p$labels$y, "Density")
  expect_equal(p$labels$subtitle, "Vertical line: LR = 1 (uninformative)")

  wide <- ggplot2::layer_data(app_dist_plot(d$H1, d$H2, binwidth = 0.5), 1)
  expect_equal(unique(wide$xmax - wide$xmin), 0.5)

  empty <- app_dist_plot(d$H1[0, ], d$H2)
  expect_equal(ggplot2::layer_data(empty, 1)$label, "Insufficient data")
})

test_that("CPT and distribution tabs render their plots", {
  skip_if_not_installed("shiny")
  shiny::testServer(mispitools_app(), {
    session$setInputs(cpt_MPs = "F", cpt_MPa = 40, cpt_MPr = 6,
                      cpt_MPc = "2", cpt_eps = 0.05, cpt_epa = 0.05,
                      cpt_epc = 0.05, cpt_propF = 0.51)
    expect_match(output$cpt_plots$src, "^data:image/png")
    expect_match(output$dist_plot$src, "^data:image/png")
  })
})
