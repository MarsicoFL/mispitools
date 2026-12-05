# plot_cpt(), plot_decision_curve() and plot_lr_distribution() return
# ggplot objects. These tests look at the data, layers and labels inside
# them, not at how the plots look. Inputs are small so the expected
# numbers can be worked out by hand.

# plot_cpt() calls par(), which would open a graphics device (Rplots.pdf)
# while testing, so draw into a null device instead.
plot_cpt_quiet <- function(pop, mp) {
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())
  plot_cpt(pop, mp)
}

cpt_names <- list(c("F-T1", "F-T0"), c("1", "2"))
pop_small <- matrix(c(0.1, 0.2, 0.3, 0.4), 2, 2, dimnames = cpt_names)
mp_small <- matrix(c(0.4, 0.2, 0.3, 0.1), 2, 2, dimnames = cpt_names)

test_that("plot_cpt has three panels with the two tables and log10 LR", {
  p <- plot_cpt_quiet(pop_small, mp_small)
  expect_s3_class(p, "patchwork")
  expect_length(p, 3)

  # melt goes down the columns: F-T1/1, F-T0/1, F-T1/2, F-T0/2
  expect_equal(p[[1]]$data$value, c(0.1, 0.2, 0.3, 0.4))
  expect_equal(p[[2]]$data$value, c(0.4, 0.2, 0.3, 0.1))
  # 0.4/0.1 = 4, 0.2/0.2 = 1, 0.3/0.3 = 1, 0.1/0.4 = 1/4
  expect_equal(p[[3]]$data$value, c(log10(4), 0, 0, -log10(4)))
  expect_equal(as.character(p[[3]]$data$Var1), c("F-T1", "F-T0", "F-T1", "F-T0"))
  expect_equal(as.character(p[[3]]$data$Var2), c("1", "1", "2", "2"))
})

test_that("plot_cpt panels have the right titles, labels and layers", {
  p <- plot_cpt_quiet(pop_small, mp_small)

  expect_equal(p[[1]]$labels$title, "P(D|H2)")
  expect_equal(p[[2]]$labels$title, "P(D|H1)")
  expect_equal(p[[3]]$labels$title, expression(log[10](LR)))

  for (i in 1:3) {
    expect_equal(p[[i]]$labels$x, "Hair color")
    expect_equal(p[[i]]$labels$y, "Sex - Age group")
    geoms <- unname(vapply(p[[i]]$layers, function(l) class(l$geom)[1], ""))
    expect_equal(geoms, c("GeomRaster", "GeomText"))
  }
  expect_equal(p[[1]]$labels$fill, "Prob")
  expect_equal(p[[3]]$labels$fill, "log10(LR)")

  # the two probability panels share a 0..1 colour scale, the LR one doesn't
  expect_equal(p[[1]]$scales$get_scales("fill")$limits, c(0, 1))
  expect_equal(p[[2]]$scales$get_scales("fill")$limits, c(0, 1))
  expect_null(p[[3]]$scales$get_scales("fill")$limits)

  # cell text is the value with two decimals
  lab <- ggplot2::layer_data(p[[3]], 2)$label
  expect_equal(trimws(lab), c("0.60", "0.00", "0.00", "-0.60"))

  expect_equal(p$patches$annotation$tag_levels, "A")
})

test_that("plot_cpt works on the package's own CPTs", {
  old <- options(mispitools.suppress_deprecation = TRUE)
  on.exit(options(old))
  pop <- cpt_population()
  mp <- cpt_missing_person(MPs = "F", MPc = 1)
  p <- plot_cpt_quiet(pop, mp)

  # 4 sex-age rows x 5 hair colours
  expect_equal(nrow(p[[3]]$data), 20)
  lr <- p[[3]]$data
  cell <- lr$Var1 == "F-T1" & lr$Var2 == 1
  expect_equal(lr$value[cell], log10(mp["F-T1", "1"] / pop["F-T1", "1"]))
})

# Five pairs of LRs, used for the decision curve:
#   Related   0.5  2    5    50  2000
#   Unrelated 0.1  0.5  1.5  3   10
lr_small <- data.frame(Related = c(0.5, 2, 5, 50, 2000),
                       Unrelated = c(0.1, 0.5, 1.5, 3, 10))

test_that("plot_decision_curve gives the FPR and FNR worked out by hand", {
  p <- plot_decision_curve(lr_small, LRmax = 10)
  d <- p$data

  expect_equal(d$x, 1:10)
  # FP = number of Unrelated LRs strictly above t
  # t = 1: 1.5, 3, 10 -> 3;  t = 2: 3, 10 -> 2;  t = 3..9: 10 -> 1;  t = 10: 0
  fp <- c(3, 2, 1, 1, 1, 1, 1, 1, 1, 0)
  # FN = number of Related LRs strictly below t
  # t = 1, 2: 0.5 -> 1;  t = 3..5: 0.5, 2 -> 2;  t = 6..10: 0.5, 2, 5 -> 3
  fn <- c(1, 1, 2, 2, 2, 3, 3, 3, 3, 3)
  expect_equal(d$w, fp)
  expect_equal(d$y, fp / 5)
  expect_equal(d$z, fn / 5)

  # FNR on the x axis, FPR on the y axis
  pts <- ggplot2::layer_data(p, 1)
  expect_equal(pts$x, fn / 5)
  expect_equal(pts$y, fp / 5)
})

test_that("plot_decision_curve labels the first and last threshold", {
  p <- plot_decision_curve(lr_small, LRmax = 10)
  geoms <- unname(vapply(p$layers, function(l) class(l$geom)[1], ""))
  expect_equal(geoms, c("GeomPoint", "GeomText"))
  expect_equal(ggplot2::layer_data(p, 2)$label, c(1, 10))

  expect_equal(p$scales$get_scales("x")$name, "False Negative Rate (FNR)")
  expect_equal(p$scales$get_scales("y")$name, "False Positive Rate (FPR)")
  expect_equal(p$labels$title, "Decision Curve")
})

test_that("plot_decision_curve uses 1000 thresholds by default", {
  p <- plot_decision_curve(lr_small)
  expect_equal(nrow(p$data), 1000)
  expect_equal(range(p$data$x), c(1, 1000))
  # 2000 is the only Related LR above 50, so FNR is 4/5 from t = 51 on
  expect_equal(p$data$z[p$data$x == 51], 4 / 5)
  expect_equal(p$data$z[p$data$x == 1000], 4 / 5)
})

# The same LRs in the list shape that sim_lr_genetic() returns
as_sim_list <- function(df) {
  wrap <- function(v) lapply(v, function(lr) list(LRtotal = c(`H1:H2` = lr)))
  list(Related = wrap(df$Related), Unrelated = wrap(df$Unrelated))
}

test_that("plot_decision_curve accepts the sim_lr_genetic list shape", {
  from_df <- plot_decision_curve(lr_small, LRmax = 10)
  from_list <- plot_decision_curve(as_sim_list(lr_small), LRmax = 10)
  expect_equal(from_list$data, from_df$data)
})

test_that("plot_lr_distribution draws the H1 and H2 densities of log10 LR", {
  p <- plot_lr_distribution(lr_small)

  geoms <- unname(vapply(p$layers, function(l) class(l$geom)[1], ""))
  expect_equal(geoms, c("GeomArea", "GeomArea"))

  # first layer is Related (blue), second is Unrelated (red)
  h1 <- ggplot2::layer_data(p, 1)
  h2 <- ggplot2::layer_data(p, 2)
  expect_equal(unique(h1$fill), "steelblue")
  expect_equal(unique(h2$fill), "#B71C1C")

  # each layer is a density, so its area is about 1 and its mean is about
  # the mean of the log10 LRs:
  #   Related   log10: -0.301, 0.301, 0.699, 1.699, 3.301 -> mean 1.140
  #   Unrelated log10: -1, -0.301, 0.176, 0.477, 1        -> mean 0.070
  dx1 <- diff(h1$x[1:2])
  dx2 <- diff(h2$x[1:2])
  expect_equal(sum(h1$y) * dx1, 1, tolerance = 0.01)
  expect_equal(sum(h2$y) * dx2, 1, tolerance = 0.01)
  expect_equal(sum(h1$x * h1$y) * dx1, 1.140, tolerance = 0.01)
  expect_equal(sum(h2$x * h2$y) * dx2, 0.070, tolerance = 0.05)

  # and it is the default kernel density of those values. Compared on the
  # data handed to each layer: ggplot2 3.4's stat_align interpolates the
  # drawn area onto a longer grid, so layer_data() has more rows there
  d1 <- p$layers[[1]]$data
  d2 <- p$layers[[2]]$data
  expect_equal(d1$x, stats::density(log10(lr_small$Related))$x)
  expect_equal(d1$y, stats::density(log10(lr_small$Related))$y)
  expect_equal(d2$x, stats::density(log10(lr_small$Unrelated))$x)
  expect_equal(d2$y, stats::density(log10(lr_small$Unrelated))$y)
})

test_that("plot_lr_distribution labels and list input", {
  p <- plot_lr_distribution(lr_small)
  expect_equal(p$labels$title, "Likelihood Ratio Distributions")
  expect_equal(p$labels$subtitle, "Blue = H1 (Related) | Red = H2 (Unrelated)")
  expect_equal(p$labels$x, expression(log[10](LR)))
  expect_equal(p$labels$y, "Density")

  from_list <- plot_lr_distribution(as_sim_list(lr_small))
  expect_equal(ggplot2::layer_data(from_list, 1)$y, ggplot2::layer_data(p, 1)$y)
  expect_equal(ggplot2::layer_data(from_list, 2)$y, ggplot2::layer_data(p, 2)$y)
})
