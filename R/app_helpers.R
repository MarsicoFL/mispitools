# Computations used by mispitools_app(), kept outside the app so they can
# be called and tested without starting Shiny. They used to be defined
# inside mispitools_app() itself. The bodies are unchanged from that
# version; only the names gained an app_ prefix so they don't get mixed
# up with the exported lr_*() functions, which use different models.

#' LR for sex evidence, as shown in the app
#'
#' @param MPs Sex of the missing person, `"F"` or `"M"`.
#' @param obsSex Observed sex of the unidentified person, `"F"` or `"M"`.
#' @param eps Probability that the recorded sex is wrong.
#' @param propF Proportion of females in the population.
#' @return The LR, a length-one numeric named after `obsSex`.
#' @noRd
app_lr_sex <- function(MPs, obsSex, eps, propF) {
  propS <- c(F = propF, M = 1 - propF)
  if (MPs == obsSex) {
    LR <- (1 - eps) / propS[obsSex]
  } else {
    LR <- eps / propS[obsSex]
  }
  LR
}

#' LR for age evidence, as shown in the app
#'
#' Population ages are taken as uniform on 80 years. The interval
#' `MPa +/- MPr` is clamped to `[1, 80]`, and P(in range | H2) is kept
#' inside `[0.001, 0.999]`.
#'
#' @param MPa Missing person's age.
#' @param MPr Half-width of the age interval.
#' @param obsAge Observed (estimated) age of the unidentified person.
#' @param epa Probability that the age falls outside the interval under H1.
#' @return The LR as a single number.
#' @noRd
app_lr_age <- function(MPa, MPr, obsAge, epa) {
  MPmin <- max(1, MPa - MPr)
  MPmax <- min(80, MPa + MPr)
  T1p <- (MPmax - MPmin) / 80
  T1p <- max(0.001, min(0.999, T1p))
  T0p <- 1 - T1p

  if (obsAge >= MPmin && obsAge <= MPmax) {
    LR <- (1 - epa) / T1p
  } else {
    LR <- epa / T0p
  }
  LR
}

#' LR for hair colour evidence, as shown in the app
#'
#' Uniform error model: the observed colour equals the missing person's
#' with probability `1 - epc`, otherwise it is any of the other colours
#' with equal probability.
#'
#' @param MPc Missing person's hair colour, an index into `propC`.
#' @param obsC Observed hair colour, an index into `propC`.
#' @param epc Probability that the observed colour is wrong.
#' @param propC Population frequency of each colour.
#' @return The LR, a length-one numeric (keeps the name of `propC[obsC]`).
#' @noRd
app_lr_hair <- function(MPc, obsC, epc, propC) {
  # Uniform error model
  n_colors <- length(propC)
  if (MPc == obsC) {
    p_obs_h1 <- 1 - epc
  } else {
    p_obs_h1 <- epc / (n_colors - 1)
  }
  LR <- p_obs_h1 / propC[obsC]
  LR
}

#' CPT under H2 (population), as used by the app's CPT tab
#'
#' P(observed sex, age group, hair colour | H2) as a product of independent
#' marginals. Population ages are uniform on 80 years; the interval
#' `MPa +/- MPr` is clamped to `[1, 80]` and P(T1) is kept inside
#' `[0.001, 0.999]`, the same as in [app_lr_age()].
#'
#' @param propF Proportion of females in the population.
#' @param MPa Missing person's age.
#' @param MPr Half-width of the age interval.
#' @param propC Population frequency of each hair colour (named).
#' @return A 4 x length(propC) matrix, rows `F-T1`, `F-T0`, `M-T1`, `M-T0`,
#'   columns named after `propC`.
#' @noRd
app_cpt_pop <- function(propF, MPa, MPr, propC) {
  Age <- seq(1, 80)
  MPmin <- max(1, MPa - MPr)
  MPmax <- min(80, MPa + MPr)
  T1p <- (MPmax - MPmin) / length(Age)
  T1p <- max(0.001, min(0.999, T1p))
  T0p <- 1 - T1p
  propS <- c(propF, 1 - propF)
  jointname <- c("F-T1", "F-T0", "M-T1", "M-T0")
  jointprob <- c(propS[1]*T1p, propS[1]*T0p, propS[2]*T1p, propS[2]*T0p)
  names(jointprob) <- jointname
  CPT_POP <- outer(jointprob, propC)
  rownames(CPT_POP) <- jointname
  colnames(CPT_POP) <- names(propC)
  return(CPT_POP)
}

#' CPT under H1 (missing person), as used by the app's CPT tab
#'
#' Sex and age-group errors `eps` and `epa`, times the uniform hair colour
#' error model of [app_lr_hair()]: the observed colour is the missing
#' person's with probability `1 - epc`, otherwise any of the other 4.
#'
#' @param MPs Sex of the missing person, `"F"` or `"M"`.
#' @param MPc Missing person's hair colour, 1 to 5.
#' @param eps Probability that the recorded sex is wrong.
#' @param epa Probability that the age falls outside the interval.
#' @param epc Probability that the observed hair colour is wrong.
#' @param hair_names Column names for the 5 hair colours.
#' @return A 4 x 5 matrix, rows `F-T1`, `F-T0`, `M-T1`, `M-T0`.
#' @noRd
app_cpt_mp <- function(MPs, MPc, eps, epa, epc, hair_names) {
  jointname <- c("F-T1", "F-T0", "M-T1", "M-T0")
  if (MPs == "F") {
    jointprob <- c((1-eps)*(1-epa), (1-eps)*epa, eps*(1-epa), eps*epa)
  } else {
    jointprob <- c(eps*(1-epa), eps*epa, (1-eps)*(1-epa), (1-eps)*epa)
  }
  names(jointprob) <- jointname

  # Build error matrix for hair color (uniform error model)
  n_colors <- 5
  errorMat <- matrix(epc / (n_colors - 1), nrow = n_colors, ncol = n_colors)
  diag(errorMat) <- 1 - epc
  # Normalize rows
  errorMat <- errorMat / rowSums(errorMat)

  probC <- errorMat[MPc, ]
  CPT_MP <- outer(jointprob, probC)
  rownames(CPT_MP) <- jointname
  colnames(CPT_MP) <- hair_names
  return(CPT_MP)
}

#' LR distributions under H1 and H2, as shown in the app
#'
#' Every cell of the two CPTs is one possible observation. Its log10 LR is
#' `log10(CPT_MP / CPT_POP)`, weighted by its probability under H1 (from
#' `CPT_MP`) or under H2 (from `CPT_POP`). Cells with a zero or infinite
#' LR are dropped and the weights rescaled to sum to 1.
#'
#' @param CPT_POP Table under H2, from [app_cpt_pop()].
#' @param CPT_MP Table under H1, from [app_cpt_mp()].
#' @return A list with data frames `H1` and `H2`, columns `x` (log10 LR)
#'   and `w` (weight).
#' @noRd
app_lr_distributions <- function(CPT_POP, CPT_MP) {
  pop_vec <- as.vector(CPT_POP)
  mp_vec <- as.vector(CPT_MP)
  lr_vec <- mp_vec / pop_vec
  lr_vec[pop_vec == 0] <- NA
  log_lr <- log10(lr_vec)

  df_H1 <- data.frame(x = log_lr, w = mp_vec)
  df_H2 <- data.frame(x = log_lr, w = pop_vec)
  df_H1 <- df_H1[!is.na(df_H1$x) & is.finite(df_H1$x), ]
  df_H2 <- df_H2[!is.na(df_H2$x) & is.finite(df_H2$x), ]

  if (nrow(df_H1) > 0) df_H1$w <- df_H1$w / sum(df_H1$w)
  if (nrow(df_H2) > 0) df_H2$w <- df_H2$w / sum(df_H2$w)

  list(H1 = df_H1, H2 = df_H2)
}

#' Error rates at a log10 LR threshold, as shown in the app
#'
#' An observation counts as positive when its log10 LR is `>= threshold`.
#' The rates are sums of the weights from [app_lr_distributions()].
#'
#' @param distH1,distH2 The `H1` and `H2` parts of [app_lr_distributions()].
#' @param threshold Threshold on the log10 LR scale.
#' @return A list with `TPR`, `FNR`, `FPR`, `TNR` and `MCC` (all `NA` if
#'   either distribution is empty).
#' @noRd
app_calc_metrics <- function(distH1, distH2, threshold) {
  if (nrow(distH1) == 0 || nrow(distH2) == 0) {
    return(list(TPR = NA, FNR = NA, FPR = NA, TNR = NA, MCC = NA))
  }

  x1 <- distH1$x
  w1 <- distH1$w
  x2 <- distH2$x
  w2 <- distH2$w

  TP <- sum(w1[x1 >= threshold])
  FN <- sum(w1[x1 < threshold])
  FP <- sum(w2[x2 >= threshold])
  TN <- sum(w2[x2 < threshold])

  denom <- sqrt(as.numeric(TP+FP) * as.numeric(TP+FN) *
                as.numeric(TN+FP) * as.numeric(TN+FN))
  MCC <- if (denom == 0) 0 else (TP*TN - FP*FN) / denom

  list(TPR = TP, FNR = FN, FPR = FP, TNR = TN, MCC = MCC)
}

#' ROC curve and AUC, as shown in the app
#'
#' Evaluates [app_calc_metrics()] at 100 thresholds from 0.1 below the
#' smallest log10 LR to 0.1 above the largest, and gets the AUC with the
#' trapezoidal rule.
#'
#' @param distH1,distH2 The `H1` and `H2` parts of [app_lr_distributions()].
#' @return A list with `data` (columns `th`, `TPR`, `FPR`) and `AUC`.
#' @noRd
app_roc <- function(distH1, distH2) {
  if (nrow(distH1) == 0 || nrow(distH2) == 0) {
    return(list(data = data.frame(th = numeric(0), TPR = numeric(0), FPR = numeric(0)),
                AUC = NA))
  }

  all_vals <- sort(unique(c(distH1$x, distH2$x)))
  if (length(all_vals) < 2) {
    return(list(data = data.frame(th = 0, TPR = 1, FPR = 1), AUC = 0.5))
  }

  minx <- min(all_vals) - 0.1
  maxx <- max(all_vals) + 0.1
  thresholds <- seq(minx, maxx, length.out = 100)

  TPR_vec <- numeric(length(thresholds))
  FPR_vec <- numeric(length(thresholds))

  for (i in seq_along(thresholds)) {
    m <- app_calc_metrics(distH1, distH2, thresholds[i])
    TPR_vec[i] <- m$TPR
    FPR_vec[i] <- m$FPR
  }

  # Calculate AUC using trapezoidal rule
  ord <- order(FPR_vec)
  FPR_sorted <- FPR_vec[ord]
  TPR_sorted <- TPR_vec[ord]
  AUC_value <- sum(diff(FPR_sorted) * (TPR_sorted[-1] + TPR_sorted[-length(TPR_sorted)]) / 2)
  AUC_value <- abs(AUC_value)

  list(data = data.frame(th = thresholds, TPR = TPR_vec, FPR = FPR_vec),
       AUC = AUC_value)
}

#' The three heatmaps of the app's CPT tab
#'
#' P(D | H2), P(D | H1) and log10 LR side by side. Cells where
#' P(D | H2) is 0 get a log10 LR of 0, and infinite ones get the largest
#' finite value, so the colour scale still works.
#'
#' @param CPT_POP Table under H2, from [app_cpt_pop()].
#' @param CPT_MP Table under H1, from [app_cpt_mp()].
#' @return A patchwork of three ggplots.
#' @noRd
app_cpt_plots <- function(CPT_POP, CPT_MP) {
  dfPOP <- reshape2::melt(CPT_POP)
  dfMP <- reshape2::melt(CPT_MP)
  LR_mat <- CPT_MP / CPT_POP
  LR_mat[CPT_POP == 0] <- NA
  dfLR <- reshape2::melt(log10(LR_mat))

  base_theme <- ggplot2::theme_minimal(base_size = 11) +
    ggplot2::theme(
      panel.grid = ggplot2::element_blank(),
      plot.title = ggplot2::element_text(face = "bold", size = 12),
      plot.subtitle = ggplot2::element_text(size = 9, color = "gray40"),
      axis.text = ggplot2::element_text(size = 9),
      legend.position = "bottom",
      legend.key.width = ggplot2::unit(1.5, "cm")
    )

  p1 <- ggplot2::ggplot(dfPOP, ggplot2::aes(x = Var2, y = Var1, fill = value)) +
    ggplot2::geom_tile(color = "white", linewidth = 0.5) +
    ggplot2::scale_fill_gradient(low = "#f7fbff", high = "#08519c",
                                 limits = c(0, max(dfPOP$value) * 1.1)) +
    ggplot2::geom_text(ggplot2::aes(label = sprintf("%.3f", value)),
                       size = 2.8, color = "black") +
    ggplot2::labs(title = "P(D | H2)", subtitle = "Reference population",
                  x = "Hair Color", y = "", fill = "Probability") +
    base_theme

  p2 <- ggplot2::ggplot(dfMP, ggplot2::aes(x = Var2, y = Var1, fill = value)) +
    ggplot2::geom_tile(color = "white", linewidth = 0.5) +
    ggplot2::scale_fill_gradient(low = "#f7fbff", high = "#08519c",
                                 limits = c(0, max(dfMP$value) * 1.1)) +
    ggplot2::geom_text(ggplot2::aes(label = sprintf("%.3f", value)),
                       size = 2.8, color = "black") +
    ggplot2::labs(title = "P(D | H1)", subtitle = "If person IS the MP",
                  x = "Hair Color", y = "", fill = "Probability") +
    base_theme

  # Handle NA values in LR
  dfLR$value[is.na(dfLR$value)] <- 0
  dfLR$value[is.infinite(dfLR$value)] <- max(dfLR$value[is.finite(dfLR$value)], na.rm = TRUE)

  p3 <- ggplot2::ggplot(dfLR, ggplot2::aes(x = Var2, y = Var1, fill = value)) +
    ggplot2::geom_tile(color = "white", linewidth = 0.5) +
    ggplot2::scale_fill_gradient2(low = "#d73027", mid = "#ffffbf", high = "#1a9850",
                                  midpoint = 0, na.value = "gray80") +
    ggplot2::geom_text(ggplot2::aes(label = sprintf("%.2f", value)),
                       size = 2.8, color = "black") +
    ggplot2::labs(title = expression(log[10](LR)), subtitle = "Evidence weight",
                  x = "Hair Color", y = "", fill = expression(log[10](LR))) +
    base_theme

  (p1 | p2 | p3) + patchwork::plot_layout(ncol = 3)
}

#' Histogram of the LR distributions, as shown in the app
#'
#' @param distH1,distH2 The `H1` and `H2` parts of [app_lr_distributions()].
#' @param binwidth Bin width on the log10 LR scale.
#' @return A ggplot, or a plot saying "Insufficient data" when either
#'   distribution is empty.
#' @noRd
app_dist_plot <- function(distH1, distH2, binwidth = 0.25) {
  if (nrow(distH1) == 0 || nrow(distH2) == 0) {
    return(ggplot2::ggplot() +
             ggplot2::annotate("text", x = 0.5, y = 0.5, label = "Insufficient data") +
             ggplot2::theme_void())
  }

  dH1 <- data.frame(logLR = distH1$x, w = distH1$w, Hypothesis = "H1: Person IS the MP")
  dH2 <- data.frame(logLR = distH2$x, w = distH2$w, Hypothesis = "H2: Person is NOT the MP")
  dAll <- rbind(dH1, dH2)

  ggplot2::ggplot(dAll, ggplot2::aes(x = logLR, weight = w, fill = Hypothesis)) +
    ggplot2::geom_histogram(binwidth = binwidth, position = "identity",
                            alpha = 0.65, color = "white", linewidth = 0.3) +
    ggplot2::scale_fill_manual(values = c("H1: Person IS the MP" = "#2171b5",
                                          "H2: Person is NOT the MP" = "#cb181d")) +
    ggplot2::geom_vline(xintercept = 0, linetype = "dashed", color = "gray30", linewidth = 0.8) +
    ggplot2::labs(title = expression("Distribution of " * log[10](LR)),
                  subtitle = "Vertical line: LR = 1 (uninformative)",
                  x = expression(log[10](LR)), y = "Density") +
    ggplot2::theme_minimal(base_size = 12) +
    ggplot2::theme(
      legend.position = "top",
      legend.title = ggplot2::element_blank(),
      plot.title = ggplot2::element_text(face = "bold"),
      panel.grid.minor = ggplot2::element_blank()
    )
}

#' Summary of one LR distribution, as printed in the app's distribution tab
#'
#' @param dist The `H1` or `H2` part of [app_lr_distributions()].
#' @param note Line printed after the summary.
#' @return Nothing; prints to the console.
#' @noRd
app_print_dist_stats <- function(dist, note) {
  if (nrow(dist) == 0) {
    cat("No data available\n")
    return(invisible())
  }
  x <- dist$x
  w <- dist$w
  cat("Weighted mean log10(LR):", sprintf("%.3f", sum(x * w)), "\n")
  cat("Range: [", sprintf("%.3f", min(x)), ",", sprintf("%.3f", max(x)), "]\n")
  cat("\n", note, "\n", sep = "")
}

#' ROC curve of the app's distribution tab
#'
#' @param roc_obj Output of [app_roc()].
#' @return A ggplot, or a plot saying "Insufficient data" when the ROC
#'   table is empty.
#' @noRd
app_roc_plot <- function(roc_obj) {
  df_roc <- roc_obj$data
  auc_val <- roc_obj$AUC

  if (nrow(df_roc) == 0) {
    return(ggplot2::ggplot() +
             ggplot2::annotate("text", x = 0.5, y = 0.5, label = "Insufficient data") +
             ggplot2::theme_void())
  }

  ggplot2::ggplot(df_roc, ggplot2::aes(x = FPR, y = TPR)) +
    ggplot2::geom_line(color = "#2c5282", linewidth = 1.2) +
    ggplot2::geom_abline(slope = 1, intercept = 0, linetype = "dashed",
                         color = "gray50", linewidth = 0.8) +
    ggplot2::coord_cartesian(xlim = c(0, 1), ylim = c(0, 1)) +
    ggplot2::labs(title = sprintf("ROC Curve (AUC = %.3f)", auc_val),
                  subtitle = "Discrimination between H1 and H2",
                  x = "False Positive Rate (1 - Specificity)",
                  y = "True Positive Rate (Sensitivity)") +
    ggplot2::theme_minimal(base_size = 12) +
    ggplot2::theme(
      plot.title = ggplot2::element_text(face = "bold"),
      panel.grid.minor = ggplot2::element_blank()
    )
}

#' Error rates at a threshold, as printed in the app's decision tab
#'
#' @param m Output of [app_calc_metrics()].
#' @param threshold The log10 LR threshold `m` was computed at.
#' @return Nothing; prints to the console.
#' @noRd
app_print_metrics <- function(m, threshold) {
  cat("At threshold log10(LR) =", threshold, "\n")
  cat("========================================\n\n")
  cat("True Positive Rate:  ", sprintf("%.3f", m$TPR), "\n")
  cat("False Positive Rate: ", sprintf("%.3f", m$FPR), "\n")
  cat("False Negative Rate: ", sprintf("%.3f", m$FNR), "\n")
  cat("True Negative Rate:  ", sprintf("%.3f", m$TNR), "\n")
  cat("\nMCC: ", sprintf("%.3f", m$MCC), "\n")
}

#' ROC curve of the app's decision tab, with the current threshold marked
#'
#' The marked point is the ROC row whose threshold is closest to
#' `threshold`.
#'
#' @param roc_obj Output of [app_roc()].
#' @param threshold The log10 LR threshold chosen in the app.
#' @return A ggplot, or a plot saying "Insufficient data" when the ROC
#'   table is empty.
#' @noRd
app_dec_roc_plot <- function(roc_obj, threshold) {
  df_roc <- roc_obj$data
  auc_val <- roc_obj$AUC

  if (nrow(df_roc) == 0) {
    return(ggplot2::ggplot() +
             ggplot2::annotate("text", x = 0.5, y = 0.5, label = "Insufficient data") +
             ggplot2::theme_void())
  }

  # Find current threshold point
  th_idx <- which.min(abs(df_roc$th - threshold))
  current_point <- df_roc[th_idx, ]

  ggplot2::ggplot(df_roc, ggplot2::aes(x = FPR, y = TPR)) +
    ggplot2::geom_line(color = "#2c5282", linewidth = 1.5) +
    ggplot2::geom_point(data = current_point, ggplot2::aes(x = FPR, y = TPR),
                        color = "#e53e3e", size = 6, shape = 16) +
    ggplot2::geom_point(data = current_point, ggplot2::aes(x = FPR, y = TPR),
                        color = "white", size = 3, shape = 16) +
    ggplot2::geom_abline(slope = 1, intercept = 0, linetype = "dashed",
                         color = "gray50", linewidth = 0.8) +
    ggplot2::coord_cartesian(xlim = c(0, 1), ylim = c(0, 1)) +
    ggplot2::labs(title = sprintf("ROC Curve (AUC = %.3f)", auc_val),
                  subtitle = sprintf("Red point: current threshold (log10(LR) = %.1f)",
                                     threshold),
                  x = "False Positive Rate", y = "True Positive Rate") +
    ggplot2::theme_minimal(base_size = 14) +
    ggplot2::theme(
      plot.title = ggplot2::element_text(face = "bold"),
      panel.grid.minor = ggplot2::element_blank()
    )
}

#' Worked sex LR, as printed in the app's individual evidence tab
#'
#' @inheritParams app_lr_sex
#' @param LR The LR shown next to it, from [app_lr_sex()].
#' @return Nothing; prints to the console.
#' @noRd
app_print_sex_formula <- function(MPs, obsSex, eps, propF, LR) {
  match_status <- if (MPs == obsSex) "match" else "mismatch"
  cat("Sex Evidence (", match_status, ")\n", sep = "")
  cat("----------------------------------------\n")
  if (match_status == "match") {
    cat("P(observed | H1) = 1 - eps =", 1 - eps, "\n")
  } else {
    cat("P(observed | H1) = eps =", eps, "\n")
  }
  obs_freq <- if (obsSex == "F") propF else (1 - propF)
  cat("P(observed | H2) =", round(obs_freq, 3), "\n")
  cat("LR =", round(LR, 4), "\n")
}

#' Worked age LR, as printed in the app's individual evidence tab
#'
#' Uses the interval and P(in range | H2) of [app_lr_age()], so the
#' probabilities shown are the ones the LR was computed from.
#'
#' @inheritParams app_lr_age
#' @param LR The LR shown next to it, from [app_lr_age()].
#' @return Nothing; prints to the console.
#' @noRd
app_print_age_formula <- function(MPa, MPr, obsAge, epa, LR) {
  # same interval and P(in range | H2) as app_lr_age()
  MPmin <- max(1, MPa - MPr)
  MPmax <- min(80, MPa + MPr)
  range_prob <- (MPmax - MPmin) / 80
  range_prob <- max(0.001, min(0.999, range_prob))
  in_range <- obsAge >= MPmin && obsAge <= MPmax
  cat("Age Evidence (", if (in_range) "in range" else "out of range", ")\n", sep = "")
  cat("----------------------------------------\n")
  cat("MP age:", MPa, "+/-", MPr, "years\n")
  cat("Observed:", obsAge, "years\n")
  if (in_range) {
    cat("P(in range | H1) = 1 - eps =", 1 - epa, "\n")
    cat("P(in range | H2) =", round(range_prob, 4), "\n")
  } else {
    cat("P(out of range | H1) = eps =", epa, "\n")
    cat("P(out of range | H2) =", round(1 - range_prob, 4), "\n")
  }
  cat("LR =", round(LR, 4), "\n")
}

#' Worked hair colour LR, as printed in the app's individual evidence tab
#'
#' @param MPc,obsC Missing person's and observed hair colour, as the
#'   character indices `"1"` to `"5"` the app's inputs give.
#' @param propC Population frequency of each colour.
#' @param labels Display name of each colour, named `"1"` to `"5"`.
#' @param LR The LR shown next to it, from [app_lr_hair()].
#' @return Nothing; prints to the console.
#' @noRd
app_print_hair_formula <- function(MPc, obsC, propC, labels, LR) {
  match_status <- if (MPc == obsC) "match" else "mismatch"
  cat("Hair Color Evidence (", match_status, ")\n", sep = "")
  cat("----------------------------------------\n")
  cat("MP:", labels[MPc], "\n")
  cat("Observed:", labels[obsC], "\n")
  cat("Population frequency:", propC[as.numeric(obsC)], "\n")
  cat("LR =", round(LR, 4), "\n")
}

#' Product of the selected LRs, as printed in the app's combine tab
#'
#' @param vals The LRs of the evidence types that are switched on.
#' @return Nothing; prints to the console.
#' @noRd
app_print_comb_formula <- function(vals) {
  if (length(vals) == 0) {
    cat("No evidence selected\n")
    return(invisible())
  }

  cat(paste(sprintf("%.2f", vals), collapse = " x "), "\n")
  cat("=", sprintf("%.2f", prod(vals)), "\n")
}

#' ROC curve saved by the decision tab's download button
#'
#' A plainer version of [app_dec_roc_plot()], without the threshold point.
#'
#' @param roc_obj Output of [app_roc()].
#' @return A ggplot.
#' @noRd
app_dec_download_plot <- function(roc_obj) {
  df_roc <- roc_obj$data
  ggplot2::ggplot(df_roc, ggplot2::aes(x = FPR, y = TPR)) +
    ggplot2::geom_line(color = "#2C5282", linewidth = 1) +
    ggplot2::geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "grey") +
    ggplot2::labs(title = "ROC Curve", x = "False Positive Rate", y = "True Positive Rate") +
    ggplot2::theme_minimal()
}
