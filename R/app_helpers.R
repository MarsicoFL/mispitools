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
