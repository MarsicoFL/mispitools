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
