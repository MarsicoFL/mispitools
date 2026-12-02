# Records the distribution and decision tabs of the Shiny app, including
# the plots, over a grid of CPT inputs, so a refactor of R/app_unified.R
# can be checked against the version before it. app_snapshot_cpt.R
# covers the CPT tables and the text outputs; this one adds the LR
# distributions, the ROC curve numbers and the rendered plots.
#
# Copy this file out of the repo first (it may not exist on main), then
# run it from the repo root on each side:
#
#   Rscript /tmp/app_snapshot_plots.R before.rds   # on main
#   Rscript /tmp/app_snapshot_plots.R after.rds    # on the branch
#   Rscript -e 'all.equal(readRDS("before.rds"), readRDS("after.rds"))'
#
# Plots are kept as the PNG that renderPlot sends to the browser, so
# both sides have to be run on the same machine.
#
# Uses shiny::testServer, so no browser is needed.

out_file <- commandArgs(TRUE)[1]
if (is.na(out_file)) out_file <- "app_snapshot_plots.rds"

suppressMessages(devtools::load_all(".", quiet = TRUE))
app <- mispitools_app()
snap <- list()

png_of <- function(x) x$src

# the ROC helper is build_roc inside mispitools_app() before the refactor
# and app_roc after it
app_env <- environment(app$serverFuncSource())
roc_fn <- get0("build_roc", envir = app_env, inherits = FALSE)
if (is.null(roc_fn)) roc_fn <- app_roc

shiny::testServer(app, {
  # eps / epa / epc of 0 give cells with P(D | H1) = 0, which are
  # dropped from the distributions
  for (mps in c("F", "M")) for (mpa in c(3, 40, 78)) for (mpr in c(1, 6, 20))
    for (mpc in c("1", "4")) for (eps in c(0, 0.05)) for (epa in c(0, 0.2))
      for (epc in c(0, 0.3)) {
        session$setInputs(cpt_MPs = mps, cpt_MPa = mpa, cpt_MPr = mpr,
                          cpt_MPc = mpc, cpt_eps = eps, cpt_epa = epa,
                          cpt_epc = epc, cpt_propF = 0.51, dec_threshold = 1)
        d <- lr_dists()
        key <- paste("cpt", mps, mpa, mpr, mpc, eps, epa, epc)
        snap[[key]] <<- list(dists = d,
                             roc = roc_fn(d$H1, d$H2),
                             metrics = output$dec_metrics,
                             cpt_plots = png_of(output$cpt_plots),
                             dist_plot = png_of(output$dist_plot),
                             dist_roc = png_of(output$dist_roc),
                             dec_roc = png_of(output$dec_roc_plot))
      }

  # decision tab thresholds on the default case
  session$setInputs(cpt_MPs = "F", cpt_MPa = 40, cpt_MPr = 6, cpt_MPc = "2",
                    cpt_eps = 0.05, cpt_epa = 0.05, cpt_epc = 0.05,
                    cpt_propF = 0.51)
  for (thr in c(-2, -0.5, 0, 0.5, 1, 2, 3)) {
    session$setInputs(dec_threshold = thr)
    snap[[paste("dec", thr)]] <<- list(metrics = output$dec_metrics,
                                       dec_roc = png_of(output$dec_roc_plot))
  }
})

saveRDS(snap, out_file)
cat(length(snap), "input combinations recorded in", out_file, "\n")
