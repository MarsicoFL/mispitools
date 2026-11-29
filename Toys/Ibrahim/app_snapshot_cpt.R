# Records what the CPT, distribution and decision tabs of the Shiny app
# compute over a grid of inputs, so a refactor of R/app_unified.R can be
# checked against the version before it. Same idea as app_snapshot.R,
# which covers the individual and combine tabs.
#
# Copy this file out of the repo first (it may not exist on main), then
# run it from the repo root on each side:
#
#   Rscript /tmp/app_snapshot_cpt.R before.rds   # on main
#   Rscript /tmp/app_snapshot_cpt.R after.rds    # on the branch
#   Rscript -e 'all.equal(readRDS("before.rds"), readRDS("after.rds"))'
#
# Uses shiny::testServer, so no browser is needed.

out_file <- commandArgs(TRUE)[1]
if (is.na(out_file)) out_file <- "app_snapshot_cpt.rds"

suppressMessages(devtools::load_all(".", quiet = TRUE))
app <- mispitools_app()
snap <- list()

shiny::testServer(app, {
  # MPa / MPr include ranges that hit the 1 and 80 limits
  for (mps in c("F", "M")) for (mpa in c(3, 40, 78)) for (mpr in c(1, 6, 20))
    for (mpc in c("1", "4")) for (eps in c(0, 0.05)) for (epa in c(0.05, 0.2))
      for (epc in c(0, 0.05, 0.3)) for (pf in c(0.3, 0.51)) {
        session$setInputs(cpt_MPs = mps, cpt_MPa = mpa, cpt_MPr = mpr,
                          cpt_MPc = mpc, cpt_eps = eps, cpt_epa = epa,
                          cpt_epc = epc, cpt_propF = pf, dec_threshold = 1)
        key <- paste("cpt", mps, mpa, mpr, mpc, eps, epa, epc, pf)
        snap[[key]] <<- list(pop = cpt_pop(), mp = cpt_mp(),
                             stats_h1 = output$dist_stats_h1,
                             stats_h2 = output$dist_stats_h2,
                             metrics = output$dec_metrics)
      }

  # decision tab thresholds on the default case
  session$setInputs(cpt_MPs = "F", cpt_MPa = 40, cpt_MPr = 6, cpt_MPc = "2",
                    cpt_eps = 0.05, cpt_epa = 0.05, cpt_epc = 0.05,
                    cpt_propF = 0.51)
  for (thr in c(-2, -0.5, 0, 0.5, 1, 2, 3)) {
    session$setInputs(dec_threshold = thr)
    snap[[paste("dec", thr)]] <<- output$dec_metrics
  }
})

saveRDS(snap, out_file)
cat(length(snap), "input combinations recorded in", out_file, "\n")
