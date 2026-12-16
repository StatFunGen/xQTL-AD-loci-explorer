# Profile the R server for a warm session.
# usage: Rscript rprof_session.R <app_dir> <port> <out.Rprof> <start_after_sec>
# Drive one browser session before <start_after_sec> (warm-up), one after.
a <- commandArgs(TRUE); setwd(a[1])
later::later(function() Rprof(a[3], interval = 0.002), as.numeric(a[4]))
shiny::runApp(".", port = as.integer(a[2]), launch.browser = FALSE)
