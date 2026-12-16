# Server-side cost of building and drawing each plot (R only, no browser).
# usage: Rscript profile_outputs.R <app_dir> [reps]
args <- commandArgs(TRUE); appdir <- normalizePath(args[1]); reps <- as.integer(if (length(args) > 1) args[2] else 5)
setwd(appdir)
t_load <- system.time(suppressMessages({
  for (p in c("shiny","bslib","DT","dplyr","readr","stringr","ggplot2","plotly","circlize","shinycssloaders","scales")) library(p, character.only = TRUE)
}))[["elapsed"]]
t_src <- system.time(suppressWarnings(suppressMessages(
  for (f in c("10_tokens","20_data","30_helpers","40_registry","45_views","50_theme","60_links","70_css","80_ui","90_server"))
    source(file.path("modules", paste0(f, ".R")), local = FALSE))))[["elapsed"]]
cat(sprintf("packages %.2fs  modules+data %.2fs\n", t_load, t_src))
draw <- function(expr_fun, w = 1100, h = 420, res = 192) {
  f <- tempfile(fileext = ".png"); grDevices::png(f, width = w * 2, height = h * 2, res = res)
  on.exit({ grDevices::dev.off(); unlink(f) }); x <- expr_fun(); if (inherits(x, "ggplot")) print(x); invisible() }
res <- list(); add <- function(id, t) res[[length(res) + 1]] <<- data.frame(id = id, sec = t)
shiny::testServer(server, {
  for (r in seq_len(reps)) {
    add("p_landscape: build", system.time(p <- { session$flushReact(); fig_p_landscape() })[[3]])
    add("p_landscape: draw png", system.time(draw(function() fig_p_landscape()))[[3]])
    add("p_ctxtier: draw png", system.time(draw(function() fig_p_ctxtier(), 520, 380))[[3]])
    add("home_river: build+json", system.time(plotly::plotly_build(home_river(FALSE)) |> htmlwidgets:::toJSON())[[3]])
    for (k in 1:3) add(sprintf("trans_circos: %s", trans_loci_choices[[k]]),
        system.time(draw(function() trans_chord(trans_loci_choices[[k]]), 700, 700))[[3]])
  }
})
d <- do.call(rbind, res)
print(aggregate(sec ~ id, d, median), row.names = FALSE)
