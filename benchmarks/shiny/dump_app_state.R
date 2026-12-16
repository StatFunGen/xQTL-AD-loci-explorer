# Dump every data object the app builds, plus the HTML/CSV of release-fixed
# outputs and downloads, so two versions of the app can be compared exactly.
# usage: Rscript dump_app_state.R <app_dir> <out.rds>
a <- commandArgs(TRUE); setwd(a[1])
suppressMessages(for (p in c("shiny","bslib","DT","dplyr","readr","stringr","ggplot2","plotly","circlize","shinycssloaders","scales")) library(p, character.only = TRUE))
suppressWarnings(suppressMessages(source("app.R", local = FALSE, echo = FALSE)))  # shinyApp() return value is ignored
g <- mget(ls(globalenv(), all.names = TRUE), envir = globalenv())
data_objs <- g[!vapply(g, is.function, TRUE) & !names(g) %in% c("a", "RELEASE_FP", ".server_body", ".jit", "ui")]
data_objs <- data_objs[!vapply(data_objs, function(x) inherits(x, c("shiny.tag", "shiny.tag.list", "html_dependency")), TRUE)]
outs <- list()
html <- function(x) if (is.null(x)) NULL else if (is.list(x) && !is.null(x$html)) as.character(x$html) else x
shiny::testServer(server, {
  session$setInputs(river_near = TRUE)
  for (id in c("land_kbd", "river_kbd", "sum_trans", "sum_tier", "sum_mod", "land_tip", "t6_n", "view_strip"))
    outs[[id]] <<- tryCatch(html(output[[id]]), error = function(e) paste("ERROR:", conditionMessage(e)))
  outs$home_river <<- tryCatch(output$home_river, error = function(e) paste("ERROR:", conditionMessage(e)))
  for (dl in c("dl_sum_trans_csv", "dl_figA_csv", "dl_figB_csv")) {
    f <- tryCatch(output[[dl]], error = function(e) NA)
    outs[[dl]] <<- if (is.character(f) && file.exists(f)) readLines(f, warn = FALSE) else paste("NA", dl)
  }
  for (loc in trans_loci_choices) {
    session$setInputs(tn_loc = loc)
    for (id in c("tn_figure", "p_transnet_ui")) outs[[paste(id, loc)]] <<- tryCatch(html(output[[id]]), error = function(e) paste("ERROR:", conditionMessage(e)))
    f <- tryCatch(output$dl_trans_csv, error = function(e) NA)
    outs[[paste("dl_trans_csv", loc)]] <<- if (is.character(f) && file.exists(f)) readLines(f, warn = FALSE) else NA
  }
})
# circos drawings for every trans locus, as raw PNG bytes
png_of <- function(loc) { f <- tempfile(fileext = ".png"); grDevices::png(f, 700, 700, res = 96)
  trans_chord(loc); grDevices::dev.off(); r <- readBin(f, "raw", file.size(f)); unlink(f); r }
circos <- lapply(stats::setNames(trans_loci_choices, trans_loci_choices), png_of)
saveRDS(list(data = data_objs, outputs = outs, circos = circos), a[2])
cat("objects:", length(data_objs), " outputs:", length(outs), " circos:", length(circos), "\n")
