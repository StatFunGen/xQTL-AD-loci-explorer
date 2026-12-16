# Runs every downloadHandler it can and checks that no table export carries an
# AD GWAS p-value, z-score or -log10 p column. Figure exports are listed so a
# person can check what they draw.
# usage: Rscript test_export_policy.R <app_dir>
a <- commandArgs(TRUE); setwd(a[1])
suppressMessages(for (p in c("shiny","bslib","DT","dplyr","readr","stringr","ggplot2","plotly","circlize","shinycssloaders","scales")) library(p, character.only = TRUE))
suppressWarnings(suppressMessages(source("app.R", local = FALSE)))
src <- paste(readLines("modules/90_server.R"), collapse = "\n")
ids <- unique(regmatches(src, gregexpr("output\\$(dl[a-zA-Z0-9_]*)", src))[[1]]); ids <- sub("output\\$", "", ids)
BAD <- "^(min_pval|max_zscore|log10pval|-log10p|gwas_p|gwas_z|min_p|lead_p|p|z|pval|zscore)$|(^|[_ .])(gwas|ad)[_ .-]?(p|pval|p-value|z|zscore)$"
res <- list()
shiny::testServer(server, {
  session$setInputs(tn_loc = trans_loci_choices[[1]], river_near = TRUE)
  for (id in ids) {
    f <- tryCatch(output[[id]], error = function(e) NULL)
    if (is.null(f) || !is.character(f) || !file.exists(f)) { res[[id]] <<- data.frame(id = id, kind = "not run here", cols = NA, flagged = NA); next }
    ext <- tolower(tools::file_ext(f))
    if (ext %in% c("csv", "txt")) {
      l <- readLines(f, warn = FALSE); l <- l[!startsWith(l, "#")]
      cols <- if (length(l)) names(utils::read.csv(text = l[1], check.names = FALSE)) else character(0)
      hit <- cols[grepl(BAD, cols, ignore.case = TRUE)]
      res[[id]] <<- data.frame(id = id, kind = "table", cols = length(cols), flagged = paste(hit, collapse = " "))
    } else res[[id]] <<- data.frame(id = id, kind = paste("file", ext), cols = NA, flagged = "check by eye")
  }
})
d <- do.call(rbind, res); print(d, row.names = FALSE)
bad <- d$kind == "table" & nzchar(d$flagged)
if (any(bad)) { cat("FAIL: GWAS statistic column in", sum(bad), "table export(s)\n"); quit(status = 1) }
cat("PASS: no GWAS p/z column in any table export that ran\n")
