# Exact comparison of two dumps from dump_app_state.R. Exits non-zero on any difference.
# usage: Rscript test_equivalence.R <baseline.rds> <optimized.rds>
a <- commandArgs(TRUE); b <- readRDS(a[1]); o <- readRDS(a[2]); bad <- 0
chk <- function(kind, x, y) {
  for (n in union(names(x), names(y))) {
    if (!n %in% names(y)) { cat("MISSING in optimized:", kind, n, "\n"); bad <<- bad + 1; next }
    if (!n %in% names(x)) { cat("NEW in optimized (ok if helper):", kind, n, "\n"); next }
    if (kind == "data" && n %in% c("app_theme", "explore_sidebar")) next  # UI objects: random ids, cache timestamps
    xx <- x[[n]]; yy <- y[[n]]
    if (is.character(xx) && is.character(yy)) {  # CSV provenance header carries the download time
      xx <- xx[!startsWith(xx, "# Generated:")]; yy <- yy[!startsWith(yy, "# Generated:")] }
    if (kind == "outputs" && n == "home_river") {   # widget ids are random per render
      xx <- jsonlite::fromJSON(xx)$x; yy <- jsonlite::fromJSON(yy)$x; xx$cur_data <- yy$cur_data <- NULL
      xx$visdat <- yy$visdat <- NULL; xx$attrs <- yy$attrs <- NULL }
    if (!identical(xx, yy)) { cat("DIFFERENT:", kind, n, "\n"); bad <<- bad + 1 }
  }
  cat(sprintf("%-8s compared %d\n", kind, length(intersect(names(x), names(y)))))
}
chk("data", b$data, o$data); chk("outputs", b$outputs, o$outputs); chk("circos", b$circos, o$circos)
if (bad) { cat("FAIL:", bad, "difference(s)\n"); quit(status = 1) } else cat("PASS: identical\n")
