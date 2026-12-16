# =============================================================================
# Prepared-data bundle: load the release objects the modules build, instead of
# rebuilding them from the raw files on every app start (~5 s -> well under 1 s).
#
# prepared/bundle.rds holds every data object the modules create, plus a key:
# the md5 of every module file and data file, and the R version. If any of
# those change, the key no longer matches, the bundle is ignored and the app
# builds everything from the raw files exactly as before. Rebuild with
#   Rscript scripts/build_app_bundle.R      (from the repository root)
# =============================================================================

ADX_MODULES <- file.path("modules", paste0(c("10_tokens", "20_data", "30_helpers", "40_registry",
  "45_views", "50_theme", "60_links", "70_css", "80_ui", "90_server"), ".R"))
ADX_BUNDLE <- file.path("prepared", "bundle.rds")
# never taken from the bundle: UI objects carry package file paths and random
# ids, and the plot font depends on the machine the app runs on
ADX_NO_CACHE <- c("ui", "app_theme", "explore_sidebar", "PLOT_FONT", ".Random.seed")

adx_bundle_key <- function() {
  f <- c(ADX_MODULES, "data.csv", "transmap_pairs.csv", "gene_positions.csv", "data_dictionary.csv",
         sort(list.files("data_aux", full.names = TRUE)))
  f <- f[file.exists(f)]
  paste(c(unname(tools::md5sum(f)), R.version.string), collapse = "|")
}

# Source the modules into the global environment. With a valid bundle, a
# top-level `name <- value` whose name is in the bundle takes the stored value
# instead of being recomputed; everything else (functions, options, font
# registration, replacement assignments) runs as written.
adx_load_modules <- function(use_bundle = TRUE) {
  b <- if (use_bundle && file.exists(ADX_BUNDLE)) tryCatch(readRDS(ADX_BUNDLE), error = function(e) NULL) else NULL
  ok <- !is.null(b) && identical(b$key, adx_bundle_key())
  for (f in ADX_MODULES) {
    if (!ok) { source(f, local = FALSE); next }
    for (e in parse(f, keep.source = FALSE)) {
      nm <- if (is.call(e) && (identical(e[[1]], as.name("<-")) || identical(e[[1]], as.name("="))) &&
                is.name(e[[2]])) as.character(e[[2]]) else ""
      if (nzchar(nm) && nm %in% names(b$obj)) assign(nm, b$obj[[nm]], envir = globalenv())
      else eval(e, globalenv())
    }
  }
  invisible(ok)
}

# Objects to store: every non-function global the modules create.
adx_bundle_objects <- function(before) {
  nm <- setdiff(ls(globalenv(), all.names = TRUE), c(before, ADX_NO_CACHE))
  obj <- mget(nm, envir = globalenv())
  keep <- !vapply(obj, function(x) is.function(x) ||
    inherits(x, c("shiny.tag", "shiny.tag.list", "html_dependency", "bs_theme")), TRUE)
  obj[keep]
}
