# Build app/prepared/bundle.rds from the release files (run from the repository
# root after any change to app/data*, app/modules or the R version):
#   Rscript scripts/build_app_bundle.R
setwd("app")
suppressMessages({
  for (p in c("shiny", "bslib", "DT", "dplyr", "readr", "stringr", "ggplot2", "plotly", "circlize",
              "shinycssloaders", "scales", "ragg", "ggrepel")) library(p, character.only = TRUE)
})
source("bundle.R", local = FALSE)
before <- ls(globalenv(), all.names = TRUE)
adx_load_modules(use_bundle = FALSE)
obj <- adx_bundle_objects(before)
dir.create("prepared", showWarnings = FALSE)
saveRDS(list(key = adx_bundle_key(), obj = obj, built = format(Sys.time(), tz = "UTC", usetz = TRUE)),
        ADX_BUNDLE, compress = "xz")
cat(sprintf("wrote %s: %d objects, %.1f MB\n", ADX_BUNDLE, length(obj), file.size(ADX_BUNDLE) / 2^20))
