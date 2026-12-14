# load.R - check dependencies and source every amrplots module into the global environment.
# Usage (from any working directory):
#   options(amrplots.dir = "/path/to/assets/amrplots/R")   # optional when source()d by path
#   source("/path/to/assets/amrplots/R/load.R")
suppressPackageStartupMessages({
  for (p in c("dplyr", "tidyr", "ggplot2", "readr", "stringr", "purrr", "tibble", "scales", "countrycode",
              "patchwork", "sf", "rnaturalearth", "rnaturalearthdata", "ggnewscale", "ggh4x", "ggrepel",
              "PNWColors")) {
    if (!requireNamespace(p, quietly = TRUE)) stop("missing R package: ", p)
  }
  library(dplyr); library(ggplot2)
})
`%||%` <- function(a, b) if (is.null(a)) b else a
AMRPLOTS_FILES <- c("style.R", "stats.R", "metadata.R", "io.R", "markers.R", "amr.R", "concordance.R", "qc.R",
                    "mge.R", "mge_population.R", "mge_clusters.R", "maps.R", "compare.R", "performance.R", "calls.R", "lineage.R",
                    "recombination.R", "composition.R", "origins.R", "tree.R", "dynamics.R", "report.R")
local({
  # module dir: option("amrplots.dir") > directory of the file being source()d > ./assets/amrplots/R
  of <- tryCatch(sys.frame(1)$ofile, error = function(e) NULL)
  here <- getOption("amrplots.dir", if (!is.null(of)) dirname(of) else "assets/amrplots/R")
  for (f in AMRPLOTS_FILES) sys.source(file.path(here, f), envir = globalenv())
})
