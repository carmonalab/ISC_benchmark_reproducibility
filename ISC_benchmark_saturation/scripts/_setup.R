# Shared setup for saturation scripts: must be sourced from ISC_benchmark_saturation/
# before any package is loaded (scripts run with --vanilla, so .Rprofile/renv is skipped).

local({
  project_root <- normalizePath("..")
  r_mm <- paste0(R.version$major, ".", sub("\\..*$", "", R.version$minor))
  lib_dirs <- Sys.glob(file.path(
    project_root, "renv", "library", "*", paste0("R-", r_mm), R.version$platform
  ))
  lib_dirs <- c(
    lib_dirs,
    file.path(project_root, "renv", "library", paste0("R-", r_mm), R.version$platform)
  )
  lib_dirs <- lib_dirs[dir.exists(lib_dirs)]
  if (length(lib_dirs) > 0) {
    .libPaths(unique(c(lib_dirs, .libPaths())))
  }
})

source("../R/shared_helpers.R")
source(proj_path("ISC_benchmark/R/assays_utils.R"))
source(proj_path("ISC_benchmark/R/Metrics_benchmarking.R"))
source(proj_path("ISC_benchmark_saturation/R/00_utils.R"))
source(proj_path("ISC_benchmark_saturation/R/saturation_helpers.R"))
