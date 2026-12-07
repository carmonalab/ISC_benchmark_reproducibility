#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(yaml)
})

# Resolve a config path: absolute as-is, otherwise relative to the project root
resolve_project_path <- function(path_value) {
  if (startsWith(path_value, "/")) {
    return(normalizePath(path_value, winslash = "/", mustWork = FALSE))
  }
  normalizePath(proj_path(path_value), winslash = "/", mustWork = FALSE)
}

load_saturation_config <- function(config_path = "config/saturation_parameters.yaml") {
  cfg <- yaml::read_yaml(config_path)

  for (nm in c("isc_results_dir", "output_dir", "cache_dir")) {
    cfg$paths[[nm]] <- resolve_project_path(cfg$paths[[nm]])
  }

  dir.create(cfg$paths$output_dir, recursive = TRUE, showWarnings = FALSE)

  cfg
}
