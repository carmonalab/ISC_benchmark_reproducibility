#!/usr/bin/env Rscript

# Usage: Rscript --vanilla scripts/run_group_size.R [group_size]
# Without an argument, the group size is taken from SLURM_ARRAY_TASK_ID (1-based
# index into analysis.group_sizes).
source("scripts/_setup.R")

cfg <- load_saturation_config("config/saturation_parameters.yaml")

args <- commandArgs(trailingOnly = TRUE)
if (length(args) >= 1) {
  group_size <- as.integer(args[[1]])
} else {
  idx <- as.integer(Sys.getenv("SLURM_ARRAY_TASK_ID", unset = NA))
  if (is.na(idx) || idx < 1 || idx > length(cfg$analysis$group_sizes)) {
    stop("Provide a group size or run within a SLURM array (index 1..",
         length(cfg$analysis$group_sizes), ")")
  }
  group_size <- as.integer(cfg$analysis$group_sizes[[idx]])
}
if (is.na(group_size) || group_size < 1) {
  stop("group_size must be a positive integer")
}

saturation_input <- load_saturation_input(cfg)

res <- run_saturation_group_size(group_size, saturation_input, cfg)
cat(sprintf("Completed group size %d. Cached rows: %d\n", group_size, nrow(res)))
