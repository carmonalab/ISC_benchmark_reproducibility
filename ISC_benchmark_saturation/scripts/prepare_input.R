#!/usr/bin/env Rscript

# Score ISC_benchmark outputs once and cache the saturation input.
source("scripts/_setup.R")

cfg <- load_saturation_config("config/saturation_parameters.yaml")
cfg$analysis$rebuild_input <- TRUE
input <- load_saturation_input(cfg)

cat(sprintf(
  "Saturation input: %d rows, %d dataset-ident pairs, %d methods, %d assays\n -> %s\n",
  nrow(input),
  nrow(unique(input[, c("dataset", "ident")])),
  length(unique(input$method_type)),
  length(unique(input$assay)),
  saturation_input_file(cfg)
))
