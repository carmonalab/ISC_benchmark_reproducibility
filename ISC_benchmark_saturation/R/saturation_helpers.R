#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(purrr)
  library(stringr)
  library(data.table)
  library(BiocParallel)
})

required_cols <- c(
  "dissimilarity_method",
  "consistency_metric",
  "method_type",
  "assay",
  "dataset",
  "ident",
  "score"
)

compute_ranking <- function(selected_dss, alldf, weight_vector) {
  alldf %>%
    mutate(dss = paste(dataset, ident, sep = "_")) %>%
    filter(dss %in% selected_dss) %>%
    group_by(method_type, assay) %>%
    summarise(score = mean(score, na.rm = TRUE), .groups = "drop") %>%
    group_by(method_type) %>%
    summarise(score = weighted.mean(score, w = unname(weight_vector[assay]), na.rm = TRUE), .groups = "drop") %>%
    mutate(score = round(score, 3)) %>%
    arrange(desc(score)) %>%
    pull(method_type)
}

# ----------------------------------------------------------------------------
# Input: score ISC_benchmark *_metrics.rds files (mirrors 3_Figure.Rmd)
# ----------------------------------------------------------------------------

minmax_scale <- function(x) {
  x <- as.numeric(x)
  if (all(is.na(x))) return(x)
  rng <- range(x, na.rm = TRUE)
  if (diff(rng) == 0) return(rep(0.5, length(x)))
  (x - rng[1]) / diff(rng)
}

standardize_methods <- function(df) {
  df %>%
    mutate(
      consistency_metric = gsub("Orbital_medoid", "Nearest_medoid", consistency_metric),
      consistency_metric = gsub("ward_PropMatch", "Clustering_agreement", consistency_metric),
      dissimilarity_method = ifelse(
        is.na(dissimilarity_method) | dissimilarity_method == "external",
        "none",
        dissimilarity_method
      ),
      method_type = paste(consistency_metric, dissimilarity_method, sep = " | ")
    )
}

list_metrics_files <- function(cfg) {
  results_dir <- cfg$paths$isc_results_dir
  if (!dir.exists(results_dir)) {
    stop("ISC_benchmark results directory does not exist: ", results_dir)
  }
  files <- list.files(results_dir, pattern = "metrics[.]rds$", recursive = TRUE, full.names = TRUE)
  if (length(files) == 0) {
    stop("No *_metrics.rds files found under: ", results_dir)
  }
  files
}

# Task directories are named <task>_<ident>, e.g. results_dev/<dataset>/Nct_annotation/
task_dir_name <- function(f) basename(dirname(f))

# Per-dataset perturbation tasks (missclassify, SplitCelltype, Nct, ...)
score_dataset_task_file <- function(fi, cfg) {
  df0 <- readRDS(fi)
  if (is.null(df0) || nrow(df0) == 0 || length(unique(df0$rate)) < 2) {
    return(NULL)
  }

  task_dir <- task_dir_name(fi)
  dataset <- sub("_\\d+_\\d+$", "", basename(dirname(dirname(fi))))

  df0$celltype <- scTypeEval:::purge_label(df0$celltype)
  df0$perturbed_ctype <- scTypeEval:::purge_label(df0$perturbed_ctype)

  assay_type <- dplyr::case_when(
    grepl("MissclassifySamples", task_dir) ~ "Sample-degradation",
    grepl("NSamples", task_dir, ignore.case = TRUE) ~ "Number-samples",
    grepl("NCell", task_dir, ignore.case = TRUE) ~ "Number-cells",
    grepl("Nct", task_dir, ignore.case = TRUE) ~ "Complexity",
    grepl("complexi", task_dir, ignore.case = TRUE) ~ "Granularity",
    grepl("SplitCelltype", task_dir, ignore.case = TRUE) ~ "Overpartitioning",
    TRUE ~ "Unknown"
  )
  if (assay_type == "Unknown") {
    return(NULL)
  }

  if (assay_type %in% c("Number-cells", "Overpartitioning") && isTRUE(cfg$scoring$only_cell)) {
    cell_type <- unique(df0$perturbed_ctype[!is.na(df0$perturbed_ctype)])
    df0 <- df0 %>% filter(celltype %in% cell_type)
  }
  if (nrow(df0) < 1) {
    return(NULL)
  }

  ident <- unique(df0$original_ident)[1]

  if (grepl("sample", assay_type, ignore.case = TRUE)) {
    max_nsamples <- max(unique(as.numeric(df0$rate))) + 1
    df0$rate[df0$rate == 1] <- max_nsamples
    unique_rates <- sort(unique(as.numeric(df0$rate)), decreasing = TRUE)
    target_values <- c(1, 0.9, 0.7, 0.5)[seq_along(unique_rates)]
    df0$rate <- target_values[match(df0$rate, unique_rates)]
  } else if (!assay_type %in% c("Number-cells", "Overpartitioning")) {
    df0$rate <- if (assay_type == "Complexity") {
      stringr::str_count(as.character(df0$rate), "-") + 1
    } else {
      as.numeric(df0$rate)
    }
    df0$rate <- minmax_scale(df0$rate)
  }

  summ_type <- dplyr::case_when(
    assay_type == "Sample-degradation" ~ "Monotonic",
    assay_type == "Overpartitioning" ~ "drop",
    TRUE ~ "Constant"
  )
  group <- if (assay_type == "Granularity") "ident" else cfg$scoring$group

  df1 <- wr_assay_plot(df0, type = summ_type, return_df = TRUE, group = group, verbose = FALSE)
  if (!"celltype" %in% names(df1)) {
    df1$celltype <- NA_character_
  }
  df1$assay <- ifelse(assay_type == "Sample-degradation", "Signal-degradation", assay_type)
  df1$dataset <- dataset
  df1$ident <- ident
  df1
}

# Cross-dataset tasks (batch_effects, biological_perturbations): single vs merged
score_cross_dataset_files <- function(files, cfg) {
  mult <- BiocParallel::bplapply(
    files,
    BPPARAM = BiocParallel::MulticoreParam(workers = cfg$scoring$n_workers, progressbar = FALSE),
    function(fi) {
      df <- readRDS(fi)
      if (is.null(df) || nrow(df) == 0) {
        return(NULL)
      }
      df$dataset <- unique(df$dataset[!is.na(df$dataset)])[1]
      df
    }
  )
  mult <- data.table::rbindlist(mult[!vapply(mult, is.null, logical(1))], use.names = TRUE, fill = TRUE)
  if (nrow(mult) == 0) {
    return(NULL)
  }

  mult %>%
    mutate(celltype = scTypeEval:::purge_label(celltype)) %>%
    group_by(task, dissimilarity_method, consistency_metric, celltype, dataset, pair_id, ident) %>%
    summarise(
      multi_measure = if (any(source == "merged")) measure[source == "merged"][1] else NA_real_,
      single_mean = if (any(source == "single")) mean(measure[source == "single"], na.rm = TRUE) else NA_real_,
      .groups = "drop"
    ) %>%
    filter(!is.na(multi_measure), !is.na(single_mean)) %>%
    mutate(
      score_celltype = 1 - pmax(single_mean - multi_measure, 0),
      assay = task
    )
}

build_saturation_input <- function(cfg) {
  files <- list_metrics_files(cfg)
  rel <- substring(files, nchar(cfg$paths$isc_results_dir) + 1)
  is_cross <- grepl("batch_effect|biological_perturbation", rel)
  # The original signal-degradation task (missclassify) is superseded by MissclassifySamples
  is_original_degradation <- grepl("missclassif", rel)

  dataset_files <- files[!is_cross & !is_original_degradation]
  cross_files <- files[is_cross]

  message(sprintf("Scoring %d per-dataset and %d cross-dataset metrics files",
                  length(dataset_files), length(cross_files)))

  scored <- BiocParallel::bplapply(
    dataset_files,
    BPPARAM = BiocParallel::MulticoreParam(workers = cfg$scoring$n_workers, progressbar = FALSE),
    score_dataset_task_file,
    cfg = cfg
  )
  scored <- scored[!vapply(scored, is.null, logical(1))]
  tasks_data <- data.table::rbindlist(scored, use.names = TRUE, fill = TRUE)
  cross_data <- score_cross_dataset_files(cross_files, cfg)

  all_tasks <- data.table::rbindlist(list(tasks_data, cross_data), use.names = TRUE, fill = TRUE)
  if (nrow(all_tasks) == 0) {
    stop("No scored rows could be built from ", cfg$paths$isc_results_dir)
  }

  all_tasks %>%
    standardize_methods() %>%
    group_by(dissimilarity_method, consistency_metric, method_type, assay, dataset, ident) %>%
    summarise(score = mean(score_celltype, na.rm = TRUE), .groups = "drop") %>%
    filter(!is.na(score), !is.na(dataset), !is.na(ident), !is.na(assay)) %>%
    mutate(across(c(dataset, ident, assay, method_type), as.character)) %>%
    select(all_of(required_cols))
}

saturation_input_file <- function(cfg) {
  file.path(cfg$paths$output_dir, sprintf("%s_input_concatenated.rds", cfg$analysis$type))
}

# Reuse the scored input written by the prepare step unless a rebuild is requested
load_saturation_input <- function(cfg) {
  input_file <- saturation_input_file(cfg)
  if (file.exists(input_file) && !isTRUE(cfg$analysis$rebuild_input)) {
    message("Using cached saturation input: ", input_file)
    return(readRDS(input_file))
  }
  input <- build_saturation_input(cfg)
  dir.create(dirname(input_file), recursive = TRUE, showWarnings = FALSE)
  saveRDS(input, input_file)
  input
}

# Draw random pairs of disjoint dataset groups of size `group_size`. Enumerating all
# combinations is infeasible with ~60 datasets, so groups are sampled directly; the
# loop stops once `n_pairs` unique pairs are found or sampling stops yielding new ones.
sample_disjoint_pairs <- function(dss, group_size, n_pairs, exclude_ids = character(0)) {
  seen <- new.env(hash = TRUE)
  for (id in exclude_ids) assign(id, TRUE, envir = seen)

  pairs <- list()
  stale <- 0L
  max_stale <- 10000L

  while (length(pairs) < n_pairs && stale < max_stale) {
    picked <- dss[sample.int(length(dss), 2L * group_size)]
    pair <- list(A = picked[seq_len(group_size)], B = picked[group_size + seq_len(group_size)])
    id <- comparison_id_from_pair(pair)

    if (exists(id, envir = seen, inherits = FALSE)) {
      stale <- stale + 1L
      next
    }
    assign(id, TRUE, envir = seen)
    pairs[[length(pairs) + 1L]] <- pair
    stale <- 0L
  }

  pairs
}

comparison_id_from_pair <- function(pair) {
  side_a <- paste(sort(pair$A), collapse = "-")
  side_b <- paste(sort(pair$B), collapse = "-")
  sides <- sort(c(side_a, side_b))
  paste(sides[1], sides[2], sep = "_vs_")
}

get_group_cache_file <- function(group_size, cfg) {
  cache_dir <- if (!is.null(cfg$paths$cache_dir)) cfg$paths$cache_dir else file.path(cfg$paths$output_dir, "cache_groups")
  dir.create(cache_dir, recursive = TRUE, showWarnings = FALSE)
  file.path(cache_dir, sprintf("group_size_%02d.rds", as.integer(group_size)))
}

load_group_cache <- function(group_size, cfg) {
  cache_file <- get_group_cache_file(group_size, cfg)
  if (!file.exists(cache_file)) {
    return(data.frame())
  }

  cached <- readRDS(cache_file)
  if (!is.data.frame(cached) || nrow(cached) == 0) {
    return(data.frame())
  }

  if (!("ComparisonID" %in% names(cached)) && ("Comparison" %in% names(cached))) {
    cached$ComparisonID <- as.character(cached$Comparison)
  }

  cached
}

save_group_cache <- function(group_size, results_df, cfg) {
  cache_file <- get_group_cache_file(group_size, cfg)
  saveRDS(results_df, cache_file)
  invisible(cache_file)
}

run_saturation_group_size <- function(group_size, alldf, cfg) {
  dss <- unique(paste(alldf$dataset, alldf$ident, sep = "_"))
  n_total <- length(dss)

  if ((group_size * 2) > n_total) {
    return(data.frame(GroupSize = group_size, Correlation = NA_real_))
  }

  set.seed(cfg$seed + as.integer(group_size))

  cached_results <- load_group_cache(group_size, cfg)
  if (nrow(cached_results) > 0) {
    cached_results <- cached_results %>%
      filter(!is.na(Correlation), !is.na(ComparisonID)) %>%
      distinct(ComparisonID, .keep_all = TRUE)
  }

  n_cached <- nrow(cached_results)
  n_needed <- max(0L, as.integer(cfg$analysis$n_pairs) - n_cached)

  if (n_needed == 0L) {
    message(sprintf("Group size %s already cached (%d/%d). Skipping.",
                    group_size, n_cached, cfg$analysis$n_pairs))
    return(cached_results)
  }

  bp_param <- BiocParallel::MulticoreParam(
    workers = cfg$analysis$n_cores,
    progressbar = FALSE
  )

  existing_ids <- if (nrow(cached_results) > 0) cached_results$ComparisonID else character(0)
  valid_pairs <- sample_disjoint_pairs(
    dss = dss,
    group_size = group_size,
    n_pairs = n_needed,
    exclude_ids = existing_ids
  )

  if (length(valid_pairs) == 0) {
    if (nrow(cached_results) > 0) {
      return(cached_results)
    }
    return(data.frame(GroupSize = group_size, Correlation = NA_real_))
  }

  weight_vector <- unlist(cfg$weights)

  results_k <- bplapply(valid_pairs, BPPARAM = bp_param, function(pair) {
    comp_id <- comparison_id_from_pair(pair)

    rank_a <- compute_ranking(pair$A, alldf, weight_vector)
    rank_b <- compute_ranking(pair$B, alldf, weight_vector)

    common <- intersect(rank_a, rank_b)
    if (length(common) < 2) {
      return(NULL)
    }

    r1 <- match(common, rank_a)
    r2 <- match(common, rank_b)

    data.frame(
      Correlation = suppressWarnings(cor(r1, r2, method = "spearman")),
      GroupSize = group_size,
      ComparisonID = comp_id,
      Comparison = paste(paste(pair$A, collapse = "-"), paste(pair$B, collapse = "-"), sep = "_vs_"),
      stringsAsFactors = FALSE
    )
  })

  computed_results <- data.table::rbindlist(results_k, fill = TRUE)
  all_results <- data.table::rbindlist(list(cached_results, computed_results), fill = TRUE)

  if (nrow(all_results) > 0 && "ComparisonID" %in% names(all_results)) {
    all_results <- all_results %>%
      filter(!is.na(ComparisonID), !is.na(Correlation)) %>%
      distinct(ComparisonID, .keep_all = TRUE)
  }

  save_group_cache(group_size, all_results, cfg)
  all_results
}

save_saturation_outputs <- function(saturation_input, saturation_results, cfg) {
  out_dir <- cfg$paths$output_dir
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

  input_file <- file.path(out_dir, sprintf("%s_input_concatenated.rds", cfg$analysis$type))
  results_file <- file.path(out_dir, sprintf("%s_saturation_results.rds", cfg$analysis$type))

  saveRDS(saturation_input, input_file)
  saturation_results_clean <- saturation_results
  if (is.data.frame(saturation_results_clean) && "ComparisonID" %in% names(saturation_results_clean)) {
    saturation_results_clean <- saturation_results_clean %>% select(-ComparisonID)
  }

  saveRDS(saturation_results_clean, results_file)

  list(
    input_file = input_file,
    results_file = results_file,
    n_input_rows = nrow(saturation_input),
    n_result_rows = nrow(saturation_results_clean)
  )
}
