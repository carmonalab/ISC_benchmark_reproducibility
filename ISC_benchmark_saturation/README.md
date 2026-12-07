# ISC Benchmark Saturation Analysis Pipeline

Ranking stability analysis that evaluates method robustness across progressively larger subsets of datasets.

## Scope

This pipeline assesses the stability of method rankings (consistency metrics) as a function of dataset selection:
- Scores the `ISC_benchmark` outputs per task (same scoring as `Figures_notebooks/3_Figure.Rmd`)
- Computes Spearman correlations between method rankings from disjoint random dataset groups
- Repeats this for increasing group sizes (`analysis.group_sizes`) to show ranking convergence

Main entrypoints:
- `_targets.R`
- `scripts/submit_saturation_hpc.sh`
- `scripts/run_all_local.sh`

## Inputs

Required:
- `*_metrics.rds` files produced by `ISC_benchmark` under `paths.isc_results_dir`
  (default `ISC_benchmark/results_dev`)
- Pipeline parameters in `config/saturation_parameters.yaml`

Paths in the config are relative to the project root. Assay weights must use the assay labels
`Signal-degradation`, `Overpartitioning`, `Granularity`, `Complexity`, `Number-samples`,
`Number-cells`, `batch_effects`, `biological_perturbations`.

## HPC Execution

```bash
cd ISC_benchmark_saturation
bash scripts/submit_saturation_hpc.sh
```

Submits three chained SLURM jobs (partition `public-cpu`, R 4.5.2 modules, renv library, as in `ISC_benchmark`):
1. `prepare`: scores the benchmark metrics into `results/ident_input_concatenated.rds`
2. `group` array: one task per group size, caching pairs in `results/cache_groups/`
3. `aggregate`: writes `results/ident_saturation_results.rds`

Resources are overridable via env vars (`SLURM_PARTITION`, `SLURM_{PREPARE,GROUP,AGG}_{CPUS,MEM,TIME}`).
Logs go to `logs/`. Re-running resumes from the cached group results; set `analysis.rebuild_input: true`
(or delete the cached input) after `ISC_benchmark` outputs change.

## Local Execution

```bash
cd ISC_benchmark_saturation
bash scripts/run_all_local.sh          # or: Rscript -e 'targets::tar_make()'
```

## Outputs

- `results/ident_input_concatenated.rds`: scored input (method × assay × dataset × ident)
- `results/ident_saturation_results.rds`: Spearman correlations per group size
