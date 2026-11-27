# Data supporting the revised FVO study

This archive contains the authors' numerical results for the revised
study. Paths and internal bookkeeping fields are omitted. Comparator
names and numerical values retain the study definitions. External terrain
tiles and benchmark binaries are not redistributed.

## CEC2017

- D30_classical_raw.csv, D100_classical_raw.csv, and D100_strong_raw.csv:
  the three main comparisons. Error is relative to the known optimum.
  Fitness is the final objective value.
- combined_runs.csv: all eight mechanism configurations at 30 and 100
  dimensions. Read Main as a three-character string (G, D, L).
- sensitivity_completed.csv, timing_completed.csv, timing_overall.csv:
  parameter and timing studies.
- standard_budget_runs.csv and standard_budget_statistics.csv: FVO and
  LSHADE at 100 dimensions and 1,000,000 evaluations per run.
- D100_FVO_mean_curves.npz: the FVO mean objective and error curves for
  each CEC2017 function in the 100-dimensional baseline comparison.
- Benchmark source: [CEC2017 definitions and test data](https://github.com/P-N-Suganthan/CEC2017-BoundContrained).

## Terrain experiments

- scene_manifest.csv: the final twelve terrain and task configurations.
  Horizontal coordinates, elevations and clearances are in metres.
- runs_1680.csv: 20 runs per scene and algorithm. Success=1 indicates a
  feasible output after the flight and continuous clearance checks.
  Cost and MinClearanceM apply to feasible outputs. FirstFE is the
  evaluation at the first feasible output. TimeS is in seconds.
- scene_algorithm_summary_84.csv: final paper statistics. Time and
  FirstFE are arithmetic means over all runs and successful runs,
  respectively.
- convergence_summary.csv: successful-run cohort size, first plotted
  evaluation, and endpoint checks for the convergence plots.
- convergence_means.mat: the 12000-by-7-by-12 mean feasible-cost array
  and its algorithm order, used for the path-planning convergence plots.
- terrain_sources.csv links scene groups to their [USGS 3DEP](https://www.usgs.gov/3d-elevation-program)
  source tiles or elevation service and records scenario-specific processing.
