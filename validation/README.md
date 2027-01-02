# Real-data validation

The suite uses the archived ComBat-ref GFRN and NASA GeneLab count matrices.
GFRN retains 47 samples in three batches and four biological groups. NASA
retains 35 mouse liver samples from GLDS-48 (14), GLDS-137 (12) and GLDS-242 (9);
GLDS-168 is excluded to match the ComBat-ref analysis. Condition is protected
while study-mission is treated as batch.

`run_all.R` is the entry point. `real_data/common.R` holds the filtering and the
metrics, and `real_data/gfrn/run.R` and `real_data/nasa/run.R` load each dataset.

The scripts need `devtools` and `SummarizedExperiment`, which the package itself
does not depend on. From the repository root, run:

```sh
Rscript validation/run_all.R
```

The runner downloads commit-pinned inputs into ignored `validation/.cache/`,
measures raw and adjusted alignment, checks raw and adjusted regression anchors
and exact reference invariance, then writes:

- `real_data_metrics.tsv`: retained dimensions, selected reference, outcomes,
  alignment diagnostics, transformation magnitude, and reference invariance;
- `session-info.txt`: package, source commit, R, platform, and dependency state.

For conditional batch R2, mean-alignment RMSE, and residual logCPM variance
alignment, smaller means closer alignment, which is not always better: ComBat-refQL
adds spread on purpose. `real_data/compare_alignment.R` shows the same measures
without that spread and for ComBat-ref. Raw columns make the direction and magnitude of
change auditable; both are checked against prespecified regression anchors.
The residual-variance score is not negative-binomial dispersion, and neither
dataset provides uniform biological ground truth.

`confidence.R` measures how often corrections are right at each confidence score, in
simulations and in GFRN controls with a planted batch effect, and writes
`confidence.tsv`. It stops if the table in
`vignettes/input-sanity-and-confidence.Rmd` shows other numbers. Run it after every change
to the method.

[`benchmark/`](benchmark/RESULTS.md) compares ComBat-refQL with other methods on data
with known differences.

Sources: [ComBat-ref](https://doi.org/10.1016/j.csbj.2024.12.010),
[ComBat-seq](https://doi.org/10.1093/nargab/lqaa078), and the
[NASA GeneLab benchmark](https://doi.org/10.3389/fspas.2023.1200132).
