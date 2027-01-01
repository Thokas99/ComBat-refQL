# Contributing

Report problems in a [GitHub issue](https://github.com/Thokas99/ComBat-refQL/issues)
with a minimal reproducible example.

## Layout

- `R/`: the package. `combat-ref-ql.R` is the entry point and runs the stages in
  order.
- `tests/testthat/`: unit tests.
- `vignettes/`: the articles on the website.
- `validation/`: real-data validation. `run_all.R`, with `real_data/common.R`,
  `real_data/gfrn/run.R` and `real_data/nasa/run.R`.
- `benchmarks/`: timing and parity checks, described in `benchmarks/README.md`.
- `data-raw/`: scripts that build the bundled data and the graphical abstract.

`man/` and `NAMESPACE` are generated. Edit the roxygen comments instead.

## Checks

Run these from the package root before opening a pull request:

```sh
Rscript -e 'devtools::document()'   # commit any change it makes
Rscript -e 'devtools::test()'
Rscript -e 'rcmdcheck::rcmdcheck(args = "--no-manual")'
```

Pull requests are checked on Linux. macOS is checked weekly, and before a release
with `gh workflow run R-CMD-check.yaml`.

For documentation changes, also build the site:

```sh
R CMD INSTALL .
Rscript -e 'pkgdown::build_site(new_process = FALSE, install = FALSE)'
```

## Changelog

`NEWS.md` follows [Keep a Changelog 1.1.0](https://keepachangelog.com/en/1.1.0/).
Add each notable change under `Unreleased`, in one of Added, Changed, Deprecated,
Removed, Fixed or Security. Write for users, not from the commit log. On release,
rename the section to `combatrefql [x.y.z] (yyyy-mm-dd)`: R and pkgdown need the
package name and the brackets around the date.

Every version gets a release. When a new `Version` in `DESCRIPTION` passes the checks
on `main`, `release.yaml` tags it and publishes its `NEWS.md` section. Without that
section the workflow fails.

## Real-data validation

Run it after any change that can affect fitting:

```sh
Rscript validation/run_all.R
```

It needs `devtools`, `SummarizedExperiment` and, on first use, a network
connection. It rewrites `validation/real_data_metrics.tsv` and
`validation/session-info.txt`; commit them only when you mean to update them.

## Optimizations

Record a baseline before editing and compare afterwards:

```sh
Rscript benchmarks/run.R baseline
# edit the code
Rscript benchmarks/run.R compare
```

`compare` reports the speed-up per stage and fails if results differ. Include its
output in the pull request.

## Planned work

- An in-process Rust binding (extendr) for the quasi-likelihood fit.
- A paired benchmark of the R and Rust backends on NASA GeneLab.
- Regularized batch contrasts, as a separate experiment that starts from the
  formulation of [reComBat-seq](https://github.com/jas-st/reComBat-seq).

Send performance changes and statistical-model changes in separate pull
requests. Show parity between backends with `benchmarks/run.R`.
