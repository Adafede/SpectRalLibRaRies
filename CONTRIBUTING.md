# Contributing to SpectRalLibRaRies

Thank you for contributing to `SpectRalLibRaRies`.

## Prerequisites

- **R**: `>= 4.5.0`
- **Git LFS**: Required to hydrate the 21 tracked `.rda` files under `data/` and
  interim `.rds` files (~2.8 GB total in `data/`).
- **Package dependencies** (from `DESCRIPTION`):
  - Bioconductor: `Spectra (>= 1.20.1)`
  - CRAN: `logger (>= 0.4.2)`, `utils`, `yaml`
  - GitHub (`Remotes`): `taxonomicallyinformedannotation/tima (>= 2.13.0.9000)`
  - Testing: `testthat (>= 3.0.0)`
- **Development tools** (recommended for local verification):
  - R packages: `roxygen2`, `covr`, `lintr`, `spelling`, `rcmdcheck`, `cffr`,
    `grateful`, `knitr`
  - CLI tools: `air`, `jarl`, `tombi`, `panache`, `quarto`, `prek`

Install R dependencies for local development:

```r
install.packages(c(
  "BiocManager",
  "remotes",
  "logger",
  "yaml",
  "testthat",
  "roxygen2",
  "covr",
  "lintr",
  "spelling",
  "rcmdcheck",
  "cffr",
  "grateful",
  "knitr"
))
BiocManager::install("Spectra")
remotes::install_github("taxonomicallyinformedannotation/tima")
```

## Working with Large Git LFS Data

`data/` holds 21 `.rda` datasets (~2.8 GB compressed). Loading all datasets at
once via `pkgload::load_all(".")` or default `testthat::test_local()` will
exhaust memory on standard workstations. Use the workflows below instead:

### Regenerate roxygen2 documentation

Install with `--no-data` into a temporary library and run `roxygen2` against the
installed code:

```bash
TMP_LIB=$(mktemp -d)
R CMD INSTALL --no-data --no-multiarch -l "$TMP_LIB" .
R_LIBS="$TMP_LIB" Rscript --vanilla -e 'roxygen2::roxygenise(".", load_code = "installed")'
rm -rf "$TMP_LIB"
```

### Run tests

Install into a temporary library (fast thanks to `data/datalist`) and test
against the installed package:

```bash
(
  set -e
  TMP_LIB=$(mktemp -d)
  trap 'rm -rf "$TMP_LIB"' EXIT
  R CMD INSTALL --no-multiarch -l "$TMP_LIB" .
  R_LIBS="$TMP_LIB" Rscript --vanilla -e 'testthat::test_local(load_package = "installed", stop_on_failure = TRUE)'
)
```

By default, `test-datasets.R` validates the lightweight `multims2` datasets,
`massbank_neg`, and all seven `*_prepared` datasets. To run the full 14-dataset
corpus validation (streaming one dataset at a time), replace the `Rscript` line
above with:

```bash
SPECTRAL_LIBRARIES_FULL_TESTS=true R_LIBS="$TMP_LIB" Rscript --vanilla -e 'testthat::test_local(load_package = "installed", stop_on_failure = TRUE)'
```

### Check test coverage

Run `covr` on a temporary staged copy containing `R/`, `tests/`, and the
lightweight `multims2` datasets (excluding `test-datasets.R`):

```bash
TMP_COV=$(mktemp -d)
cp DESCRIPTION NAMESPACE "$TMP_COV/"
cp -R R man inst tests "$TMP_COV/"
rm -f "$TMP_COV/tests/testthat/test-datasets.R"
mkdir -p "$TMP_COV/data"
cp data/multims2_neg.rda data/multims2_pos.rda data/multims2_prepared.rda "$TMP_COV/data/"
printf 'multims2_neg\nmultims2_pos\nmultims2_prepared\n' > "$TMP_COV/data/datalist"
Rscript --vanilla -e "cov <- covr::package_coverage('$TMP_COV'); print(cov); stopifnot(covr::percent_coverage(cov) >= 100)"
rm -rf "$TMP_COV"
```

## Format, Lint, and Spell Check

```bash
air format .
air format . --check
jarl check .
tombi lint .
panache lint .
TMP_LIB=$(mktemp -d)
R CMD INSTALL --no-data --no-multiarch -l "$TMP_LIB" .
R_LIBS="$TMP_LIB" Rscript --vanilla -e 'library(SpectRalLibRaRies); l <- lintr::lint_package(); print(l); stopifnot(length(l) == 0L)'
rm -rf "$TMP_LIB"
Rscript --vanilla -e 's <- spelling::spell_check_package("."); print(s); stopifnot(nrow(s) == 0L)'
prek run --all-files
```

Keep `.Rbuildignore` and `inst/WORDLIST` sorted in the `C` locale:

```bash
LC_ALL=C sort -u -o .Rbuildignore .Rbuildignore
LC_ALL=C sort -u -o inst/WORDLIST inst/WORDLIST
```

## Update Documentation and Run R CMD check

Never edit `man/*.Rd`, `NAMESPACE`, or `README.md` by hand; regenerate them from
source (`README.qmd` -> `quarto render README.qmd --to gfm`).

When updating or adding datasets under `data/`, keep `data/datalist` sorted and
synchronized without decompressing the 2.8 GB LFS `.rda` blobs:

```bash
Rscript --vanilla -e 'writeLines(sort(sub("\\.rda$", "", list.files("data", pattern = "\\.rda$"))), "data/datalist")'
```

Then run `R CMD check` without recompressing the `.rda` blobs:

```bash
_R_CHECK_COMPACT_DATA_=false Rscript --vanilla -e '
rcmdcheck::rcmdcheck(
  args = "--no-manual",
  build_args = c("--no-manual", "--no-resave-data"),
  error_on = "warning"
)
'
```

## Submitting Changes

1. Keep code changes focused and avoid re-saving or modifying the 21 tracked Git
   LFS `data/*.rda` files unless preparing an intentional data release.
2. Add unit tests in `tests/testthat/` for bug fixes or new behavior.
3. Confirm all linters, formatters, `testthat`, `spelling`, and `R CMD check`
   pass cleanly before opening a pull request.
