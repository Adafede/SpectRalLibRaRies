# AGENTS.md

Operational reference for coding agents working in `SpectRalLibRaRies`
(`R >= 4.5.0`). Human contributor docs live in
[CONTRIBUTING.md](CONTRIBUTING.md). Human-facing files (`README.qmd`,
`README.md`, `CONTRIBUTING.md`, `NEWS.md`, `R/`, `man/`, `CITATION.cff`,
`codemeta.json`) must never mention or link to `AGENTS.md` or `.agents/`.

## Critical Memory & Git LFS Constraints

- `data/` contains 21 Git LFS-tracked `.rda` files totaling ~2.8 GB compressed
  (`isdbwikidata_pos.rda` alone is ~991 MB).
- **NEVER** run bare `pkgload::load_all(".")` or default
  `testthat::test_local()` in the repository root: both attempt to load all
  package data and will OOM a 16 GB machine.
- **NEVER** modify or re-commit the 21 tracked Git LFS `data/*.rda` files unless
  explicitly instructed to run a data release.
- Always keep `data/datalist` synchronized (sorted dataset names, one per line)
  so `R CMD INSTALL` and `R CMD build` do not spend minutes scanning 2.8 GB of
  `.rda` archives.

## Verification Commands (Cheapest First)

1. Static formatting and linting:
   - `air format . --check`
   - `jarl check .`
   - `tombi lint .`
   - `panache lint .`
2. Package lint & spell check (install `--no-data` so `object_usage_linter`
   sees internal helpers without loading 2.8 GB `data/*.rda`):
   - `TMP_LIB=$(mktemp -d) && R CMD INSTALL --no-data --no-multiarch -l "$TMP_LIB" . && R_LIBS="$TMP_LIB" Rscript --vanilla -e 'library(SpectRalLibRaRies); l <- lintr::lint_package(); print(l); stopifnot(length(l) == 0L)' && rm -rf "$TMP_LIB"`
   - `Rscript --vanilla -e 's <- spelling::spell_check_package("."); print(s); stopifnot(nrow(s) == 0L)'`
3. Regenerate roxygen2 docs (`NAMESPACE` and `man/*.Rd`):
   - `TMP_LIB=$(mktemp -d) && R CMD INSTALL --no-data --no-multiarch -l "$TMP_LIB" . && R_LIBS="$TMP_LIB" Rscript --vanilla -e 'roxygen2::roxygenise(".", load_code = "installed")' && rm -rf "$TMP_LIB"`
4. Run tests against a temp-installed package:
   - `TMP_LIB=$(mktemp -d) && R CMD INSTALL --no-multiarch -l "$TMP_LIB" . && R_LIBS="$TMP_LIB" Rscript --vanilla -e 'testthat::test_local(load_package = "installed", stop_on_failure = TRUE)' && rm -rf "$TMP_LIB"`
   - Optional full 14-dataset corpus test (streaming): set
     `SPECTRAL_LIBRARIES_FULL_TESTS=true`.
5. Measure coverage (`100%` target) on a staged lightweight copy (`multims2`
   only, excluding `test-datasets.R`):
   - Copy `DESCRIPTION`, `NAMESPACE`, `R/`, `man/`, `inst/`, `tests/` (without
     `tests/testthat/test-datasets.R`) + `data/multims2_{neg,pos,prepared}.rda`
     - a 3-line `data/datalist` into `mktemp -d`, then run
       `covr::package_coverage()`.
6. Render README:
   - `quarto render README.qmd --to gfm`
7. Full package check (never recompress 2.8 GB LFS `.rda` blobs):
   - `_R_CHECK_COMPACT_DATA_=false Rscript --vanilla -e 'rcmdcheck::rcmdcheck(args = "--no-manual", build_args = c("--no-manual", "--no-resave-data"), error_on = "warning")'`

## Repository Map

- `R/validation.R`: scalar/column guards, shared `PRECURSOR_MZ_TOL`, polarity
  constants/parser (`POLARITY_POS`, `POLARITY_NEG`, `parse_polarity_values()`),
  chunked `validate_numeric_peaks()`, `validate_polarity_charge()`, and
  `validate_spectra_df()` (including `precursor_mz`/`precursorMz` agreement).
- `R/spectra_convert.R`: `spectra_to_df()` and `df_to_spectra()`.
- `R/harmonize.R`: `harmonize_spectra_df()`, metadata/synonym normalizers, and
  `process_spectra_df()`.
- `R/library_registry.R`: `library_registry()`, `read_library_paths()`,
  `get_library_spec()`, and `library_provenance()` (reads
  `inst/extdata/provenance.csv`; keep it in sync with `data-raw/` interim
  prefixes).
- `R/library_io.R`: `configure_library_logger()`, `decompress_gzip_file()`,
  `extract_zip_member()`, `read_prepared_tsv()` (`fill = FALSE`), and
  `save_named_object_rda()`.
- `R/pipeline.R`: `prepare_spectral_library()`, `export_library_rda()`
  (decomposed into `validate_prepared_sop_df()`, `stage_library_rda()`, and
  `commit_staged_files()`), and `download_library_sources()`.
- `R/library_load.R`: `load_dataset_object()`, `load_spectral_library()`, and
  `load_prepared_structures()`.
- `R/data.R` & `R/SpectRalLibRaRies-package.R`: dataset and package roxygen
  docs.
- `data/` & `data/datalist`: 21 LFS-tracked `.rda` datasets plus dataset index.
- `inst/paths.yaml` & `inst/WORDLIST`: upstream source YAML and C-sorted
  spelling wordlist.
- `tests/testthat/`: `test-spectra-utils.R`, `test-library-pipeline.R`,
  `test-library-load.R`, and `test-datasets.R`.

## Conventions and Definition of Done

- `.air.toml` (`line-width = 80`, 2-space indent) is canonical; `.lintr` sets
  `indentation_linter = NULL`, `object_name_linter = NULL`, and
  `line_length_linter(80L)` (with `object_usage_linter` enabled).
- Never use `return()` as the final expression of a function or block.
- Keep `.Rbuildignore` and `inst/WORDLIST` sorted in the `C` locale
  (`LC_ALL=C sort -u -o <file> <file>`).
- Never commit `.tar.gz`, `.Rcheck/`, or scratch audit outputs. Do not push
  unless explicitly asked.
- Keep `normalize_synonyms_list()` fast-path restricted to plain character
  elements (`is.character`) and recursively flatten nested/factor entries in the
  fallback path so factor codes and nested `NULL`s never shift rows.
- In `export_library_rda()`, validate `prepared_df` (`req_sop`) before creating
  `out_dir` or writing `pos.rda`/`neg.rda`; in `download_library_sources()`,
  verify `archive_type == "none"` downloads exist and are non-empty.
- Before finishing: `air`, `jarl`, `tombi`, `panache`, `lintr`, `spelling`,
  `testthat` (`load_package = "installed"`), `covr` (`100%`), and `rcmdcheck`
  (`0 errors | 0 warnings | 0 notes`) all pass from a clean tree.
