# SpectRalLibRaRies 0.0.0.9001

- Added `library_provenance()` and `inst/extdata/provenance.csv`, recording the
  upstream version and interim build behind each shipped dataset. `data-raw/`
  scripts now rebuild the shipped `.rda` files from those versioned interim
  builds, and superseded MassBank (2024.11, 2025.05) and Merlin (13911806)
  interim builds were removed. The upstream record behind ISDB-Wikidata is not
  recorded.
- Added user-facing dataset loaders `load_spectral_library()` (including
  `collapse_synonyms` forwarding) and `load_prepared_structures()`.
- Added `data/datalist` to avoid scanning all 21 `.rda` archives during package
  installation and builds.
- Decomposed package internals into focused single-responsibility modules
  (`validation.R`, `spectra_convert.R`, `harmonize.R`, `library_registry.R`,
  `library_io.R`, `pipeline.R`, and `library_load.R`).
- Bounded peak validation memory usage via chunked validation in
  `validate_numeric_peaks()`, added polarity/charge sign consistency checks,
  added `collapse_synonyms` to `harmonize_spectra_df()`, added `interim_prefix`
  to `export_library_rda()`, and restored caller logger appenders on exit in
  `prepare_spectral_library()`.
- Added `validate_spectra_df()`, `harmonize_spectra_df()`, `library_registry()`,
  `read_library_paths()`, `prepare_spectral_library()`, and
  `export_library_rda()`.
- Improved `spectra_to_df()` and `df_to_spectra()` with explicit input
  validation and `MsBackendMemory` initialization.
- Consolidated `inst/scripts/` and `data-raw/` pipelines to use
  `prepare_spectral_library()` and `export_library_rda()`.
- Vectorized list-column synonym collapsing in `harmonize_spectra_df()` and
  enabled PCRE regex matching for InChIKey and polarity validation.
- Decomposed metadata validation and polarity charge normalization helpers into
  smaller single-purpose internal functions.
- Expanded unit test coverage across validation, harmonization, I/O, and
  pipeline helpers, and updated MassBank and Enveda-180 documentation links.
- Synchronized dataset documentation in `R/data.R` with the 38-column spectral
  tables and 3-column `*_prepared` structure tables.
