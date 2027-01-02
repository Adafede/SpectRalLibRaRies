# SpectRalLibRaRies 0.0.0.9001

- Added `load_spectral_library()` (with optional `harmonize`, `validate`, and
  `collapse_synonyms` controls) and `load_prepared_structures()` to load shipped
  datasets as plain `data.frame` or `Spectra` objects.
- Added `validate_spectra_df()`, `harmonize_spectra_df()`, `spectra_to_df()`,
  `df_to_spectra()`, `library_registry()`, `read_library_paths()`,
  `library_provenance()`, `prepare_spectral_library()`, and
  `export_library_rda()`.
- Added `inst/extdata/provenance.csv` documenting the upstream version and
  interim build prefix behind each shipped dataset (noting that the specific
  record behind `isdbwikidata` is not recorded).
- Added `data/datalist` so package installation and builds skip scanning all
  21 `.rda` archives.
- Improved validation and harmonization consistency: centralized polarity token
  parsing, checked `precursor_mz`/`precursorMz` agreement in
  `validate_spectra_df()`, validated single-sided non-finite precursor m/z
  values and normalized within tolerance in `harmonize_spectra_df()`,
  restricted all-`NA` `precursorCharge` coercion to logical columns, and
  enforced strict TSV row width (`fill = FALSE`) in prepared structure reads.
- Unwrapped `AsIs` (`I(...)`) wrappers on `synonyms` columns and nested
  elements during `harmonize_spectra_df(collapse_synonyms = TRUE)`, coerced
  all-`NA` logical columns on standard character metadata fields (and
  `synonyms` when `collapse_synonyms = TRUE`) to `NA_character_` while keeping
  standalone `validate_spectra_df()` strict, filled missing
  `inchikey_connectivity_layer` entries from `inchikey`,
  rejected nested `data.frame`s and row-mismatched peak list columns in
  `validate_spectra_df()`, and rejected InChIKeys with trailing newlines in PCRE
  validation.
- Hardened `prepare_spectral_library()` and `export_library_rda()`: validated
  download mode, archive type, and zip member pattern before downloading; staged
  and freed the prepared table before reading polarity `.rds` files; removed
  partial target files before rollback restore and preserved backups if restore
  fails; escalated `gzfile()` read warnings to errors during decompression.
- Fixed `data-raw/generate_all.R` to match provenance by `dataset_prefix` and
  explicitly skip libraries without a committed interim build.
- Updated dataset documentation (`R/data.R`) to clarify raw vs harmonized loads,
  list-column `synonyms` storage, and the `isdbwikidata` concept-DOI caveat, and
  updated MassBank and Enveda-180 source links.
- Hardened validation, harmonization, conversion, and provenance checks:
  - Added `"-"` to sentinel missing-value tokens cleaned during harmonization,
    backfilled missing `inchikey_no_stereo` entries from valid `inchikey`
    values, and enforced `mz` non-decreasing sort order, 1D column shape and
    length across all columns, `exact_mass > 0`, `inchikey_connectivity_layer`
    and `inchikey_no_stereo` format and cross-layer agreement, and
    `structure_smiles_no_stereo` completeness in prepared SOP tables.
  - Restored the `O(1)` SEXP short-circuit on `precursorMz` validation when
    identical to `precursor_mz`, removed duplicate `validate_pmz_finite()` and
    `normalize_polarity_column()` helpers, skipped redundant polarity/charge
    re-validation after `harmonize_spectra_df()`, and accepted all-`NA` logical
    `precursor_mz`/`precursorMz` columns during harmonization.
  - Added opt-in `check_chemistry = FALSE` to `validate_spectra_df()` to check
    bracketed adduct terminal charge signs and multiplicities against `polarity`
    and `precursorCharge`, and updated `harmonize_spectra_df()` to backfill
    missing `precursorCharge` from matching bracketed multicharge adduct
    suffixes.
  - Updated `df_to_spectra()` to backfill `precursorMz` from numeric
    `precursor_mz` (checking pairwise agreement when `validate = TRUE`), coerce
    `polarity` and `precursorCharge` to `integer`, and guard minimal metadata
    tables against `MsBackendMemory`'s missing `drop = FALSE`.
  - Updated `spectra_to_df()` to convert non-`List` S4 metadata columns (such
    as `S4Vectors::Rle`) via `as.vector()` and preserve extra
    `peaksVariables()` as list columns.
  - Tightened `library_provenance()` to enforce non-empty `upstream_source`,
    valid `verified_against` values (`NA` or `"prepared_table"`), and
    `interim_prefix` whenever `verified_against` is set.
