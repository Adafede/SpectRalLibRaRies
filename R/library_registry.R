#' Resolve an explicit or package-installed resource file path
#'
#' When `path` is `NULL`, prefers the installed package location via
#' [base::system.file()] and falls back to `inst/` during source checks.
#'
#' @param path Optional character scalar overriding the bundled path.
#' @param inst_parts Character vector of path segments below `inst/`.
#' @param arg_name Parameter name used in error messages.
#'
#' @return Validated existing file path.
#' @noRd
resolve_package_file <- function(path, inst_parts, arg_name) {
  target_file <- path
  if (is.null(target_file)) {
    installed_path <- do.call(
      system.file,
      c(as.list(inst_parts), list(package = "SpectRalLibRaRies"))
    )
    target_file <- if (nzchar(installed_path)) {
      installed_path
    } else {
      do.call(file.path, c(list("inst"), as.list(inst_parts)))
    }
  }
  validate_single_string(target_file, arg_name)
  if (!file.exists(target_file)) {
    stop(arg_name, " does not exist: ", target_file, call. = FALSE)
  }
  target_file
}

#' Spectral library registry
#'
#' Returns the declarative configuration table for all MS/MS spectral libraries
#' supported by `SpectRalLibRaRies`, including source identifiers, download and
#' archive settings, output dataset prefixes, upstream licenses, and metadata
#' column mappings passed to `tima::prepare_libraries_spectra()`.
#'
#' @return A base `data.frame` with one row per supported spectral library.
#'
#' @seealso [read_library_paths()], [load_spectral_library()]
#'
#' @examples
#' reg <- library_registry()
#' reg[, c("id", "dataset_prefix", "download_mode", "archive_type", "license")]
#'
#' @export
library_registry <- function() {
  data.frame(
    id = c(
      "enveda180",
      "gnps",
      "massbank",
      "merlin",
      "multims2",
      "isdbnormansusdat",
      "isdbwikidata"
    ),
    yaml_key = c(
      "enveda_180",
      "gnps",
      "massbank",
      "merlin",
      "multims2",
      "normansusdat_isdb",
      "wikidata_isdb"
    ),
    nam_lib = c(
      "enveda180",
      "gnps",
      "massbank",
      "merlin",
      "multims2",
      "ISDB - NormanSusDat",
      "ISDB - Wikidata"
    ),
    dataset_prefix = c(
      "enveda180",
      "gnps",
      "massbank",
      "merlin",
      "multims2",
      "isdbnormansusdat",
      "isdbwikidata"
    ),
    download_mode = c(
      "zenodo",
      "zenodo",
      "url",
      "zenodo",
      "zenodo",
      "zenodo",
      "zenodo"
    ),
    archive_type = c(
      "gzip",
      "none",
      "none",
      "none",
      "zip",
      "none",
      "none"
    ),
    zip_member_pattern = c(
      NA_character_,
      NA_character_,
      NA_character_,
      NA_character_,
      "multims2_spectra\\.mgf$",
      NA_character_,
      NA_character_
    ),
    log_file = c(
      "enveda.log",
      "gnps.log",
      "massbank.log",
      "merlin.log",
      "multims2.log",
      "normansusdat.log",
      "wikidata.log"
    ),
    license = c(
      "CC-BY",
      "CC-BY-4.0 / CC0",
      "CC0 / CC-BY-2.1-JP",
      "CC0",
      "CC0",
      "CC-BY",
      "CC0"
    ),
    col_ad = c(
      "ADDUCT",
      "ADDUCT",
      "Precursor_type",
      "ADDUCT",
      "ADDUCT",
      "Precursor_type",
      "ADDUCT"
    ),
    col_ce = c(
      "COLLISION_ENERGIES",
      NA_character_,
      "Collision_energy",
      "COLLISION_ENERGY",
      "COLLISION_ENERGY",
      "Collision_energy",
      "COLLISION_ENERGY"
    ),
    col_ci = c(
      NA_character_,
      NA_character_,
      NA_character_,
      NA_character_,
      NA_character_,
      NA_character_,
      "COMPOUND_NAME"
    ),
    col_in = c(
      NA_character_,
      "INCHI",
      "InChI",
      "INCHI",
      "INCHI",
      "InChI",
      "INCHI"
    ),
    col_io = rep.int(NA_character_, 7L),
    col_ik = c(
      "INCHIKEY",
      "INCHIKEY",
      "InChIKey",
      "INCHIAUX",
      "INCHIAUX",
      "InChIKey",
      "INCHIKEY"
    ),
    col_il = rep.int(NA_character_, 7L),
    col_na = c(
      "IUPAC_NAME",
      "COMPOUND_NAME",
      "Name",
      "NAME",
      "COMPOUND_NAME",
      "Name",
      NA_character_
    ),
    col_po = c(
      "IONMODE",
      "IONMODE",
      "Ion_mode",
      "IONMODE",
      "IONMODE",
      "IonMode",
      "IONMODE"
    ),
    col_sm = c(
      "SMILES",
      "SMILES",
      "smiles",
      "SMILES",
      "SMILES",
      "smiles",
      "SMILES"
    ),
    col_sn = rep.int(NA_character_, 7L),
    col_si = c(
      NA_character_,
      "SPECTRUM_ID",
      "accession",
      "USI",
      "SOURCE_SCAN_USI",
      NA_character_,
      NA_character_
    ),
    col_sp = c(
      NA_character_,
      NA_character_,
      "Splash",
      NA_character_,
      NA_character_,
      NA_character_,
      NA_character_
    ),
    col_sy = c(
      "TITLE",
      NA_character_,
      "Synon",
      NA_character_,
      NA_character_,
      NA_character_,
      NA_character_
    ),
    stringsAsFactors = FALSE
  )
}

#' Read spectral library source configuration
#'
#' Parses the YAML configuration describing upstream DOIs, URLs, and file
#' patterns for each supported spectral library.
#'
#' @param paths_file Optional character path to a YAML file. Defaults to the
#'   installed `paths.yaml` in `SpectRalLibRaRies` (or `inst/paths.yaml` when
#'   run from source).
#'
#' @return A named list parsed from the YAML file, guaranteed to contain a
#'   non-empty `urls` list.
#'
#' @seealso [library_registry()], [prepare_spectral_library()]
#'
#' @examples
#' paths <- read_library_paths()
#' names(paths$urls)
#'
#' @export
read_library_paths <- function(paths_file = NULL) {
  target_file <- resolve_package_file(
    path = paths_file,
    inst_parts = "paths.yaml",
    arg_name = "paths_file"
  )

  cfg <- yaml::read_yaml(target_file)
  if (!is.list(cfg) || !is.list(cfg$urls) || length(cfg$urls) == 0L) {
    stop(
      "Invalid library paths configuration in '",
      target_file,
      "': expected non-empty 'urls' mapping.",
      call. = FALSE
    )
  }
  cfg
}

#' Look up a single library specification row by identifier
#'
#' @param library Single non-empty character string matching `id` in
#'   [library_registry()].
#'
#' @return Single-row `data.frame` from [library_registry()].
#' @noRd
get_library_spec <- function(library) {
  validate_single_string(library, "library")
  reg <- library_registry()
  idx <- match(library, reg$id)
  if (is.na(idx)) {
    stop(
      "Unknown library '",
      library,
      "'. Valid libraries: ",
      paste(reg$id, collapse = ", "),
      call. = FALSE
    )
  }
  reg[idx, , drop = FALSE]
}

#' Spectral library provenance
#'
#' Returns the provenance table recording, for each shipped dataset prefix,
#' the upstream source and version and the versioned interim build under
#' `data/interim/libraries/` that `export_library_rda()` reads to rebuild the
#' shipped `.rda` files.
#'
#' Columns: `dataset_prefix`, `upstream_source`, `upstream_version`,
#' `interim_prefix` (pass it to [export_library_rda()]; `NA` when no interim
#' build is committed), `verified_against` (`"prepared_table"` when the
#' shipped `<prefix>_prepared` table was checked to match the interim structure
#' table; `NA` when not checked), and `note`.
#'
#' @param provenance_file Optional character path to a provenance CSV.
#'   Defaults to the installed `extdata/provenance.csv` in `SpectRalLibRaRies`
#'   (or `inst/extdata/provenance.csv` when run from source).
#'
#' @return A base `data.frame` with one row per dataset prefix.
#'
#' @seealso [library_registry()], [export_library_rda()]
#'
#' @examples
#' prov <- library_provenance()
#' prov[, c("dataset_prefix", "upstream_version", "interim_prefix")]
#'
#' @export
library_provenance <- function(provenance_file = NULL) {
  target_file <- resolve_package_file(
    path = provenance_file,
    inst_parts = c("extdata", "provenance.csv"),
    arg_name = "provenance_file"
  )
  prov <- utils::read.csv(
    target_file,
    colClasses = "character",
    na.strings = "",
    stringsAsFactors = FALSE
  )
  missing_cols <- setdiff(SCHEMA_PROVENANCE_COLS, names(prov))
  if (length(missing_cols) > 0L) {
    stop(
      "Invalid provenance CSV '",
      target_file,
      "': missing column(s): ",
      paste(missing_cols, collapse = ", "),
      call. = FALSE
    )
  }
  if (
    anyNA(prov$dataset_prefix) ||
      !all(grepl(NON_WS_PCRE, prov$dataset_prefix, perl = TRUE)) ||
      anyDuplicated(prov$dataset_prefix) > 0L
  ) {
    stop(
      "Invalid provenance CSV '",
      target_file,
      "': 'dataset_prefix' must be non-empty and unique.",
      call. = FALSE
    )
  }
  if (
    anyNA(prov$upstream_source) ||
      !all(grepl(NON_WS_PCRE, prov$upstream_source, perl = TRUE))
  ) {
    stop(
      "Invalid provenance CSV '",
      target_file,
      "': 'upstream_source' must be non-empty.",
      call. = FALSE
    )
  }
  if (!all(prov$verified_against %in% c(NA_character_, "prepared_table"))) {
    stop(
      "Invalid provenance CSV '",
      target_file,
      "': 'verified_against' must be NA or 'prepared_table'.",
      call. = FALSE
    )
  }
  if (any(!is.na(prov$verified_against) & is.na(prov$interim_prefix))) {
    stop(
      "Invalid provenance CSV '",
      target_file,
      "': rows with 'verified_against' set require 'interim_prefix'.",
      call. = FALSE
    )
  }
  prov
}
