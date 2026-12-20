make_library_spec <- function(
  id,
  yaml_key = id,
  nam_lib = id,
  dataset_prefix = id,
  download_mode = "zenodo",
  archive_type = "none",
  zip_member_pattern = NA_character_,
  log_file,
  license,
  col_ad,
  col_ce = NA_character_,
  col_ci = NA_character_,
  col_in = NA_character_,
  col_io = NA_character_,
  col_ik,
  col_il = NA_character_,
  col_na = NA_character_,
  col_po,
  col_sm,
  col_sn = NA_character_,
  col_si = NA_character_,
  col_sp = NA_character_,
  col_sy = NA_character_
) {
  data.frame(
    id = id,
    yaml_key = yaml_key,
    nam_lib = nam_lib,
    dataset_prefix = dataset_prefix,
    download_mode = download_mode,
    archive_type = archive_type,
    zip_member_pattern = zip_member_pattern,
    log_file = log_file,
    license = license,
    col_ad = col_ad,
    col_ce = col_ce,
    col_ci = col_ci,
    col_in = col_in,
    col_io = col_io,
    col_ik = col_ik,
    col_il = col_il,
    col_na = col_na,
    col_po = col_po,
    col_sm = col_sm,
    col_sn = col_sn,
    col_si = col_si,
    col_sp = col_sp,
    col_sy = col_sy,
    stringsAsFactors = FALSE
  )
}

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
  do.call(
    rbind,
    list(
      make_library_spec(
        id = "enveda180",
        yaml_key = "enveda_180",
        archive_type = "gzip",
        log_file = "enveda.log",
        license = "CC-BY",
        col_ad = "ADDUCT",
        col_ce = "COLLISION_ENERGIES",
        col_ik = "INCHIKEY",
        col_na = "IUPAC_NAME",
        col_po = "IONMODE",
        col_sm = "SMILES",
        col_sy = "TITLE"
      ),
      make_library_spec(
        id = "gnps",
        log_file = "gnps.log",
        license = "CC-BY-4.0 / CC0",
        col_ad = "ADDUCT",
        col_in = "INCHI",
        col_ik = "INCHIKEY",
        col_na = "COMPOUND_NAME",
        col_po = "IONMODE",
        col_sm = "SMILES",
        col_si = "SPECTRUM_ID"
      ),
      make_library_spec(
        id = "massbank",
        download_mode = "url",
        log_file = "massbank.log",
        license = "CC0 / CC-BY-2.1-JP",
        col_ad = "Precursor_type",
        col_ce = "Collision_energy",
        col_in = "InChI",
        col_ik = "InChIKey",
        col_na = "Name",
        col_po = "Ion_mode",
        col_sm = "smiles",
        col_si = "accession",
        col_sp = "Splash",
        col_sy = "Synon"
      ),
      make_library_spec(
        id = "merlin",
        log_file = "merlin.log",
        license = "CC0",
        col_ad = "ADDUCT",
        col_ce = "COLLISION_ENERGY",
        col_in = "INCHI",
        col_ik = "INCHIAUX",
        col_na = "NAME",
        col_po = "IONMODE",
        col_sm = "SMILES",
        col_si = "USI"
      ),
      make_library_spec(
        id = "multims2",
        archive_type = "zip",
        zip_member_pattern = "multims2_spectra\\.mgf$",
        log_file = "multims2.log",
        license = "CC0",
        col_ad = "ADDUCT",
        col_ce = "COLLISION_ENERGY",
        col_in = "INCHI",
        col_ik = "INCHIAUX",
        col_na = "COMPOUND_NAME",
        col_po = "IONMODE",
        col_sm = "SMILES",
        col_si = "SOURCE_SCAN_USI"
      ),
      make_library_spec(
        id = "isdbnormansusdat",
        yaml_key = "normansusdat_isdb",
        nam_lib = "ISDB - NormanSusDat",
        log_file = "normansusdat.log",
        license = "CC-BY",
        col_ad = "Precursor_type",
        col_ce = "Collision_energy",
        col_in = "InChI",
        col_ik = "InChIKey",
        col_na = "Name",
        col_po = "IonMode",
        col_sm = "smiles"
      ),
      make_library_spec(
        id = "isdbwikidata",
        yaml_key = "wikidata_isdb",
        nam_lib = "ISDB - Wikidata",
        log_file = "wikidata.log",
        license = "CC0",
        col_ad = "ADDUCT",
        col_ce = "COLLISION_ENERGY",
        col_ci = "COMPOUND_NAME",
        col_in = "INCHI",
        col_ik = "INCHIKEY",
        col_po = "IONMODE",
        col_sm = "SMILES"
      )
    )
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
  req_cols <- c(
    "dataset_prefix",
    "upstream_source",
    "upstream_version",
    "interim_prefix",
    "verified_against",
    "note"
  )
  missing_cols <- setdiff(req_cols, names(prov))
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
      !all(nzchar(trimws(prov$dataset_prefix))) ||
      anyDuplicated(prov$dataset_prefix) > 0L
  ) {
    stop(
      "Invalid provenance CSV '",
      target_file,
      "': 'dataset_prefix' must be non-empty and unique.",
      call. = FALSE
    )
  }
  prov
}
