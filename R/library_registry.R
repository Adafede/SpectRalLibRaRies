#' Spectral library registry
#'
#' Returns the declarative configuration table for all MS/MS spectral libraries
#' supported by `SpectRalLibRaRies`, including source identifiers, download and
#' archive settings, output dataset prefixes, upstream licenses, and metadata
#' column mappings passed to `tima::prepare_libraries_spectra()`.
#'
#' @return A base `data.frame` with one row per supported spectral library.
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
    col_io = rep(NA_character_, 7L),
    col_ik = c(
      "INCHIKEY",
      "INCHIKEY",
      "InChIKey",
      "INCHIAUX",
      "INCHIAUX",
      "InChIKey",
      "INCHIKEY"
    ),
    col_il = rep(NA_character_, 7L),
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
    col_sn = rep(NA_character_, 7L),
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
#' @examples
#' paths <- read_library_paths()
#' names(paths$urls)
#'
#' @export
read_library_paths <- function(paths_file = NULL) {
  if (is.null(paths_file)) {
    installed_path <- system.file("paths.yaml", package = "SpectRalLibRaRies")
    paths_file <- if (nzchar(installed_path)) {
      installed_path
    } else {
      file.path("inst", "paths.yaml")
    }
  }
  validate_single_string(paths_file, "paths_file")
  if (!file.exists(paths_file)) {
    stop("paths_file does not exist: ", paths_file, call. = FALSE)
  }

  cfg <- yaml::read_yaml(paths_file)
  if (!is.list(cfg) || !is.list(cfg$urls) || length(cfg$urls) == 0L) {
    stop(
      "Invalid library paths configuration in '",
      paths_file,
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

configure_library_logger <- function(log_file = NULL) {
  if (is.null(log_file)) {
    return(invisible(NULL))
  }
  validate_single_string(log_file, "log_file")
  log_dir <- dirname(log_file)
  if (!dir.exists(log_dir)) {
    dir.create(log_dir, recursive = TRUE, showWarnings = FALSE)
  }
  logger::log_appender(logger::appender_file(log_file))
  invisible(log_file)
}

decompress_gzip_file <- function(
  src,
  dest = sub("\\.gz$", "", src),
  overwrite = TRUE
) {
  validate_single_string(src, "src")
  validate_single_string(dest, "dest")
  validate_single_flag(overwrite, "overwrite")

  if (!file.exists(src)) {
    stop("Gzip source file does not exist: ", src, call. = FALSE)
  }
  if (
    identical(
      normalizePath(src, mustWork = FALSE),
      normalizePath(dest, mustWork = FALSE)
    )
  ) {
    stop("dest must differ from src when decompressing gzip.", call. = FALSE)
  }
  if (file.exists(dest) && !isTRUE(overwrite)) {
    stop("Destination file already exists: ", dest, call. = FALSE)
  }

  in_con <- gzfile(src, open = "rb")
  on.exit(close(in_con), add = TRUE)
  out_con <- file(dest, open = "wb")
  on.exit(close(out_con), add = TRUE)

  repeat {
    chunk <- readBin(in_con, what = "raw", n = 65536L)
    if (length(chunk) == 0L) {
      break
    }
    writeBin(chunk, out_con)
  }

  close(out_con)
  on.exit(close(in_con), add = FALSE)

  if (!file.exists(dest) || file.info(dest)$size <= 0) {
    stop("Decompressed output file is empty: ", dest, call. = FALSE)
  }
  dest
}

extract_zip_member <- function(
  zip_path,
  member_pattern = "\\.mgf$",
  exdir = dirname(zip_path)
) {
  validate_single_string(zip_path, "zip_path")
  validate_single_string(member_pattern, "member_pattern")
  validate_single_string(exdir, "exdir")

  if (!file.exists(zip_path)) {
    stop("Zip archive does not exist: ", zip_path, call. = FALSE)
  }
  listing <- utils::unzip(zip_path, list = TRUE)
  matches <- grepv(member_pattern, listing$Name)
  if (length(matches) == 0L) {
    stop(
      "No archive entry matching '",
      member_pattern,
      "' found in ",
      zip_path,
      call. = FALSE
    )
  }
  if (length(matches) > 1L) {
    stop(
      "Expected a single archive entry matching '",
      member_pattern,
      "' in ",
      zip_path,
      ", found ",
      length(matches),
      call. = FALSE
    )
  }

  if (!dir.exists(exdir)) {
    dir.create(exdir, recursive = TRUE, showWarnings = FALSE)
  }
  extracted <- utils::unzip(zip_path, files = matches, exdir = exdir)
  if (length(extracted) != 1L || !file.exists(extracted)) {
    stop("Failed to extract '", matches, "' from ", zip_path, call. = FALSE)
  }
  if (file.info(extracted)$size <= 0) {
    stop("Extracted file is empty: ", extracted, call. = FALSE)
  }
  extracted
}

read_prepared_tsv <- function(path) {
  validate_single_string(path, "path")
  if (!file.exists(path)) {
    stop("Prepared TSV file does not exist: ", path, call. = FALSE)
  }
  con <- gzfile(path, open = "rt")
  on.exit(close(con), add = TRUE)
  utils::read.delim(
    con,
    sep = "\t",
    header = TRUE,
    stringsAsFactors = FALSE,
    check.names = FALSE,
    quote = "",
    comment.char = "",
    na.strings = c("", "NA")
  )
}

null_if_na <- function(x) {
  if (is.na(x)) NULL else x
}

download_library_sources <- function(spec, url_cfg, source_dir) {
  patterns <- unname(unlist(url_cfg$patterns, use.names = FALSE))
  if (length(patterns) == 0L) {
    stop(
      "No file patterns configured for library '",
      spec$id,
      "'.",
      call. = FALSE
    )
  }
  local_files <- file.path(source_dir, basename(patterns))

  if (identical(spec$download_mode, "zenodo")) {
    if (is.null(url_cfg$doi) || !nzchar(url_cfg$doi)) {
      stop("Missing Zenodo DOI for library '", spec$id, "'.", call. = FALSE)
    }
    Map(
      f = function(pat, dest) {
        tima::get_last_version_from_zenodo(
          doi = url_cfg$doi,
          pattern = pat,
          path = dest
        )
      },
      patterns,
      local_files
    )
  } else {
    if (is.null(url_cfg$url) || is.null(url_cfg$version)) {
      stop(
        "Missing URL or version configuration for library '",
        spec$id,
        "'.",
        call. = FALSE
      )
    }
    remote_urls <- paste(url_cfg$url, url_cfg$version, patterns, sep = "/")
    Map(
      f = function(remote, dest) {
        tima::get_file(url = remote, export = dest)
      },
      remote_urls,
      local_files
    )
  }

  if (identical(spec$archive_type, "gzip")) {
    return(vapply(local_files, decompress_gzip_file, character(1)))
  }
  if (identical(spec$archive_type, "zip")) {
    return(vapply(
      local_files,
      extract_zip_member,
      character(1),
      member_pattern = spec$zip_member_pattern,
      exdir = source_dir
    ))
  }
  local_files
}

#' Download and prepare a spectral library via tima
#'
#' Fetches upstream raw spectral files configured in `paths.yaml` for a given
#' library identifier, unpacks compressed archives when required, and invokes
#' `tima::prepare_libraries_spectra()` with the library's standardized metadata
#' column mappings.
#'
#' @param library Character scalar identifying a library in
#'   [library_registry()].
#' @param source_dir Directory where downloaded raw files are stored.
#' @param paths_file Optional path to a `paths.yaml` configuration file.
#' @param log_file Optional file path for `logger` output.
#'
#' @return The return value of `tima::prepare_libraries_spectra()`, invisibly.
#'
#' @examples
#' \dontrun{
#' prepare_spectral_library("multims2")
#' }
#'
#' @export
prepare_spectral_library <- function(
  library,
  source_dir = file.path("data", "source"),
  paths_file = NULL,
  log_file = NULL
) {
  spec <- get_library_spec(library)
  validate_single_string(source_dir, "source_dir")
  if (!is.null(log_file)) {
    configure_library_logger(log_file)
  }

  cfg <- read_library_paths(paths_file)
  url_cfg <- cfg$urls[[spec$yaml_key]]
  if (is.null(url_cfg)) {
    stop(
      "Missing URL configuration key '",
      spec$yaml_key,
      "' in paths configuration.",
      call. = FALSE
    )
  }

  if (!dir.exists(source_dir)) {
    dir.create(source_dir, recursive = TRUE, showWarnings = FALSE)
  }

  start_time <- Sys.time()
  logger::log_info(sprintf("Preparing spectral library: %s", spec$id))

  input_files <- download_library_sources(
    spec = spec,
    url_cfg = url_cfg,
    source_dir = source_dir
  )

  res <- tima::prepare_libraries_spectra(
    input = input_files,
    nam_lib = spec$nam_lib,
    col_ad = null_if_na(spec$col_ad),
    col_ce = null_if_na(spec$col_ce),
    col_ci = null_if_na(spec$col_ci),
    col_in = null_if_na(spec$col_in),
    col_io = null_if_na(spec$col_io),
    col_ik = null_if_na(spec$col_ik),
    col_il = null_if_na(spec$col_il),
    col_na = null_if_na(spec$col_na),
    col_po = null_if_na(spec$col_po),
    col_sm = null_if_na(spec$col_sm),
    col_sn = null_if_na(spec$col_sn),
    col_si = null_if_na(spec$col_si),
    col_sp = null_if_na(spec$col_sp),
    col_sy = null_if_na(spec$col_sy)
  )

  elapsed <- format(Sys.time() - start_time)
  logger::log_success(sprintf("Prepared %s in %s", spec$id, elapsed))
  invisible(res)
}

save_named_object_rda <- function(obj, obj_name, out_file, compress) {
  save_env <- new.env(parent = emptyenv())
  save_env[[obj_name]] <- obj
  save(
    list = obj_name,
    file = out_file,
    envir = save_env,
    compress = compress
  )
  invisible(out_file)
}

#' Export prepared spectral library intermediates to package `.rda` files
#'
#' Reads polarity-split `Spectra` `.rds` files and the prepared structure TSV
#' produced by `tima::prepare_libraries_spectra()`, optionally harmonizes and
#' validates each spectral `data.frame`, and writes `<prefix>_pos.rda`,
#' `<prefix>_neg.rda`, and `<prefix>_prepared.rda`.
#'
#' @param library Character scalar identifying a library in
#'   [library_registry()].
#' @param interim_dir Directory containing `spectra/exp/` and `sop/` interim
#'   outputs.
#' @param out_dir Destination directory for `.rda` files.
#' @param harmonize Logical scalar (`TRUE` by default). When `TRUE`, runs
#'   [harmonize_spectra_df()] on each polarity table before saving.
#' @param validate Logical scalar (`TRUE` by default). When `TRUE`, runs
#'   [validate_spectra_df()] with `check_metadata = TRUE` before saving.
#' @param compress Compression method passed to [base::save()] (`"gzip"`,
#'   `"bzip2"`, or `"xz"`).
#'
#' @return A named character vector of written `.rda` file paths (`pos`, `neg`,
#'   `prepared`), invisibly.
#'
#' @examples
#' \dontrun{
#' export_library_rda("multims2")
#' }
#'
#' @export
export_library_rda <- function(
  library,
  interim_dir = file.path("data", "interim", "libraries"),
  out_dir = "data",
  harmonize = TRUE,
  validate = TRUE,
  compress = "gzip"
) {
  spec <- get_library_spec(library)
  validate_single_string(interim_dir, "interim_dir")
  validate_single_string(out_dir, "out_dir")
  validate_single_flag(harmonize, "harmonize")
  validate_single_flag(validate, "validate")
  validate_single_string(compress, "compress")
  if (!compress %in% c("gzip", "bzip2", "xz")) {
    stop(
      "compress must be one of 'gzip', 'bzip2', or 'xz'.",
      call. = FALSE
    )
  }

  in_files <- c(
    pos = file.path(
      interim_dir,
      "spectra",
      "exp",
      paste0(spec$nam_lib, "_pos.rds")
    ),
    neg = file.path(
      interim_dir,
      "spectra",
      "exp",
      paste0(spec$nam_lib, "_neg.rds")
    ),
    prepared = file.path(
      interim_dir,
      "sop",
      paste0(spec$nam_lib, "_prepared.tsv.gz")
    )
  )
  missing_in <- in_files[!file.exists(in_files)]
  if (length(missing_in) > 0L) {
    stop(
      "Missing interim file(s) for '",
      spec$id,
      "': ",
      paste(missing_in, collapse = ", "),
      call. = FALSE
    )
  }

  if (!dir.exists(out_dir)) {
    dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  }

  out_files <- c(
    pos = file.path(out_dir, paste0(spec$dataset_prefix, "_pos.rda")),
    neg = file.path(out_dir, paste0(spec$dataset_prefix, "_neg.rda")),
    prepared = file.path(out_dir, paste0(spec$dataset_prefix, "_prepared.rda"))
  )

  for (pol in c("pos", "neg")) {
    sp <- readRDS(in_files[[pol]])
    df <- spectra_to_df(sp)
    rm(sp)
    if (isTRUE(harmonize)) {
      df <- harmonize_spectra_df(df, polarity = pol, library = spec$nam_lib)
    }
    if (isTRUE(validate)) {
      validate_spectra_df(df, check_metadata = TRUE)
    }
    obj_name <- paste0(spec$dataset_prefix, "_", pol)
    save_named_object_rda(
      obj = df,
      obj_name = obj_name,
      out_file = out_files[[pol]],
      compress = compress
    )
    rm(df)
  }

  prepared_df <- read_prepared_tsv(in_files[["prepared"]])
  req_sop <- c(
    "structure_smiles",
    "structure_smiles_no_stereo",
    "organism_name"
  )
  missing_sop <- setdiff(req_sop, names(prepared_df))
  if (length(missing_sop) > 0L) {
    stop(
      "Prepared SOP table for '",
      spec$id,
      "' is missing column(s): ",
      paste(missing_sop, collapse = ", "),
      call. = FALSE
    )
  }
  save_named_object_rda(
    obj = prepared_df,
    obj_name = paste0(spec$dataset_prefix, "_prepared"),
    out_file = out_files[["prepared"]],
    compress = compress
  )

  invisible(out_files)
}
