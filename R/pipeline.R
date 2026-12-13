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

  is_cfg_str <- function(v) {
    is.character(v) && length(v) == 1L && !is.na(v) && nzchar(trimws(v))
  }
  if (identical(spec$download_mode, "zenodo")) {
    if (!is_cfg_str(url_cfg$doi)) {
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
    if (!is_cfg_str(url_cfg$url) || !is_cfg_str(url_cfg$version)) {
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
    return(unname(vapply(local_files, decompress_gzip_file, character(1))))
  }
  if (identical(spec$archive_type, "zip")) {
    return(unname(vapply(
      local_files,
      extract_zip_member,
      character(1),
      member_pattern = spec$zip_member_pattern,
      exdir = source_dir
    )))
  }
  dl_sizes <- file.info(local_files)$size
  missing_dl <- !file.exists(local_files) | is.na(dl_sizes) | dl_sizes <= 0
  if (any(missing_dl)) {
    stop(
      "Downloaded file(s) missing or empty for '",
      spec$id,
      "': ",
      paste(local_files[missing_dl], collapse = ", "),
      call. = FALSE
    )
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
#' @inheritParams load_spectral_library
#' @param source_dir Directory where downloaded raw files are stored.
#' @param paths_file Optional path to a `paths.yaml` configuration file.
#' @param log_file Optional file path for `logger` output. Any active logger
#'   appender is restored automatically on exit.
#'
#' @return The return value of `tima::prepare_libraries_spectra()`, invisibly.
#'
#' @seealso [export_library_rda()], [library_registry()], [read_library_paths()]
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
    old_appender <- configure_library_logger(log_file)
    if (is.function(old_appender)) {
      on.exit(logger::log_appender(old_appender), add = TRUE)
    }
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

#' Export prepared spectral library intermediates to package `.rda` files
#'
#' Reads polarity-split `Spectra` `.rds` files and the prepared structure TSV
#' produced by `tima::prepare_libraries_spectra()`, optionally harmonizes and
#' validates each spectral `data.frame`, and writes `<prefix>_pos.rda`,
#' `<prefix>_neg.rda`, and `<prefix>_prepared.rda`.
#'
#' @inheritParams load_spectral_library
#' @param interim_dir Directory containing `spectra/exp/` and `sop/` interim
#'   outputs.
#' @param out_dir Destination directory for `.rda` files.
#' @param harmonize Logical scalar (`TRUE` by default). When `TRUE`, runs
#'   [harmonize_spectra_df()] on each polarity table before saving.
#' @param validate Logical scalar (`TRUE` by default). When `TRUE`, runs
#'   [validate_spectra_df()] with `check_metadata = TRUE` before saving.
#' @param compress Compression method passed to [base::save()] (`"gzip"`,
#'   `"bzip2"`, or `"xz"`).
#' @param interim_prefix Optional character scalar overriding the filename
#'   prefix used under `interim_dir` (defaults to `spec$nam_lib`, useful for
#'   versioned interim outputs such as `"gnps_11566051"` or
#'   `"massbank_202510"`).
#'
#' @return A named character vector of written `.rda` file paths (`pos`, `neg`,
#'   `prepared`), invisibly.
#'
#' @seealso [prepare_spectral_library()], [harmonize_spectra_df()],
#'   [validate_spectra_df()]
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
  compress = "gzip",
  interim_prefix = NULL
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

  if (is.null(interim_prefix)) {
    in_prefix <- spec$nam_lib
  } else {
    validate_single_string(interim_prefix, "interim_prefix")
    in_prefix <- interim_prefix
  }

  in_files <- c(
    pos = file.path(
      interim_dir,
      "spectra",
      "exp",
      paste0(in_prefix, "_pos.rds")
    ),
    neg = file.path(
      interim_dir,
      "spectra",
      "exp",
      paste0(in_prefix, "_neg.rds")
    ),
    prepared = file.path(
      interim_dir,
      "sop",
      paste0(in_prefix, "_prepared.tsv.gz")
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
      if (isTRUE(harmonize)) {
        validate_metadata_columns(df)
      } else {
        validate_spectra_df(df, check_metadata = TRUE)
      }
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

  save_named_object_rda(
    obj = prepared_df,
    obj_name = paste0(spec$dataset_prefix, "_prepared"),
    out_file = out_files[["prepared"]],
    compress = compress
  )

  invisible(out_files)
}
