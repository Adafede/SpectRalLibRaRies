null_if_na <- function(x) {
  if (is.na(x)) NULL else x
}

download_library_sources <- function(spec, url_cfg, source_dir) {
  raw_patterns <- unlist(url_cfg$patterns, use.names = FALSE)
  if (length(raw_patterns) == 0L) {
    stop(
      "No file patterns configured for library '",
      spec$id,
      "'.",
      call. = FALSE
    )
  }
  if (
    !is.character(raw_patterns) ||
      anyNA(raw_patterns) ||
      !all(nzchar(trimws(raw_patterns)))
  ) {
    stop(
      "Invalid file patterns configured for library '",
      spec$id,
      "'.",
      call. = FALSE
    )
  }
  patterns <- trimws(unname(raw_patterns))
  base_names <- basename(patterns)
  if (anyDuplicated(base_names) > 0L) {
    stop(
      "Duplicate destination filename(s) in patterns for library '",
      spec$id,
      "'.",
      call. = FALSE
    )
  }
  local_files <- file.path(source_dir, base_names)

  is_cfg_str <- function(v) {
    is.character(v) && length(v) == 1L && !is.na(v) && nzchar(trimws(v))
  }
  if (!spec$download_mode %in% c("zenodo", "url")) {
    stop(
      "Unsupported download_mode '",
      spec$download_mode,
      "' for library '",
      spec$id,
      "'.",
      call. = FALSE
    )
  }
  if (!spec$archive_type %in% c("gzip", "zip", "none")) {
    stop(
      "Unsupported archive_type '",
      spec$archive_type,
      "' for library '",
      spec$id,
      "'.",
      call. = FALSE
    )
  }
  if (
    identical(spec$archive_type, "zip") && !is_cfg_str(spec$zip_member_pattern)
  ) {
    stop(
      "Missing zip_member_pattern for library '",
      spec$id,
      "'.",
      call. = FALSE
    )
  }

  switch(
    spec$download_mode,
    zenodo = {
      if (!is_cfg_str(url_cfg$doi)) {
        stop("Missing Zenodo DOI for library '", spec$id, "'.", call. = FALSE)
      }
      doi <- trimws(url_cfg$doi)
      for (i in seq_along(patterns)) {
        tima::get_last_version_from_zenodo(
          doi = doi,
          pattern = patterns[[i]],
          path = local_files[[i]]
        )
      }
    },
    url = {
      if (!is_cfg_str(url_cfg$url) || !is_cfg_str(url_cfg$version)) {
        stop(
          "Missing URL or version configuration for library '",
          spec$id,
          "'.",
          call. = FALSE
        )
      }
      trim_slashes <- function(s) gsub("^/+|/+$", "", trimws(s))
      base_url <- sub("/+$", "", trimws(url_cfg$url))
      ver <- trim_slashes(url_cfg$version)
      for (i in seq_along(patterns)) {
        remote <- paste(base_url, ver, trim_slashes(patterns[[i]]), sep = "/")
        tima::get_file(url = remote, export = local_files[[i]])
      }
    }
  )

  switch(
    spec$archive_type,
    gzip = unname(vapply(local_files, decompress_gzip_file, character(1))),
    zip = unname(vapply(
      local_files,
      extract_zip_member,
      character(1),
      member_pattern = spec$zip_member_pattern,
      exdir = source_dir
    )),
    none = {
      dl_sizes <- file.info(local_files)$size
      missing_dl <- !file.exists(local_files) |
        is.na(dl_sizes) |
        dl_sizes <= 0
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
  )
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
#' @param log_file Optional file path for `logger` output, or `"auto"` to write
#'   to `file.path(logs_dir, spec$log_file)` using the filename registered in
#'   [library_registry()]. Any active logger appender is restored automatically
#'   on exit.
#' @param logs_dir Directory used when `log_file = "auto"` (`"logs"` by
#'   default).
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
  log_file = NULL,
  logs_dir = "logs"
) {
  spec <- get_library_spec(library)
  validate_single_string(source_dir, "source_dir")
  if (!is.null(log_file)) {
    validate_single_string(log_file, "log_file")
    if (identical(log_file, "auto")) {
      validate_single_string(logs_dir, "logs_dir")
      log_file <- file.path(logs_dir, spec$log_file)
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

  if (!is.null(log_file)) {
    old_appender <- configure_library_logger(log_file)
    if (is.function(old_appender)) {
      on.exit(logger::log_appender(old_appender), add = TRUE)
    }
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

validate_prepared_sop_df <- function(prepared_df, lib_id) {
  req_sop <- c(
    "structure_smiles",
    "structure_smiles_no_stereo",
    "organism_name"
  )
  missing_sop <- setdiff(req_sop, names(prepared_df))
  if (length(missing_sop) > 0L) {
    stop(
      "Prepared SOP table for '",
      lib_id,
      "' is missing column(s): ",
      paste(missing_sop, collapse = ", "),
      call. = FALSE
    )
  }
  if (nrow(prepared_df) == 0L) {
    stop(
      "Prepared SOP table for '",
      lib_id,
      "' must contain at least one row.",
      call. = FALSE
    )
  }
  if (
    !is.character(prepared_df$structure_smiles) ||
      anyNA(prepared_df$structure_smiles) ||
      !all(nzchar(trimws(prepared_df$structure_smiles)))
  ) {
    stop(
      "Column 'structure_smiles' in prepared SOP table for '",
      lib_id,
      "' must contain non-empty character values.",
      call. = FALSE
    )
  }
  invisible(prepared_df)
}

stage_library_rda <- function(
  spec,
  in_files,
  out_dir,
  harmonize,
  validate,
  compress
) {
  prepared_df <- read_prepared_tsv(in_files[["prepared"]])
  validate_prepared_sop_df(prepared_df, spec$id)

  if (!dir.exists(out_dir)) {
    dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  }

  staged <- character()
  ok <- FALSE
  on.exit(
    if (!ok) {
      unlink(staged[file.exists(staged)])
    },
    add = TRUE
  )

  tmp_prep <- tempfile(pattern = ".tmp_prepared_", tmpdir = out_dir)
  staged[["prepared"]] <- tmp_prep
  save_named_object_rda(
    obj = prepared_df,
    obj_name = paste0(spec$dataset_prefix, "_prepared"),
    out_file = tmp_prep,
    compress = compress
  )
  rm(prepared_df)
  gc(FALSE)

  for (pol in c("pos", "neg")) {
    sp <- readRDS(in_files[[pol]])
    df <- spectra_to_df(sp)
    rm(sp)
    df <- process_spectra_df(
      df = df,
      polarity = pol,
      library_name = spec$nam_lib,
      harmonize = harmonize,
      validate = validate
    )$df
    tmp_out <- tempfile(pattern = paste0(".tmp_", pol, "_"), tmpdir = out_dir)
    staged[[pol]] <- tmp_out
    save_named_object_rda(
      obj = df,
      obj_name = paste0(spec$dataset_prefix, "_", pol),
      out_file = tmp_out,
      compress = compress
    )
    rm(df)
    gc(FALSE)
  }

  ok <- TRUE
  staged[c("pos", "neg", "prepared")]
}

commit_staged_files <- function(staged, out_files, out_dir) {
  backups <- character()
  created <- character()
  committed <- FALSE
  on.exit(
    {
      if (committed) {
        unlink(backups[file.exists(backups)])
      } else {
        unlink(staged[file.exists(staged)])
        unlink(created[file.exists(created)])
        for (target in names(backups)) {
          bak <- backups[[target]]
          if (file.exists(bak)) {
            if (file.exists(target)) {
              unlink(target)
            }
            if (!isTRUE(file.rename(bak, target))) {
              warning(
                "Failed to restore backup '",
                bak,
                "' to '",
                target,
                "'. Backup preserved on disk.",
                call. = FALSE
              )
            }
          }
        }
      }
    },
    add = TRUE
  )

  for (nm in c("pos", "neg", "prepared")) {
    target <- out_files[[nm]]
    if (file.exists(target)) {
      bak <- tempfile(pattern = paste0(".bak_", nm, "_"), tmpdir = out_dir)
      if (!isTRUE(file.rename(target, bak))) {
        stop("Failed to back up existing file: ", target, call. = FALSE)
      }
      backups[[target]] <- bak
    }
    if (!isTRUE(file.rename(staged[[nm]], target))) {
      stop("Failed to move output file into place: ", target, call. = FALSE)
    }
    if (!target %in% names(backups)) {
      created <- c(created, target)
    }
  }
  committed <- TRUE
  invisible(out_files)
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

  out_files <- c(
    pos = file.path(out_dir, paste0(spec$dataset_prefix, "_pos.rda")),
    neg = file.path(out_dir, paste0(spec$dataset_prefix, "_neg.rda")),
    prepared = file.path(out_dir, paste0(spec$dataset_prefix, "_prepared.rda"))
  )

  staged <- stage_library_rda(
    spec = spec,
    in_files = in_files,
    out_dir = out_dir,
    harmonize = harmonize,
    validate = validate,
    compress = compress
  )

  commit_staged_files(staged = staged, out_files = out_files, out_dir = out_dir)
  invisible(out_files)
}
