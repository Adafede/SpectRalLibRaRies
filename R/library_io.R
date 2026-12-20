configure_library_logger <- function(log_file = NULL) {
  if (is.null(log_file)) {
    return(invisible(NULL))
  }
  validate_single_string(log_file, "log_file")
  log_dir <- dirname(log_file)
  if (!dir.exists(log_dir)) {
    dir.create(log_dir, recursive = TRUE, showWarnings = FALSE)
  }
  old_appender <- logger::log_appender(logger::appender_file(log_file))
  invisible(old_appender)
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

  raw_con <- file(src, open = "rb")
  magic <- tryCatch(
    readBin(raw_con, what = "raw", n = 2L),
    finally = close(raw_con)
  )
  if (!identical(magic, as.raw(c(0x1f, 0x8b)))) {
    stop("Source file is not a valid gzip archive: ", src, call. = FALSE)
  }

  dest_dir <- dirname(dest)
  if (!dir.exists(dest_dir)) {
    dir.create(dest_dir, recursive = TRUE, showWarnings = FALSE)
  }
  tmp_dest <- tempfile(pattern = ".tmp_gz_", tmpdir = dest_dir)
  renamed <- FALSE
  in_open <- FALSE
  out_open <- FALSE
  on.exit(
    {
      if (out_open) {
        close(out_con)
      }
      if (in_open) {
        close(in_con)
      }
      if (!renamed && file.exists(tmp_dest)) {
        unlink(tmp_dest)
      }
    },
    add = TRUE
  )

  in_con <- gzfile(src, open = "rb")
  in_open <- TRUE
  out_con <- file(tmp_dest, open = "wb")
  out_open <- TRUE

  repeat {
    chunk <- readBin(in_con, what = "raw", n = 65536L)
    if (length(chunk) == 0L) {
      break
    }
    writeBin(chunk, out_con)
  }

  close(out_con)
  out_open <- FALSE
  close(in_con)
  in_open <- FALSE

  if (!file.exists(tmp_dest) || file.info(tmp_dest)$size <= 0) {
    stop("Decompressed output file is empty: ", dest, call. = FALSE)
  }
  if (!isTRUE(file.rename(tmp_dest, dest))) {
    stop("Failed to move decompressed file into place: ", dest, call. = FALSE)
  }
  renamed <- TRUE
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

  if (
    grepl("(^|[\\\\/])\\.\\.([\\\\/]|$)", matches, perl = TRUE) ||
      grepl("^([\\\\/]|[A-Za-z]:)", matches, perl = TRUE) ||
      grepl("[\\\\/]$", matches, perl = TRUE)
  ) {
    stop(
      "Unsafe archive entry path '",
      matches,
      "' in ",
      zip_path,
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
    unlink(extracted)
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
    colClasses = "character",
    stringsAsFactors = FALSE,
    check.names = FALSE,
    quote = "",
    comment.char = "",
    na.strings = c("", "NA")
  )
}

save_named_object_rda <- function(obj, obj_name, out_file, compress) {
  tmp_file <- tempfile(pattern = ".tmp_rda_", tmpdir = dirname(out_file))
  renamed <- FALSE
  on.exit(
    if (!renamed && file.exists(tmp_file)) {
      unlink(tmp_file)
    },
    add = TRUE
  )
  save_env <- new.env(parent = emptyenv())
  save_env[[obj_name]] <- obj
  save(
    list = obj_name,
    file = tmp_file,
    envir = save_env,
    compress = compress
  )
  if (!isTRUE(file.rename(tmp_file, out_file))) {
    stop("Failed to write output file: ", out_file, call. = FALSE)
  }
  renamed <- TRUE
  invisible(out_file)
}
