validate_single_flag <- function(x, name) {
  if (!is.logical(x) || length(x) != 1L || is.na(x)) {
    stop(name, " must be a single non-NA logical value.", call. = FALSE)
  }
  invisible(x)
}

validate_single_string <- function(x, name) {
  if (!is.character(x) || length(x) != 1L || is.na(x) || !nzchar(trimws(x))) {
    stop(name, " must be a single non-empty character string.", call. = FALSE)
  }
  invisible(x)
}

validate_numeric_peaks <- function(col, col_name) {
  if (!is.list(col)) {
    stop("Column '", col_name, "' must be a list column.", call. = FALSE)
  }
  if (length(col) == 0L) {
    return(invisible(col))
  }
  is_num <- vapply(col, is.numeric, logical(1))
  if (!all(is_num)) {
    stop(
      "All entries in '",
      col_name,
      "' must be numeric vectors.",
      call. = FALSE
    )
  }
  vals <- unlist(col, use.names = FALSE)
  if (length(vals) > 0L && (!all(is.finite(vals)) || any(vals < 0))) {
    stop(
      "All values in '",
      col_name,
      "' must be finite and non-negative.",
      call. = FALSE
    )
  }
  invisible(col)
}

validate_metadata_columns <- function(df) {
  required_meta <- c("precursor_mz", "adduct", "inchikey", "collision_energy")
  missing_meta <- setdiff(required_meta, names(df))
  if (length(missing_meta) > 0L) {
    stop(
      "Missing required metadata column(s): ",
      paste(missing_meta, collapse = ", "),
      call. = FALSE
    )
  }
  if (!any(c("polarity", "precursorCharge") %in% names(df))) {
    stop(
      "Metadata must include at least one of 'polarity' or 'precursorCharge'.",
      call. = FALSE
    )
  }

  pmz <- df$precursor_mz
  if (!is.numeric(pmz)) {
    stop("Column 'precursor_mz' must be numeric.", call. = FALSE)
  }
  pmz_valid <- pmz[!is.na(pmz)]
  if (
    length(pmz_valid) > 0L &&
      (!all(is.finite(pmz_valid)) || any(pmz_valid <= 0))
  ) {
    stop(
      "Non-NA values in 'precursor_mz' must be finite and strictly positive.",
      call. = FALSE
    )
  }

  ik <- df$inchikey
  if (!is.character(ik)) {
    stop("Column 'inchikey' must be character.", call. = FALSE)
  }
  ik_valid <- ik[!is.na(ik)]
  if (
    length(ik_valid) > 0L &&
      !all(grepl("^[A-Z]{14}-[A-Z]{10}-[A-Z]$", ik_valid))
  ) {
    stop(
      "Non-NA values in 'inchikey' must match '^[A-Z]{14}-[A-Z]{10}-[A-Z]$'.",
      call. = FALSE
    )
  }

  ad <- df$adduct
  if (!is.character(ad)) {
    stop("Column 'adduct' must be character.", call. = FALSE)
  }
  ad_valid <- ad[!is.na(ad)]
  if (length(ad_valid) > 0L && !all(nzchar(trimws(ad_valid)))) {
    stop("Non-NA values in 'adduct' must be non-empty strings.", call. = FALSE)
  }

  ce <- df$collision_energy
  if (is.numeric(ce)) {
    ce_valid <- ce[!is.na(ce)]
    if (
      length(ce_valid) > 0L && (!all(is.finite(ce_valid)) || any(ce_valid < 0))
    ) {
      stop(
        "Non-NA numeric values in 'collision_energy' must be finite and >= 0.",
        call. = FALSE
      )
    }
  } else if (is.character(ce)) {
    ce_valid <- ce[!is.na(ce)]
    if (length(ce_valid) > 0L && !all(nzchar(trimws(ce_valid)))) {
      stop(
        "Non-NA character values in 'collision_energy' must be non-empty.",
        call. = FALSE
      )
    }
  } else {
    stop(
      "Column 'collision_energy' must be character or numeric.",
      call. = FALSE
    )
  }

  if ("polarity" %in% names(df)) {
    pol <- df$polarity
    pol_valid <- pol[!is.na(pol)]
    if (length(pol_valid) > 0L) {
      if (is.numeric(pol_valid)) {
        if (!all(pol_valid %in% c(-1, 0, 1))) {
          stop(
            "Numeric values in 'polarity' must be in {-1, 0, 1}.",
            call. = FALSE
          )
        }
      } else if (is.character(pol_valid)) {
        if (
          !all(grepl(
            "^(pos|neg|positive|negative)$",
            pol_valid,
            ignore.case = TRUE
          ))
        ) {
          stop(
            "Character values in 'polarity' must be positive/negative.",
            call. = FALSE
          )
        }
      } else {
        stop(
          "Column 'polarity' must be numeric, integer, or character.",
          call. = FALSE
        )
      }
    }
  }

  if ("precursorCharge" %in% names(df)) {
    chg <- df$precursorCharge
    if (!is.numeric(chg)) {
      stop(
        "Column 'precursorCharge' must be numeric or integer.",
        call. = FALSE
      )
    }
    chg_valid <- chg[!is.na(chg)]
    if (
      length(chg_valid) > 0L &&
        (!all(is.finite(chg_valid)) || any(chg_valid == 0))
    ) {
      stop(
        "Non-NA values in 'precursorCharge' must be finite and non-zero.",
        call. = FALSE
      )
    }
  }

  invisible(df)
}

clean_character_metadata <- function(x) {
  trimmed <- trimws(x)
  is_missing <- !is.na(trimmed) &
    (!nzchar(trimmed) | trimmed %in% c("NA", "N/A", "null", "NULL"))
  trimmed[is_missing] <- NA_character_
  trimmed
}

sync_precursor_mz <- function(cols) {
  has_snake <- "precursor_mz" %in% names(cols)
  has_camel <- "precursorMz" %in% names(cols)
  if (!has_snake && !has_camel) {
    return(cols)
  }
  if (has_snake && !is.numeric(cols$precursor_mz)) {
    stop("Column 'precursor_mz' must be numeric.", call. = FALSE)
  }
  if (has_camel && !is.numeric(cols$precursorMz)) {
    stop("Column 'precursorMz' must be numeric.", call. = FALSE)
  }
  if (has_snake && has_camel) {
    na_snake <- is.na(cols$precursor_mz)
    cols$precursor_mz[na_snake] <- cols$precursorMz[na_snake]
    na_camel <- is.na(cols$precursorMz)
    cols$precursorMz[na_camel] <- cols$precursor_mz[na_camel]
  } else if (has_snake) {
    cols$precursorMz <- cols$precursor_mz
  } else {
    cols$precursor_mz <- cols$precursorMz
  }
  cols
}

normalize_inchikey_columns <- function(cols) {
  if (!("inchikey" %in% names(cols)) || !is.character(cols$inchikey)) {
    return(cols)
  }
  ik <- toupper(cols$inchikey)
  cols$inchikey <- ik
  if (
    "inchikey_connectivity_layer" %in%
      names(cols) &&
      is.character(cols$inchikey_connectivity_layer)
  ) {
    conn <- toupper(cols$inchikey_connectivity_layer)
    need_conn <- is.na(conn) &
      !is.na(ik) &
      grepl("^[A-Z]{14}-[A-Z]{10}-[A-Z]$", ik)
    conn[need_conn] <- substr(ik[need_conn], 1L, 14L)
    cols$inchikey_connectivity_layer <- conn
  }
  cols
}

apply_polarity_metadata <- function(cols, polarity, n_rows) {
  if (is.null(polarity)) {
    return(cols)
  }
  validate_single_string(polarity, "polarity")
  pol_norm <- tolower(trimws(polarity))
  if (!pol_norm %in% c("pos", "positive", "neg", "negative")) {
    stop(
      "polarity must be one of 'pos', 'positive', 'neg', or 'negative'.",
      call. = FALSE
    )
  }
  is_pos <- pol_norm %in% c("pos", "positive")
  pol_int <- if (is_pos) 1L else 0L
  charge_int <- if (is_pos) 1L else -1L
  cols$polarity <- rep.int(pol_int, n_rows)
  if ("precursorCharge" %in% names(cols)) {
    chg <- as.integer(cols$precursorCharge)
    chg[is.na(chg)] <- charge_int
    cols$precursorCharge <- chg
  } else {
    cols$precursorCharge <- rep.int(charge_int, n_rows)
  }
  cols
}

#' Validate a portable spectral library data.frame
#'
#' Checks structural integrity of peak list columns (`mz` and `intensity`) and,
#' optionally, harmonized spectral metadata columns (`precursor_mz`, `adduct`,
#' `inchikey`, `collision_energy`, and `polarity` or `precursorCharge`).
#'
#' @param df A `data.frame` containing spectral data with `mz` and `intensity`
#'   list columns.
#' @param check_metadata Logical scalar (`FALSE` by default). When `TRUE`,
#'   also validates core metadata column presence, types, and formats.
#'
#' @return The input `df`, invisibly, when all checks pass. Signals an error
#'   otherwise.
#'
#' @examples
#' df <- data.frame(
#'   precursor_mz = 195.0877,
#'   adduct = "[M+H]+",
#'   inchikey = "RYYVLZVUVIJVGH-UHFFFAOYSA-N",
#'   collision_energy = "20 V",
#'   polarity = 1L,
#'   stringsAsFactors = FALSE
#' )
#' df$mz <- list(c(110.071, 138.066, 195.088))
#' df$intensity <- list(c(40, 100, 80))
#' validate_spectra_df(df, check_metadata = TRUE)
#'
#' @export
validate_spectra_df <- function(df, check_metadata = FALSE) {
  if (!is.data.frame(df)) {
    stop("df must be a data.frame.", call. = FALSE)
  }
  validate_single_flag(check_metadata, "check_metadata")

  missing_peaks <- setdiff(c("mz", "intensity"), names(df))
  if (length(missing_peaks) > 0L) {
    stop(
      "Missing required peak column(s): ",
      paste(missing_peaks, collapse = ", "),
      call. = FALSE
    )
  }

  validate_numeric_peaks(df$mz, "mz")
  validate_numeric_peaks(df$intensity, "intensity")

  if (!identical(lengths(df$mz), lengths(df$intensity))) {
    stop(
      "Columns 'mz' and 'intensity' must have equal lengths for every row.",
      call. = FALSE
    )
  }

  if (isTRUE(check_metadata)) {
    validate_metadata_columns(df)
  }

  invisible(df)
}

#' Harmonize metadata in a portable spectral data.frame
#'
#' Normalizes whitespace and sentinel missing strings across standard metadata
#' columns, synchronizes `precursor_mz` and `precursorMz`, uppercases
#' `inchikey` values, backfills `inchikey_connectivity_layer` when present, and
#' optionally assigns standardized `polarity`, `precursorCharge`, and `library`
#' values.
#'
#' @param df A `data.frame` with `mz` and `intensity` list columns.
#' @param polarity Optional single character string (`"pos"`, `"positive"`,
#'   `"neg"`, or `"negative"`, case-insensitive) used to populate `polarity`
#'   (`1L`/`0L`) and backfill missing `precursorCharge` (`1L`/`-1L`).
#' @param library Optional single non-empty character string naming the source
#'   library.
#'
#' @return A harmonized base `data.frame` with updated metadata columns.
#'
#' @examples
#' df <- data.frame(
#'   adduct = " [M+H]+ ",
#'   inchikey = "ryyvlzvuvijvgh-uhfffaoysa-n",
#'   collision_energy = " ",
#'   precursorMz = 195.0877,
#'   stringsAsFactors = FALSE
#' )
#' df$mz <- list(c(110.071, 138.066))
#' df$intensity <- list(c(40, 100))
#' harmonize_spectra_df(df, polarity = "pos", library = "example")
#'
#' @export
harmonize_spectra_df <- function(df, polarity = NULL, library = NULL) {
  validate_spectra_df(df, check_metadata = FALSE)
  if (!is.null(library)) {
    validate_single_string(library, "library")
  }

  n_rows <- nrow(df)
  cols <- as.list(df)
  char_cols <- intersect(
    c(
      "adduct",
      "collision_energy",
      "compound_id",
      "inchi",
      "inchi_no_stereo",
      "inchikey",
      "inchikey_connectivity_layer",
      "inchikey_no_stereo",
      "name",
      "smiles",
      "smiles_no_stereo",
      "spectrum_id",
      "splash",
      "library"
    ),
    names(cols)
  )
  for (nm in char_cols) {
    if (is.character(cols[[nm]])) {
      cols[[nm]] <- clean_character_metadata(cols[[nm]])
    }
  }

  cols <- sync_precursor_mz(cols)
  cols <- normalize_inchikey_columns(cols)
  cols <- apply_polarity_metadata(cols, polarity = polarity, n_rows = n_rows)

  if (!is.null(library)) {
    cols$library <- rep.int(trimws(library), n_rows)
  }

  attr(cols, "row.names") <- .set_row_names(n_rows)
  class(cols) <- "data.frame"
  cols
}

#' Convert Spectra object to portable data.frame
#'
#' Converts a `Spectra` object to a plain `data.frame` where metadata columns
#' are preserved and peak vectors (`mz` and `intensity`) are stored as list
#' columns.
#'
#' @param spectra A `Spectra` object.
#'
#' @return A `data.frame` with metadata columns plus `mz` and `intensity` as
#'   list columns (one entry per spectrum).
#'
#' @examples
#' df <- data.frame(
#'   compound_name = "Caffeine",
#'   precursor_mz = 195.0877,
#'   stringsAsFactors = FALSE
#' )
#' df$mz <- list(c(110.071, 138.066, 195.088))
#' df$intensity <- list(c(40, 100, 80))
#' sp <- df_to_spectra(df)
#' restored <- spectra_to_df(sp)
#' nrow(restored)
#'
#' @export
spectra_to_df <- function(spectra) {
  if (!inherits(spectra, "Spectra")) {
    stop("spectra must be a Spectra object.", call. = FALSE)
  }

  n_spec <- length(spectra)
  cols <- as.list(Spectra::spectraData(spectra))
  if (n_spec == 0L) {
    cols$mz <- list()
    cols$intensity <- list()
  } else {
    cols$mz <- as.list(Spectra::mz(spectra))
    cols$intensity <- as.list(Spectra::intensity(spectra))
  }

  attr(cols, "row.names") <- .set_row_names(n_spec)
  class(cols) <- "data.frame"
  cols
}

#' Convert data.frame back to Spectra object
#'
#' Reconstructs a `Spectra` object backed by `Spectra::MsBackendMemory()` from
#' a portable `data.frame` containing `mz` and `intensity` list columns along
#' with metadata columns.
#'
#' @param df A `data.frame` with metadata columns plus `mz` and `intensity` as
#'   list columns.
#' @param validate Logical scalar (`TRUE` by default). When `TRUE`, validates
#'   peak structure with [validate_spectra_df()] before constructing the
#'   `Spectra` object.
#'
#' @return A `Spectra` object.
#'
#' @examples
#' df <- data.frame(
#'   compound_name = "Caffeine",
#'   precursor_mz = 195.0877,
#'   stringsAsFactors = FALSE
#' )
#' df$mz <- list(c(110.071, 138.066, 195.088))
#' df$intensity <- list(c(40, 100, 80))
#' sp <- df_to_spectra(df)
#' length(sp)
#'
#' @export
df_to_spectra <- function(df, validate = TRUE) {
  validate_single_flag(validate, "validate")
  if (isTRUE(validate)) {
    validate_spectra_df(df, check_metadata = FALSE)
  } else if (!is.data.frame(df) || !all(c("mz", "intensity") %in% names(df))) {
    stop(
      "df must be a data.frame containing 'mz' and 'intensity' columns.",
      call. = FALSE
    )
  }

  backend <- Spectra::backendInitialize(Spectra::MsBackendMemory(), data = df)
  Spectra::Spectra(backend)
}
