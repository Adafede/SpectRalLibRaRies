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

normalize_synonyms_column <- function(x) {
  if (is.list(x)) {
    return(vapply(
      x,
      function(el) {
        if (is.null(el) || length(el) == 0L) {
          return(NA_character_)
        }
        vals <- clean_character_metadata(as.character(el))
        vals <- unique(vals[!is.na(vals)])
        if (length(vals) == 0L) {
          NA_character_
        } else {
          paste(vals, collapse = "; ")
        }
      },
      character(1)
    ))
  }
  if (is.character(x)) {
    return(clean_character_metadata(x))
  }
  x
}

apply_polarity_metadata <- function(cols, polarity, n_rows) {
  if (is.null(polarity)) {
    if (all(c("polarity", "precursorCharge") %in% names(cols))) {
      validate_polarity_charge(cols$polarity, cols$precursorCharge)
    }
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
    chg_raw <- cols$precursorCharge
    if (!is.numeric(chg_raw) && !all(is.na(chg_raw))) {
      stop("Column 'precursorCharge' must be numeric.", call. = FALSE)
    }
    chg_num <- as.numeric(chg_raw)
    if (is_pos && any(!is.na(chg_num) & (!is.finite(chg_num) | chg_num <= 0))) {
      stop(
        "Inconsistent 'precursorCharge' for positive polarity: expected ",
        "positive charges.",
        call. = FALSE
      )
    }
    if (
      !is_pos && any(!is.na(chg_num) & (!is.finite(chg_num) | chg_num >= 0))
    ) {
      stop(
        "Inconsistent 'precursorCharge' for negative polarity: expected ",
        "negative charges.",
        call. = FALSE
      )
    }
    chg <- as.integer(chg_num)
    chg[is.na(chg)] <- charge_int
    cols$precursorCharge <- chg
  } else {
    cols$precursorCharge <- rep.int(charge_int, n_rows)
  }
  cols
}

#' Harmonize metadata in a portable spectral data.frame
#'
#' Normalizes whitespace and sentinel missing strings across standard metadata
#' columns, synchronizes `precursor_mz` and `precursorMz`, uppercases
#' `inchikey` values, backfills `inchikey_connectivity_layer` when present, and
#' optionally assigns standardized `polarity`, `precursorCharge`, `library`,
#' and collapsed `synonyms` values.
#'
#' @param df A `data.frame` with `mz` and `intensity` list columns.
#' @param polarity Optional single character string (`"pos"`, `"positive"`,
#'   `"neg"`, or `"negative"`, case-insensitive) used to populate `polarity`
#'   (`1L`/`0L`) and backfill missing `precursorCharge` (`1L`/`-1L`).
#' @param library Optional single non-empty character string naming the source
#'   library.
#' @param collapse_synonyms Logical scalar (`FALSE` by default). When `TRUE`,
#'   normalizes `synonyms` (including list columns such as from MassBank) into a
#'   semicolon-delimited character vector (`"; "` separator).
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
harmonize_spectra_df <- function(
  df,
  polarity = NULL,
  library = NULL,
  collapse_synonyms = FALSE
) {
  validate_spectra_df(df, check_metadata = FALSE)
  if (!is.null(library)) {
    validate_single_string(library, "library")
  }
  validate_single_flag(collapse_synonyms, "collapse_synonyms")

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

  if (isTRUE(collapse_synonyms) && "synonyms" %in% names(cols)) {
    cols$synonyms <- normalize_synonyms_column(cols$synonyms)
  }

  if (!is.null(library)) {
    cols$library <- rep.int(trimws(library), n_rows)
  }

  attr(cols, "row.names") <- .set_row_names(n_rows)
  class(cols) <- "data.frame"
  cols
}
