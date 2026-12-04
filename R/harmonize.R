clean_character_metadata <- function(x) {
  trimmed <- trimws(x)
  is_missing <- !is.na(trimmed) &
    (!nzchar(trimmed) | trimmed %in% c("NA", "N/A", "null", "NULL"))
  trimmed[is_missing] <- NA_character_
  trimmed
}

sync_precursor_mz <- function(cols) {
  out <- cols
  has_snake <- "precursor_mz" %in% names(out)
  has_camel <- "precursorMz" %in% names(out)
  if (!has_snake && !has_camel) {
    return(out)
  }
  if (has_snake && !is.numeric(out$precursor_mz)) {
    stop("Column 'precursor_mz' must be numeric.", call. = FALSE)
  }
  if (has_camel && !is.numeric(out$precursorMz)) {
    stop("Column 'precursorMz' must be numeric.", call. = FALSE)
  }
  if (has_snake && has_camel) {
    na_snake <- is.na(out$precursor_mz)
    out$precursor_mz[na_snake] <- out$precursorMz[na_snake]
    na_camel <- is.na(out$precursorMz)
    out$precursorMz[na_camel] <- out$precursor_mz[na_camel]
  } else if (has_snake) {
    out$precursorMz <- out$precursor_mz
  } else {
    out$precursor_mz <- out$precursorMz
  }
  out
}

normalize_inchikey_columns <- function(cols) {
  out <- cols
  if (!("inchikey" %in% names(out)) || !is.character(out$inchikey)) {
    return(out)
  }
  ik <- toupper(out$inchikey)
  out$inchikey <- ik
  if (
    "inchikey_connectivity_layer" %in%
      names(out) &&
      is.character(out$inchikey_connectivity_layer)
  ) {
    conn <- toupper(out$inchikey_connectivity_layer)
    need_conn <- is.na(conn) &
      !is.na(ik) &
      grepl("^[A-Z]{14}-[A-Z]{10}-[A-Z]$", ik)
    conn[need_conn] <- substr(ik[need_conn], 1L, 14L)
    out$inchikey_connectivity_layer <- conn
  }
  out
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

normalize_precursor_charge <- function(chg_raw, is_pos, charge_int) {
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
  if (!is_pos && any(!is.na(chg_num) & (!is.finite(chg_num) | chg_num >= 0))) {
    stop(
      "Inconsistent 'precursorCharge' for negative polarity: expected ",
      "negative charges.",
      call. = FALSE
    )
  }
  chg <- as.integer(chg_num)
  chg[is.na(chg)] <- charge_int
  chg
}

apply_polarity_metadata <- function(cols, polarity, n_rows) {
  out <- cols
  if (is.null(polarity)) {
    if (all(c("polarity", "precursorCharge") %in% names(out))) {
      validate_polarity_charge(out$polarity, out$precursorCharge)
    }
    return(out)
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
  out$polarity <- rep.int(pol_int, n_rows)
  if ("precursorCharge" %in% names(out)) {
    out$precursorCharge <- normalize_precursor_charge(
      out$precursorCharge,
      is_pos = is_pos,
      charge_int = charge_int
    )
  } else {
    out$precursorCharge <- rep.int(charge_int, n_rows)
  }
  out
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
