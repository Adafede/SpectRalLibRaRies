clean_character_metadata <- function(x) {
  if (length(x) == 0L || (anyNA(x) && all(is.na(x)))) {
    return(x)
  }
  out <- x
  has_ws <- grepl("^[ \t\r\n]|[ \t\r\n]$", out, perl = TRUE)
  if (any(has_ws)) {
    out[has_ws] <- trimws(out[has_ws])
  }
  is_missing <- out %in% c("", "NA", "N/A", "null", "NULL")
  if (any(is_missing)) {
    out[is_missing] <- NA_character_
  }
  out
}

validate_pmz_finite <- function(x, col_name) {
  if (!is.numeric(x)) {
    stop("Column '", col_name, "' must be numeric.", call. = FALSE)
  }
  if (any(is.nan(x) | (!is.na(x) & !is.finite(x)))) {
    stop(
      "Column '",
      col_name,
      "' must not contain NaN or non-finite values.",
      call. = FALSE
    )
  }
  invisible(x)
}

sync_precursor_mz <- function(cols) {
  out <- cols
  has_snake <- "precursor_mz" %in% names(out)
  has_camel <- "precursorMz" %in% names(out)
  if (!has_snake && !has_camel) {
    return(out)
  }
  if (has_snake) {
    validate_pmz_finite(out$precursor_mz, "precursor_mz")
  }
  if (has_camel) {
    validate_pmz_finite(out$precursorMz, "precursorMz")
  }
  if (has_snake && has_camel) {
    pmz_s <- as.double(out$precursor_mz)
    pmz_c <- as.double(out$precursorMz)
    both_present <- !is.na(pmz_s) & !is.na(pmz_c)
    if (any(both_present)) {
      if (
        any(abs(pmz_s[both_present] - pmz_c[both_present]) > PRECURSOR_MZ_TOL)
      ) {
        stop(
          "Columns 'precursor_mz' and 'precursorMz' disagree.",
          call. = FALSE
        )
      }
      pmz_c[both_present] <- pmz_s[both_present]
    }
    na_snake <- is.na(pmz_s)
    pmz_s[na_snake] <- pmz_c[na_snake]
    na_camel <- is.na(pmz_c)
    pmz_c[na_camel] <- pmz_s[na_camel]
    out$precursor_mz <- pmz_s
    out$precursorMz <- pmz_c
  } else if (has_snake) {
    pmz <- as.double(out$precursor_mz)
    out$precursor_mz <- pmz
    out$precursorMz <- pmz
  } else {
    pmz <- as.double(out$precursorMz)
    out$precursorMz <- pmz
    out$precursor_mz <- pmz
  }
  out
}

normalize_inchikey_columns <- function(cols) {
  out <- cols
  has_ik <- "inchikey" %in% names(out) && is.character(out$inchikey)
  if (has_ik) {
    out$inchikey <- toupper(out$inchikey)
  }
  if (
    "inchikey_no_stereo" %in%
      names(out) &&
      is.character(out$inchikey_no_stereo)
  ) {
    out$inchikey_no_stereo <- toupper(out$inchikey_no_stereo)
  }
  if (
    "inchikey_connectivity_layer" %in%
      names(out) &&
      is.character(out$inchikey_connectivity_layer)
  ) {
    conn <- toupper(out$inchikey_connectivity_layer)
    if (has_ik) {
      ik <- out$inchikey
      cand <- which(is.na(conn) & !is.na(ik))
      if (length(cand) > 0L) {
        ok_ik <- grepl("^[A-Z]{14}-[A-Z]{10}-[A-Z]\\z", ik[cand], perl = TRUE)
        fill_idx <- cand[ok_ik]
        if (length(fill_idx) > 0L) {
          conn[fill_idx] <- substr(ik[fill_idx], 1L, 14L)
        }
      }
    }
    out$inchikey_connectivity_layer <- conn
  }
  out
}

strip_asis <- function(v) {
  if (inherits(v, "AsIs")) {
    cl <- setdiff(class(v), "AsIs")
    class(v) <- if (length(cl) == 0L) NULL else cl
  }
  v
}

normalize_synonyms_list <- function(x) {
  n <- length(x)
  if (n == 0L) {
    return(character(0))
  }
  lens <- lengths(x)
  nz_idx <- which(lens > 0L)
  if (length(nz_idx) == 0L) {
    return(rep.int(NA_character_, n))
  }
  is_plain_chr <- vapply(
    x[nz_idx],
    function(el) is.character(el) && !is.object(el),
    logical(1)
  )
  if (all(is_plain_chr)) {
    flat <- unlist(x, use.names = FALSE)
  } else {
    flatten_chr <- function(el) {
      el <- strip_asis(el)
      if (inherits(el, "List")) {
        el <- as.list(el)
      }
      if (is.list(el) && !is.object(el)) {
        unlist(lapply(el, flatten_chr), use.names = FALSE)
      } else {
        as.character(el)
      }
    }
    x_chr <- lapply(x, flatten_chr)
    lens <- lengths(x_chr)
    if (all(lens == 0L)) {
      return(rep.int(NA_character_, n))
    }
    flat <- unlist(x_chr, use.names = FALSE)
  }
  flat <- clean_character_metadata(flat)
  out <- rep.int(NA_character_, n)
  ends <- cumsum(lens)
  one_idx <- which(lens == 1L)
  if (length(one_idx) > 0L) {
    out[one_idx] <- flat[ends[one_idx]]
  }
  multi_idx <- which(lens > 1L)
  if (length(multi_idx) > 0L) {
    multi_ends <- ends[multi_idx]
    starts <- multi_ends - lens[multi_idx] + 1L
    out[multi_idx] <- vapply(
      seq_along(multi_idx),
      function(k) {
        vals <- flat[starts[k]:multi_ends[k]]
        vals <- vals[!is.na(vals)]
        if (length(vals) == 0L) {
          NA_character_
        } else {
          vals <- unique(vals)
          if (length(vals) == 1L) vals else paste(vals, collapse = "; ")
        }
      },
      character(1)
    )
  }
  out
}

normalize_synonyms_column <- function(x) {
  x <- strip_asis(x)
  if (is.logical(x) && all(is.na(x))) {
    return(rep.int(NA_character_, length(x)))
  }
  if (inherits(x, "List")) {
    return(normalize_synonyms_list(as.list(x)))
  }
  if (is.list(x) && !is.object(x)) {
    return(normalize_synonyms_list(x))
  }
  if (is.factor(x)) {
    return(clean_character_metadata(as.character(x)))
  }
  if (is.character(x)) {
    return(clean_character_metadata(x))
  }
  x
}

normalize_precursor_charge <- function(chg_raw, is_pos, charge_int) {
  if (is.logical(chg_raw) && all(is.na(chg_raw))) {
    return(rep.int(charge_int, length(chg_raw)))
  }
  validate_charge_column(chg_raw)
  chg_num <- as.numeric(chg_raw)
  if (any(!is.na(chg_num) & (if (is_pos) chg_num <= 0 else chg_num >= 0))) {
    pol_label <- if (is_pos) "positive" else "negative"
    stop(
      "Inconsistent 'precursorCharge' for ",
      pol_label,
      " polarity: expected ",
      pol_label,
      " charges (finite integers).",
      call. = FALSE
    )
  }
  chg <- as.integer(chg_num)
  chg[is.na(chg)] <- charge_int
  chg
}

normalize_polarity_column <- function(pol) {
  validate_polarity_column(pol)
  parse_polarity_values(pol)
}

apply_polarity_metadata <- function(cols, polarity, n_rows) {
  out <- cols
  if (is.null(polarity)) {
    if ("polarity" %in% names(out)) {
      out$polarity <- normalize_polarity_column(out$polarity)
    }
    if ("precursorCharge" %in% names(out)) {
      if (is.logical(out$precursorCharge) && all(is.na(out$precursorCharge))) {
        out$precursorCharge <- rep.int(NA_integer_, n_rows)
      }
      validate_charge_column(out$precursorCharge)
      if (!is.integer(out$precursorCharge)) {
        out$precursorCharge <- as.integer(out$precursorCharge)
      }
    }
    if (all(c("polarity", "precursorCharge") %in% names(out))) {
      validate_polarity_charge(out$polarity, out$precursorCharge)
    }
    return(out)
  }
  is_pos <- normalize_polarity_arg(polarity)
  pol_int <- if (is_pos) 1L else 0L
  charge_int <- if (is_pos) 1L else -1L
  if ("precursorCharge" %in% names(out)) {
    out$precursorCharge <- normalize_precursor_charge(
      out$precursorCharge,
      is_pos = is_pos,
      charge_int = charge_int
    )
  } else {
    out$precursorCharge <- rep.int(charge_int, n_rows)
  }
  validate_expected_polarity(out, polarity)
  out$polarity <- rep.int(pol_int, n_rows)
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
#'   (`1L`/`0L`) and backfill missing `precursorCharge` (`1L`/`-1L`). When
#'   `NULL`, existing `polarity` (character, logical `NA`, or numeric in
#'   `{-1, 0, 1}`) and integer-valued `precursorCharge` columns are validated
#'   and normalized to `integer`.
#' @param library Optional single non-empty character string naming the source
#'   library.
#' @param collapse_synonyms Logical scalar (`FALSE` by default). When `TRUE`,
#'   normalizes `synonyms` (including list columns such as from MassBank) into a
#'   semicolon-delimited character vector (`"; "` separator).
#'
#' @details
#' All-`NA` `logical` columns on standard character metadata fields (and on
#' `synonyms` when `collapse_synonyms = TRUE`) are coerced to `NA_character_`.
#' Standalone [validate_spectra_df()] with `check_metadata = TRUE` remains
#' strict and requires character types directly.
#'
#' @return A harmonized base `data.frame` with updated metadata columns.
#'
#' @seealso [validate_spectra_df()], [load_spectral_library()]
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
      "molecular_formula",
      "name",
      "polarity",
      "smiles",
      "smiles_no_stereo",
      "spectrum_id",
      "splash",
      if (is.null(library)) "library"
    ),
    names(cols)
  )
  for (nm in char_cols) {
    if (is.character(cols[[nm]])) {
      cols[[nm]] <- clean_character_metadata(cols[[nm]])
    } else if (
      nm != "polarity" && is.logical(cols[[nm]]) && all(is.na(cols[[nm]]))
    ) {
      cols[[nm]] <- rep.int(NA_character_, n_rows)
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

process_spectra_df <- function(
  df,
  polarity,
  library_name,
  harmonize,
  validate,
  collapse_synonyms = FALSE
) {
  peaks_validated <- isTRUE(harmonize)
  if (isTRUE(harmonize)) {
    df <- harmonize_spectra_df(
      df,
      polarity = polarity,
      library = library_name,
      collapse_synonyms = collapse_synonyms
    )
  }
  if (isTRUE(validate)) {
    if (peaks_validated) {
      validate_metadata_columns(df)
    } else {
      validate_spectra_df(df, check_metadata = TRUE)
      validate_expected_polarity(df, polarity)
    }
    peaks_validated <- TRUE
  }
  list(df = df, peaks_validated = peaks_validated)
}
