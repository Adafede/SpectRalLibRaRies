#' Trim whitespace and replace sentinel missing strings
#'
#' Trims leading/trailing ASCII whitespace (`[ \t\r\n]`) and replaces tokens in
#' `SENTINEL_MISSING_TOKENS` with `NA_character_`. When at least 64 entries
#' require trimming and unique values are at most half the slice length, runs
#' [base::gsub()] on `unique(ws_vals)` and remaps via [base::match()].
#'
#' @param x Character vector.
#'
#' @return Cleaned character vector of length `length(x)`.
#' @noRd
clean_character_metadata <- function(x) {
  if (length(x) == 0L || (anyNA(x) && all(is.na(x)))) {
    return(x)
  }
  out <- x
  has_ws <- grepl("^[ \t\r\n]|[ \t\r\n]$", out, perl = TRUE)
  if (any(has_ws)) {
    ws_idx <- which(has_ws)
    ws_vals <- out[ws_idx]
    if (length(ws_idx) >= 64L) {
      u_ws <- unique(ws_vals)
      if (length(u_ws) * 2L <= length(ws_vals)) {
        u_trim <- gsub("^[ \t\r\n]+|[ \t\r\n]+$", "", u_ws, perl = TRUE)
        out[ws_idx] <- u_trim[match(ws_vals, u_ws)]
      } else {
        out[ws_idx] <- gsub(
          "^[ \t\r\n]+|[ \t\r\n]+$",
          "",
          ws_vals,
          perl = TRUE
        )
      }
    } else {
      out[ws_idx] <- gsub("^[ \t\r\n]+|[ \t\r\n]+$", "", ws_vals, perl = TRUE)
    }
  }
  is_missing <- out %in% SENTINEL_MISSING_TOKENS
  if (any(is_missing)) {
    out[is_missing] <- NA_character_
  }
  out
}

#' Synchronize `precursor_mz` and `precursorMz` to a shared canonical SEXP
#'
#' Checks finiteness of both columns (coercing all-`NA` logical columns to
#' `NA_real_`), verifies pairwise agreement within
#' \eqn{\text{PRECURSOR\_MZ\_TOL} = 10^{-6}\text{ Da}}{1e-6 Da}, backfills
#' one-sided `NA` entries, and binds both column slots to the same `double`
#' vector SEXP so downstream validation short-circuits in \eqn{O(1)}{O(1)}.
#'
#' @param cols Named list of spectral columns.
#'
#' @return Updated named column list.
#' @noRd
sync_precursor_mz <- function(cols) {
  out <- cols
  has_snake <- "precursor_mz" %in% names(out)
  has_camel <- "precursorMz" %in% names(out)
  if (!has_snake && !has_camel) {
    return(out)
  }
  for (nm in c("precursor_mz", "precursorMz")) {
    if (nm %in% names(out)) {
      if (is.logical(out[[nm]]) && all(is.na(out[[nm]]))) {
        out[[nm]] <- rep.int(NA_real_, length(out[[nm]]))
      } else {
        validate_numeric_column(
          out[[nm]],
          col_name = nm,
          predicate = function(v) TRUE,
          detail = "finite"
        )
      }
    }
  }
  if (has_snake && has_camel) {
    pmz_s <- if (is.double(out$precursor_mz)) {
      out$precursor_mz
    } else {
      as.double(out$precursor_mz)
    }
    if (identical(out$precursor_mz, out$precursorMz)) {
      out$precursor_mz <- pmz_s
      out$precursorMz <- pmz_s
      return(out)
    }
    pmz_c <- if (is.double(out$precursorMz)) {
      out$precursorMz
    } else {
      as.double(out$precursorMz)
    }
    if (all(is.na(pmz_c))) {
      out$precursor_mz <- pmz_s
      out$precursorMz <- pmz_s
      return(out)
    }
    if (any(abs(pmz_s - pmz_c) > PRECURSOR_MZ_TOL, na.rm = TRUE)) {
      stop(
        "Columns 'precursor_mz' and 'precursorMz' disagree.",
        call. = FALSE
      )
    }
    na_snake <- is.na(pmz_s)
    if (any(na_snake)) {
      pmz_s[na_snake] <- pmz_c[na_snake]
    }
    out$precursor_mz <- pmz_s
    out$precursorMz <- pmz_s
  } else if (has_snake) {
    pmz <- if (is.double(out$precursor_mz)) {
      out$precursor_mz
    } else {
      as.double(out$precursor_mz)
    }
    out$precursor_mz <- pmz
    out$precursorMz <- pmz
  } else {
    pmz <- if (is.double(out$precursorMz)) {
      out$precursorMz
    } else {
      as.double(out$precursorMz)
    }
    out$precursorMz <- pmz
    out$precursor_mz <- pmz
  }
  out
}

#' Uppercase a character vector only when non-uppercase ASCII exists
#'
#' Skips [base::toupper()] allocation when all non-`NA` elements contain only
#' `[A-Z-]`.
#'
#' @param x Character vector.
#'
#' @return Character vector with uppercase letters.
#' @noRd
toupper_if_needed <- function(x) {
  if (length(x) > 0L && any(grepl("[^A-Z-]", x, perl = TRUE))) {
    return(toupper(x))
  }
  x
}

#' Normalize InChIKey columns and backfill derived layers
#'
#' Uppercases `inchikey`, `inchikey_no_stereo`, and
#' `inchikey_connectivity_layer` when present (skipping allocation on already
#' uppercase ASCII vectors), and fills missing `inchikey_no_stereo` and
#' `inchikey_connectivity_layer` entries from valid `INCHIKEY_PCRE` keys.
#'
#' @param cols Named list of spectral columns.
#'
#' @return Updated named column list.
#' @noRd
normalize_inchikey_columns <- function(cols) {
  out <- cols
  has_ik <- "inchikey" %in% names(out) && is.character(out$inchikey)
  if (has_ik) {
    out$inchikey <- toupper_if_needed(out$inchikey)
  }
  has_ns <- "inchikey_no_stereo" %in%
    names(out) &&
    is.character(out$inchikey_no_stereo)
  has_conn <- "inchikey_connectivity_layer" %in%
    names(out) &&
    is.character(out$inchikey_connectivity_layer)
  if (has_ns) {
    ns <- toupper_if_needed(out$inchikey_no_stereo)
  }
  if (has_conn) {
    conn <- toupper_if_needed(out$inchikey_connectivity_layer)
  }
  if (has_ik && (has_ns || has_conn)) {
    ik <- out$inchikey
    need_ns <- if (has_ns) is.na(ns) else FALSE
    need_conn <- if (has_conn) is.na(conn) else FALSE
    cand <- which((need_ns | need_conn) & !is.na(ik))
    if (length(cand) > 0L) {
      fill_idx <- cand[grepl(INCHIKEY_PCRE, ik[cand], perl = TRUE)]
      if (length(fill_idx) > 0L) {
        if (has_ns) {
          ns_idx <- fill_idx[is.na(ns[fill_idx])]
          if (length(ns_idx) > 0L) {
            ik_ns <- ik[ns_idx]
            ns[ns_idx] <- paste0(
              substr(ik_ns, 1L, 14L),
              "-",
              substr(ik_ns, 27L, 27L)
            )
          }
        }
        if (has_conn) {
          conn_idx <- fill_idx[is.na(conn[fill_idx])]
          if (length(conn_idx) > 0L) {
            conn[conn_idx] <- substr(ik[conn_idx], 1L, 14L)
          }
        }
      }
    }
  }
  if (has_ns) {
    out$inchikey_no_stereo <- ns
  }
  if (has_conn) {
    out$inchikey_connectivity_layer <- conn
  }
  out
}

#' Strip the `AsIs` S3 class from an object while preserving remaining classes
#'
#' @param v Any R object.
#'
#' @return `v` without `"AsIs"` in its class vector.
#' @noRd
strip_asis <- function(v) {
  if (inherits(v, "AsIs")) {
    cl <- setdiff(class(v), "AsIs")
    class(v) <- if (length(cl) == 0L) NULL else cl
  }
  v
}

#' Compute first-occurrence uniqueness mask for `(row_id, val_id)` pairs
#'
#' Uses exact IEEE-754 double arithmetic (`row_id * stride + val_id`) when
#' \eqn{(n_{\text{rows}} + 1)(n_{\text{vals}} + 1) < 9 \times 10^{15}}{
#' (n_rows + 1) * (n_vals + 1) < 9e15},
#' avoiding string formatting overhead; falls back to delimited character keys
#' if cardinality exceeds the exact 53-bit integer range.
#'
#' @param m_rows Integer vector of local row indices.
#' @param val_id Integer vector of dictionary value indices.
#' @param n_rows Total number of multi-element rows.
#' @param n_vals Number of unique non-`NA` strings.
#' @param max_key Upper threshold for exact double keys (`9e15` by default).
#'
#' @return Logical vector of length `length(m_rows)`.
#' @noRd
row_val_unique_mask <- function(
  m_rows,
  val_id,
  n_rows,
  n_vals,
  max_key = 9e15
) {
  stride <- as.double(n_vals) + 1
  if (as.double(n_rows + 1L) * stride < max_key) {
    return(!duplicated(as.double(m_rows) * stride + as.double(val_id)))
  }
  !duplicated(paste(m_rows, val_id, sep = "\r"))
}

#' Collapse a list column of synonyms to semicolon-delimited strings
#'
#' Preserves a plain-character fast-path (`is.character(el) && !is.object(el)`)
#' with a recursive fallback for factors, `AsIs`, S4 `List`, and nested lists.
#' After single-pass `clean_character_metadata()`, deduplicates `(row, value)`
#' pairs globally while preserving within-row first-appearance order, assigns
#' arity-1 rows directly, and collapses arities 2 through 16 with vectorized
#' columnar [base::paste()].
#'
#' @param x Plain list of synonym entries.
#'
#' @return Character vector of length `length(x)`.
#' @noRd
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
  x_nz <- x[nz_idx]
  if (
    all(vapply(x_nz, is.character, logical(1), USE.NAMES = FALSE)) &&
      !any(vapply(x_nz, is.object, logical(1), USE.NAMES = FALSE))
  ) {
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
  if (length(multi_idx) == 0L) {
    return(out)
  }

  multi_lens <- lens[multi_idx]
  if (length(one_idx) == 0L && all(lens > 0L)) {
    m_vals <- flat
  } else {
    multi_ends <- ends[multi_idx]
    multi_starts <- multi_ends - multi_lens + 1L
    m_vals <- flat[sequence(multi_lens, from = multi_starts)]
  }
  m_rows <- rep.int(seq_along(multi_idx), multi_lens)

  keep <- !is.na(m_vals)
  if (!any(keep)) {
    return(out)
  }
  if (!all(keep)) {
    m_vals <- m_vals[keep]
    m_rows <- m_rows[keep]
  }

  u_vals <- unique(m_vals)
  val_id <- match(m_vals, u_vals)
  uniq_keep <- row_val_unique_mask(
    m_rows = m_rows,
    val_id = val_id,
    n_rows = length(multi_idx),
    n_vals = length(u_vals)
  )
  if (!all(uniq_keep)) {
    m_rows <- m_rows[uniq_keep]
    m_vals <- m_vals[uniq_keep]
  }

  rl <- rle(m_rows)
  r_rows <- multi_idx[rl$values]
  r_lens <- rl$lengths
  r_ends <- cumsum(r_lens)
  r_starts <- r_ends - r_lens + 1L

  c1 <- which(r_lens == 1L)
  if (length(c1) > 0L) {
    out[r_rows[c1]] <- m_vals[r_ends[c1]]
  }

  small_arities <- sort(unique(r_lens[r_lens >= 2L & r_lens <= 16L]))
  for (arity in small_arities) {
    ak <- which(r_lens == arity)
    st <- r_starts[ak]
    parts <- lapply(0L:(arity - 1L), function(j) m_vals[st + j])
    out[r_rows[ak]] <- do.call(paste, c(parts, list(sep = "; ")))
  }

  big <- which(r_lens > 16L)
  if (length(big) > 0L) {
    out[r_rows[big]] <- vapply(
      big,
      function(k) paste(m_vals[r_starts[k]:r_ends[k]], collapse = "; "),
      character(1),
      USE.NAMES = FALSE
    )
  }
  out
}

#' Normalize a `synonyms` column of any supported storage type
#'
#' Handles all-`NA` logical vectors, S4 `List`, plain lists, factors, and
#' character vectors (stripping `AsIs` wrappers first). Non-character atomic
#' columns such as integers are returned unchanged.
#'
#' @param x Synonyms column vector or list.
#'
#' @return Normalized character vector (or unchanged non-character input).
#' @noRd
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

#' Validate, sign-check, and backfill `precursorCharge` for a known polarity
#'
#' @param chg_raw Raw `precursorCharge` column.
#' @param is_pos Logical scalar (`TRUE` for positive, `FALSE` for negative).
#' @param charge_fill Scalar integer or length-`length(chg_raw)` integer vector
#'   used to backfill `NA` entries.
#'
#' @return Integer vector with `NA` entries replaced from `charge_fill`.
#' @noRd
normalize_precursor_charge <- function(chg_raw, is_pos, charge_fill) {
  if (is.logical(chg_raw) && all(is.na(chg_raw))) {
    return(
      if (length(charge_fill) == 1L) {
        rep.int(charge_fill, length(chg_raw))
      } else {
        charge_fill
      }
    )
  }
  validate_charge_column(chg_raw)
  chg <- if (is.integer(chg_raw)) chg_raw else as.integer(chg_raw)
  bad_sign <- any(!is.na(chg) & (if (is_pos) chg < 0L else chg > 0L))
  if (bad_sign) {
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
  na_idx <- is.na(chg)
  if (any(na_idx)) {
    chg[na_idx] <- if (length(charge_fill) == 1L) {
      charge_fill
    } else {
      charge_fill[na_idx]
    }
  }
  chg
}

#' Apply polarity and charge harmonization rules to a column list
#'
#' @param cols Named list of spectral columns.
#' @param polarity Optional polarity string or `NULL`.
#' @param n_rows Number of rows in the spectral table.
#'
#' @return Updated named column list.
#' @noRd
apply_polarity_metadata <- function(cols, polarity, n_rows) {
  out <- cols
  if (is.null(polarity)) {
    has_pol <- "polarity" %in% names(out)
    if (has_pol) {
      validate_polarity_column(out$polarity)
      out$polarity <- parse_polarity_values(out$polarity)
    }
    if ("precursorCharge" %in% names(out)) {
      if (is.logical(out$precursorCharge) && all(is.na(out$precursorCharge))) {
        out$precursorCharge <- rep.int(NA_integer_, n_rows)
      }
      if (has_pol) {
        validate_polarity_charge(out$polarity, out$precursorCharge)
      } else {
        validate_charge_column(out$precursorCharge)
      }
      if (!is.integer(out$precursorCharge)) {
        out$precursorCharge <- as.integer(out$precursorCharge)
      }
    }
    return(out)
  }
  is_pos <- normalize_polarity_arg(polarity)
  pol_int <- if (is_pos) 1L else 0L
  charge_int <- if (is_pos) 1L else -1L
  charge_fill <- charge_int
  if ("adduct" %in% names(out) && is.character(out$adduct)) {
    ad_chg <- parse_adduct_charge(out$adduct)
    use_ad <- !is.na(ad_chg) & (if (is_pos) ad_chg > 0L else ad_chg < 0L)
    if (any(use_ad)) {
      charge_fill <- rep.int(charge_int, n_rows)
      charge_fill[use_ad] <- ad_chg[use_ad]
    }
  }
  if ("precursorCharge" %in% names(out)) {
    out$precursorCharge <- normalize_precursor_charge(
      out$precursorCharge,
      is_pos = is_pos,
      charge_fill = charge_fill
    )
  } else {
    out$precursorCharge <- if (length(charge_fill) == 1L) {
      rep.int(charge_fill, n_rows)
    } else {
      charge_fill
    }
  }
  if ("polarity" %in% names(out)) {
    validate_expected_polarity(out, polarity, check_charge = FALSE)
  }
  out$polarity <- rep.int(pol_int, n_rows)
  out
}

#' Harmonize metadata in a portable spectral data.frame
#'
#' Normalizes whitespace and sentinel missing strings across standard metadata
#' columns, synchronizes `precursor_mz` and `precursorMz`, uppercases
#' `inchikey` values, backfills `inchikey_connectivity_layer` and
#' `inchikey_no_stereo` when present, and optionally assigns standardized
#' `polarity`, `precursorCharge` (using explicit bracketed multicharge adduct
#' suffixes matching the requested polarity when present), `library`, and
#' collapsed `synonyms` values.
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
  target_char_cols <- if (is.null(library)) {
    c(SCHEMA_HARMONIZE_CHAR_COLS, "library")
  } else {
    SCHEMA_HARMONIZE_CHAR_COLS
  }
  char_cols <- intersect(target_char_cols, names(cols))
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

#' Run optional harmonization and validation without redundant peak checks
#'
#' @param df Spectral `data.frame`.
#' @param polarity Requested polarity string (`"pos"` or `"neg"`).
#' @param library_name Canonical library name for [harmonize_spectra_df()].
#' @param harmonize Logical scalar.
#' @param validate Logical scalar.
#' @param collapse_synonyms Logical scalar (`FALSE` by default).
#'
#' @return Named list with elements `df` and `peaks_validated`.
#' @noRd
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
      validate_metadata_columns(df, check_polarity = FALSE)
    } else {
      validate_spectra_df(df, check_metadata = TRUE)
      validate_expected_polarity(df, polarity)
    }
    peaks_validated <- TRUE
  }
  list(df = df, peaks_validated = peaks_validated)
}
