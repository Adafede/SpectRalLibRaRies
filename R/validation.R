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

validate_numeric_peaks <- function(col, col_name, chunk_size = 50000L) {
  if (!is.list(col)) {
    stop("Column '", col_name, "' must be a list column.", call. = FALSE)
  }
  if (
    !is.numeric(chunk_size) ||
      length(chunk_size) != 1L ||
      is.na(chunk_size) ||
      !is.finite(chunk_size) ||
      chunk_size < 1 ||
      chunk_size != trunc(chunk_size)
  ) {
    stop("chunk_size must be a single positive integer.", call. = FALSE)
  }
  n_rows <- length(col)
  if (n_rows == 0L) {
    return(invisible(col))
  }
  step <- as.integer(min(chunk_size, n_rows))
  starts <- seq.int(1L, n_rows, by = step)
  for (start in starts) {
    idx <- start:min(start + step - 1L, n_rows)
    slice <- col[idx]
    is_num <- vapply(
      slice,
      function(v) is.numeric(v) && is.null(dim(v)),
      logical(1)
    )
    if (!all(is_num)) {
      stop(
        "All entries in '",
        col_name,
        "' must be numeric vectors.",
        call. = FALSE
      )
    }
    vals <- unlist(slice, use.names = FALSE)
    if (length(vals) > 0L) {
      rng <- range(vals, na.rm = FALSE)
      if (!all(is.finite(rng)) || rng[1L] < 0) {
        stop(
          "All values in '",
          col_name,
          "' must be finite and non-negative.",
          call. = FALSE
        )
      }
    }
  }
  invisible(col)
}

validate_numeric_column <- function(x, col_name, predicate, detail) {
  if (!is.numeric(x)) {
    stop("Column '", col_name, "' must be numeric.", call. = FALSE)
  }
  if (any(is.nan(x) | (!is.na(x) & (!is.finite(x) | !predicate(x))))) {
    stop(
      "Non-NA values in '",
      col_name,
      "' must be ",
      detail,
      ".",
      call. = FALSE
    )
  }
  invisible(x)
}

validate_charge_column <- function(charge) {
  validate_numeric_column(
    charge,
    col_name = "precursorCharge",
    predicate = function(v) {
      v != 0 & v == trunc(v) & abs(v) <= .Machine$integer.max
    },
    detail = "finite non-zero 32-bit integers"
  )
}

normalize_polarity_arg <- function(polarity) {
  validate_single_string(polarity, "polarity")
  pol_norm <- tolower(trimws(polarity))
  if (!pol_norm %in% c("pos", "positive", "neg", "negative")) {
    stop(
      "polarity must be one of 'pos', 'positive', 'neg', or 'negative'.",
      call. = FALSE
    )
  }
  pol_norm %in% c("pos", "positive")
}

validate_expected_polarity <- function(df, polarity) {
  is_pos <- normalize_polarity_arg(polarity)
  pol_label <- if (is_pos) "positive" else "negative"

  if ("polarity" %in% names(df)) {
    pol_col <- df$polarity
    validate_polarity_column(pol_col)
    if (is.numeric(pol_col)) {
      opp_pol <- if (is_pos) 0 else 1
      bad_pol <- !is.na(pol_col) & pol_col == opp_pol
    } else if (is.character(pol_col)) {
      pol_l <- tolower(trimws(pol_col))
      opp_pol <- if (is_pos) c("neg", "negative") else c("pos", "positive")
      bad_pol <- !is.na(pol_l) & pol_l %in% opp_pol
    } else {
      bad_pol <- FALSE
    }
    if (any(bad_pol)) {
      stop(
        "Inconsistent 'polarity' for requested ",
        pol_label,
        " polarity.",
        call. = FALSE
      )
    }
  }

  if ("precursorCharge" %in% names(df)) {
    chg_col <- df$precursorCharge
    validate_charge_column(chg_col)
    bad_chg <- !is.na(chg_col) & (if (is_pos) chg_col < 0 else chg_col > 0)
    if (any(bad_chg)) {
      stop(
        "Inconsistent 'precursorCharge' for requested ",
        pol_label,
        " polarity.",
        call. = FALSE
      )
    }
  }

  invisible(df)
}

validate_polarity_charge <- function(polarity, charge) {
  validate_charge_column(charge)
  if (is.numeric(polarity)) {
    is_pos <- !is.na(polarity) & polarity == 1
    is_neg <- !is.na(polarity) & polarity == 0
  } else if (is.character(polarity)) {
    pol_l <- tolower(trimws(polarity))
    is_pos <- !is.na(pol_l) & pol_l %in% c("pos", "positive")
    is_neg <- !is.na(pol_l) & pol_l %in% c("neg", "negative")
  } else {
    return(invisible(NULL))
  }

  has_chg <- !is.na(charge)
  if (any(is_pos & has_chg & charge <= 0)) {
    stop(
      "Inconsistent 'precursorCharge' and 'polarity': positive polarity ",
      "requires positive precursorCharge.",
      call. = FALSE
    )
  }
  if (any(is_neg & has_chg & charge >= 0)) {
    stop(
      "Inconsistent 'precursorCharge' and 'polarity': negative polarity ",
      "requires negative precursorCharge.",
      call. = FALSE
    )
  }
  invisible(NULL)
}

validate_inchikey_column <- function(ik) {
  if (!is.character(ik)) {
    stop("Column 'inchikey' must be character.", call. = FALSE)
  }
  ik_valid <- ik[!is.na(ik)]
  if (
    length(ik_valid) > 0L &&
      !all(grepl("^[A-Z]{14}-[A-Z]{10}-[A-Z]$", ik_valid, perl = TRUE))
  ) {
    stop(
      "Non-NA values in 'inchikey' must match '^[A-Z]{14}-[A-Z]{10}-[A-Z]$'.",
      call. = FALSE
    )
  }
  invisible(ik)
}

validate_adduct_column <- function(ad) {
  if (!is.character(ad)) {
    stop("Column 'adduct' must be character.", call. = FALSE)
  }
  ad_valid <- ad[!is.na(ad)]
  if (length(ad_valid) > 0L && !all(nzchar(trimws(ad_valid)))) {
    stop("Non-NA values in 'adduct' must be non-empty strings.", call. = FALSE)
  }
  invisible(ad)
}

validate_ce_column <- function(ce) {
  if (is.numeric(ce)) {
    return(validate_numeric_column(
      ce,
      col_name = "collision_energy",
      predicate = function(v) v >= 0,
      detail = "finite and >= 0"
    ))
  }
  if (is.character(ce)) {
    ce_valid <- ce[!is.na(ce)]
    if (length(ce_valid) > 0L && !all(nzchar(trimws(ce_valid)))) {
      stop(
        "Non-NA character values in 'collision_energy' must be non-empty.",
        call. = FALSE
      )
    }
    return(invisible(ce))
  }
  stop(
    "Column 'collision_energy' must be character or numeric.",
    call. = FALSE
  )
}

validate_polarity_column <- function(pol) {
  if (is.numeric(pol)) {
    return(validate_numeric_column(
      pol,
      col_name = "polarity",
      predicate = function(v) v %in% c(-1, 0, 1),
      detail = "in {-1, 0, 1}"
    ))
  }
  if (is.character(pol)) {
    pol_valid <- pol[!is.na(pol)]
    if (
      length(pol_valid) > 0L &&
        !all(grepl(
          "^(pos|neg|positive|negative)$",
          pol_valid,
          ignore.case = TRUE,
          perl = TRUE
        ))
    ) {
      stop(
        "Character values in 'polarity' must be positive/negative.",
        call. = FALSE
      )
    }
    return(invisible(pol))
  }
  if (!(is.logical(pol) && all(is.na(pol)))) {
    stop(
      "Column 'polarity' must be numeric, integer, or character.",
      call. = FALSE
    )
  }
  invisible(pol)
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

  validate_numeric_column(
    df$precursor_mz,
    col_name = "precursor_mz",
    predicate = function(v) v > 0,
    detail = "finite and strictly positive"
  )
  if ("precursorMz" %in% names(df)) {
    validate_numeric_column(
      df$precursorMz,
      col_name = "precursorMz",
      predicate = function(v) v > 0,
      detail = "finite and strictly positive"
    )
  }
  validate_inchikey_column(df$inchikey)
  validate_adduct_column(df$adduct)
  validate_ce_column(df$collision_energy)

  if ("polarity" %in% names(df)) {
    validate_polarity_column(df$polarity)
  }
  if ("precursorCharge" %in% names(df)) {
    validate_charge_column(df$precursorCharge)
  }
  if (all(c("polarity", "precursorCharge") %in% names(df))) {
    validate_polarity_charge(df$polarity, df$precursorCharge)
  }

  invisible(df)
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
#' @seealso [harmonize_spectra_df()], [df_to_spectra()],
#'   [load_spectral_library()]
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
  if (anyDuplicated(names(df))) {
    stop("df must not have duplicate column names.", call. = FALSE)
  }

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

  if (
    !identical(
      lengths(df$mz, use.names = FALSE),
      lengths(df$intensity, use.names = FALSE)
    )
  ) {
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
