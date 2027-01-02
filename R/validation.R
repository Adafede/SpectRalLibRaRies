# Declarative three-state spectral library schema constants.
# State 1 (Structural): peak list columns and chunked numeric bounds.
# State 2 (Raw/Harmonizable): fields normalized by harmonize_spectra_df().
# State 3 (Validated): strict metadata, polarity/charge, SOP, provenance.

SCHEMA_PEAK_COLS <- c("mz", "intensity")

SCHEMA_REQUIRED_META_COLS <- c(
  "precursor_mz",
  "adduct",
  "inchikey",
  "collision_energy"
)

SCHEMA_POLARITY_COLS <- c("polarity", "precursorCharge")

SCHEMA_HARMONIZE_CHAR_COLS <- c(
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
  "splash"
)

SCHEMA_SOP_COLS <- c(
  "structure_smiles",
  "structure_smiles_no_stereo",
  "organism_name"
)

SCHEMA_PROVENANCE_COLS <- c(
  "dataset_prefix",
  "upstream_source",
  "upstream_version",
  "interim_prefix",
  "verified_against",
  "note"
)

SENTINEL_MISSING_TOKENS <- c("", "-", "NA", "N/A", "null", "NULL")
INCHIKEY_PCRE <- "^[A-Z]{14}-[A-Z]{10}-[A-Z]\\z"
INCHIKEY_CONN_PCRE <- "^[A-Z]{14}\\z"
INCHIKEY_NO_STEREO_PCRE <- "^[A-Z]{14}(?:-[A-Z]{10})?-[A-Z]\\z"
ADDUCT_CHARGE_PCRE <-
  "^\\[.+\\](?:([0-9]*)([+-])|([+-])([0-9]+)|(\\+{2,}|-{2,}))\\z"
NON_WS_PCRE <- "[^ \t\r\n]"
PRECURSOR_MZ_TOL <- 1e-6
POLARITY_POS <- c("pos", "positive")
POLARITY_NEG <- c("neg", "negative")
VALID_RDA_COMPRESS <- c("gzip", "bzip2", "xz")
VALID_DOWNLOAD_MODES <- c("zenodo", "url")
VALID_ARCHIVE_TYPES <- c("gzip", "zip", "none")

#' Parse polarity encodings to canonical integer codes
#'
#' Maps numeric values in \eqn{\{-1, 0, 1\}}{\{-1, 0, 1\}} or case-insensitive
#' polarity labels (`POLARITY_POS`, `POLARITY_NEG`) to canonical integer codes
#' (`1L` positive, `0L` negative, `-1L` unknown, `NA_integer_` otherwise).
#'
#' @param pol Atomic vector of numeric, integer, character, or logical values.
#'
#' @return Unnamed integer vector of length `length(pol)`.
#'
#' @section Complexity:
#' \eqn{O(N)}{O(N)} time; integer inputs use a single in-place scan and
#' character inputs deduplicate before calling [base::tolower()].
#'
#' @noRd
parse_polarity_values <- function(pol) {
  if (is.numeric(pol)) {
    if (is.integer(pol)) {
      out <- unname(pol)
      bad <- !is.na(out) & out != -1L & out != 0L & out != 1L
      if (any(bad)) {
        out[bad] <- NA_integer_
      }
      return(out)
    }
    return(c(-1L, 0L, 1L)[match(pol, c(-1, 0, 1))])
  }
  if (is.character(pol)) {
    pol_u <- unique(pol)
    pol_l <- tolower(pol_u)
    u_map <- rep.int(NA_integer_, length(pol_u))
    u_map[!is.na(pol_l) & pol_l %in% POLARITY_POS] <- 1L
    u_map[!is.na(pol_l) & pol_l %in% POLARITY_NEG] <- 0L
    return(u_map[match(pol, pol_u)])
  }
  rep.int(NA_integer_, length(pol))
}

#' Guard a single non-NA logical scalar argument
#'
#' @param x Object to check.
#' @param name Argument name used in error messages.
#'
#' @return `x`, invisibly.
#' @noRd
validate_single_flag <- function(x, name) {
  if (!is.logical(x) || length(x) != 1L || is.na(x)) {
    stop(name, " must be a single non-NA logical value.", call. = FALSE)
  }
  invisible(x)
}

#' Guard a single non-empty character scalar argument
#'
#' Uses a zero-allocation PCRE non-whitespace scan rather than [base::trimws()].
#'
#' @param x Object to check.
#' @param name Argument name used in error messages.
#'
#' @return `x`, invisibly.
#' @noRd
validate_single_string <- function(x, name) {
  if (
    !is.character(x) ||
      length(x) != 1L ||
      is.na(x) ||
      !grepl(NON_WS_PCRE, x, perl = TRUE)
  ) {
    stop(name, " must be a single non-empty character string.", call. = FALSE)
  }
  invisible(x)
}

#' Validate a peak list column in bounded-memory chunks
#'
#' Verifies that `col` is a non-`data.frame` list whose elements are plain
#' numeric vectors (no `dim` attributes) containing only finite, non-negative
#' values and, optionally, sorted in non-decreasing order.
#'
#' @param col Peak list column (`mz` or `intensity`).
#' @param col_name Column name for error diagnostics.
#' @param chunk_size Positive integer scalar controlling peak-flattening batch
#'   size.
#' @param must_be_sorted Logical scalar (`FALSE` by default). When `TRUE`,
#'   requires each vector in `col` to be sorted in non-decreasing order.
#'
#' @return `col`, invisibly.
#'
#' @section Complexity:
#' \eqn{O(N + P)}{O(N + P)} time and
#' \eqn{O(\text{chunk\_size} \cdot \bar{p})}{O(chunk_size * mean_peaks)}
#' peak temporary memory. Avoids slicing when `chunk_size >= length(col)`.
#'
#' @noRd
validate_numeric_peaks <- function(
  col,
  col_name,
  chunk_size = 50000L,
  must_be_sorted = FALSE
) {
  if (!is.list(col) || is.data.frame(col)) {
    stop("Column '", col_name, "' must be a list column.", call. = FALSE)
  }
  validate_single_flag(must_be_sorted, "must_be_sorted")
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
    slice <- if (step == n_rows) {
      col
    } else {
      col[start:min(start + step - 1L, n_rows)]
    }
    if (
      !all(vapply(slice, is.numeric, logical(1), USE.NAMES = FALSE)) ||
        any(vapply(slice, is.array, logical(1), USE.NAMES = FALSE))
    ) {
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
      if (
        isTRUE(must_be_sorted) &&
          any(vapply(slice, is.unsorted, logical(1), USE.NAMES = FALSE))
      ) {
        stop(
          "Each '",
          col_name,
          "' vector must be sorted in non-decreasing order.",
          call. = FALSE
        )
      }
    }
  }
  invisible(col)
}

#' Validate a numeric metadata column with zero-allocation range fast-path
#'
#' When `x` contains no `NA`/`NaN` values and `min_bound` is provided, checks
#' finiteness and lower bound in a single [base::range()] scan. Falls back to
#' full elementwise predicate evaluation when `NA`/`NaN` values are present or
#' `min_bound` is `NULL`.
#'
#' @param x Vector to check.
#' @param col_name Column name for error messages.
#' @param predicate Vectorized logical predicate for non-`NA` finite elements.
#' @param detail Human-readable description of the constraint.
#' @param min_bound Optional lower numeric bound enabling the range fast-path.
#' @param strict_min Logical scalar; when `TRUE`, enforces
#'   \eqn{x > \text{min\_bound}}{x > min_bound}.
#'
#' @return `x`, invisibly.
#' @noRd
validate_numeric_column <- function(
  x,
  col_name,
  predicate,
  detail,
  min_bound = NULL,
  strict_min = FALSE
) {
  if (!is.numeric(x)) {
    stop("Column '", col_name, "' must be numeric.", call. = FALSE)
  }
  if (length(x) == 0L) {
    return(invisible(x))
  }
  if (!anyNA(x)) {
    rng <- range(x)
    if (!all(is.finite(rng))) {
      stop(
        "Non-NA values in '",
        col_name,
        "' must be ",
        detail,
        ".",
        call. = FALSE
      )
    }
    if (!is.null(min_bound)) {
      bad_min <- if (strict_min) rng[1L] <= min_bound else rng[1L] < min_bound
      if (bad_min) {
        stop(
          "Non-NA values in '",
          col_name,
          "' must be ",
          detail,
          ".",
          call. = FALSE
        )
      }
      return(invisible(x))
    }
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

#' Validate a `precursorCharge` column
#'
#' Integer storage is verified in a single zero-allocation scan for `0L`;
#' double storage verifies integrality, non-zero sign, and 32-bit range.
#'
#' @param charge Numeric or integer vector.
#'
#' @return `charge`, invisibly.
#' @noRd
validate_charge_column <- function(charge) {
  if (is.integer(charge)) {
    if (any(charge == 0L, na.rm = TRUE)) {
      stop(
        "Non-NA values in 'precursorCharge' must be ",
        "finite non-zero 32-bit integers.",
        call. = FALSE
      )
    }
    return(invisible(charge))
  }
  validate_numeric_column(
    charge,
    col_name = "precursorCharge",
    predicate = function(v) {
      v != 0 & v == trunc(v) & abs(v) <= .Machine$integer.max
    },
    detail = "finite non-zero 32-bit integers"
  )
}

#' Normalize a requested polarity argument to a positive-mode boolean
#'
#' @param polarity Single character string matching `POLARITY_POS` or
#'   `POLARITY_NEG` (case-insensitive, trimmed).
#'
#' @return Logical scalar: `TRUE` for positive, `FALSE` for negative.
#' @noRd
normalize_polarity_arg <- function(polarity) {
  validate_single_string(polarity, "polarity")
  pol_norm <- tolower(trimws(polarity))
  if (!pol_norm %in% c(POLARITY_POS, POLARITY_NEG)) {
    stop(
      "polarity must be one of 'pos', 'positive', 'neg', or 'negative'.",
      call. = FALSE
    )
  }
  pol_norm %in% POLARITY_POS
}

#' Verify polarity and charge compatibility with a requested polarity
#'
#' @param df Spectral `data.frame` or named column list.
#' @param polarity Requested polarity string (`"pos"`, `"positive"`, `"neg"`,
#'   or `"negative"`).
#' @param check_charge Logical scalar (`TRUE` by default). Set to `FALSE` when
#'   `precursorCharge` was already validated and sign-checked by the caller.
#'
#' @return `df`, invisibly.
#' @noRd
validate_expected_polarity <- function(df, polarity, check_charge = TRUE) {
  is_pos <- normalize_polarity_arg(polarity)
  pol_label <- if (is_pos) "positive" else "negative"

  if ("polarity" %in% names(df)) {
    pol_col <- df$polarity
    validate_polarity_column(pol_col)
    pol_parsed <- parse_polarity_values(pol_col)
    opp_pol <- if (is_pos) 0L else 1L
    if (any(!is.na(pol_parsed) & pol_parsed == opp_pol)) {
      stop(
        "Inconsistent 'polarity' for requested ",
        pol_label,
        " polarity.",
        call. = FALSE
      )
    }
  }

  if (isTRUE(check_charge) && "precursorCharge" %in% names(df)) {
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

#' Validate pairwise consistency between `polarity` and `precursorCharge`
#'
#' Positive polarity (`1L`) requires `precursorCharge > 0`; negative polarity
#' (`0L`) requires `precursorCharge < 0`. Unknown (`-1L`) and `NA` values are
#' unconstrained.
#'
#' @param polarity Polarity column vector.
#' @param charge Precursor charge column vector.
#'
#' @return `NULL`, invisibly.
#' @noRd
validate_polarity_charge <- function(polarity, charge) {
  validate_charge_column(charge)
  pol_parsed <- parse_polarity_values(polarity)
  is_pos <- !is.na(pol_parsed) & pol_parsed == 1L
  is_neg <- !is.na(pol_parsed) & pol_parsed == 0L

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

#' Parse terminal charge states from bracketed adduct strings
#'
#' Extracts signed integer charges from bracketed adduct suffixes such as
#' `[M+H]+`, `[M-H]-`, `[M+2H]2+`, `[M+2H]+2`, `[M+2H]++`, `[M-2H]2-`,
#' `[M-2H]-2`, `[M-2H]--`, `[M+3H]3+`, and `[M-3H]3-`.
#'
#' @param adduct Character vector of adduct labels.
#'
#' @return Unnamed integer vector of length `length(adduct)` with `NA_integer_`
#'   for missing or unparseable labels.
#' @noRd
parse_adduct_charge <- function(adduct) {
  n <- length(adduct)
  if (n == 0L) {
    return(integer(0))
  }
  u <- unique(adduct)
  u_map <- rep.int(NA_integer_, length(u))
  non_na <- which(!is.na(u))
  if (length(non_na) > 0L) {
    u_trim <- gsub("^[ \t\r\n]+|[ \t\r\n]+$", "", u[non_na], perl = TRUE)
    ok <- grepl(ADDUCT_CHARGE_PCRE, u_trim, perl = TRUE)
    if (any(ok)) {
      idx <- non_na[ok]
      suf <- sub("^\\[.+\\]", "", u_trim[ok], perl = TRUE)
      parsed <- rep.int(NA_integer_, length(suf))
      is_num_sign <- grepl("^[0-9]*[+-]\\z", suf, perl = TRUE)
      is_sign_num <- !is_num_sign & grepl("^[+-][0-9]+\\z", suf, perl = TRUE)
      is_rep_sign <- !is_num_sign & !is_sign_num
      if (any(is_num_sign)) {
        s <- suf[is_num_sign]
        nc <- nchar(s)
        sgn <- ifelse(endsWith(s, "+"), 1L, -1L)
        dig <- substr(s, 1L, nc - 1L)
        mag <- ifelse(nzchar(dig), as.double(dig), 1)
        ok_m <- is.finite(mag) & mag >= 1 & mag <= .Machine$integer.max
        parsed[which(is_num_sign)[ok_m]] <- sgn[ok_m] * as.integer(mag[ok_m])
      }
      if (any(is_sign_num)) {
        s <- suf[is_sign_num]
        sgn <- ifelse(startsWith(s, "+"), 1L, -1L)
        mag <- as.double(substr(s, 2L, nchar(s)))
        ok_m <- is.finite(mag) & mag >= 1 & mag <= .Machine$integer.max
        parsed[which(is_sign_num)[ok_m]] <- sgn[ok_m] * as.integer(mag[ok_m])
      }
      if (any(is_rep_sign)) {
        s <- suf[is_rep_sign]
        sgn <- ifelse(startsWith(s, "+"), 1L, -1L)
        parsed[is_rep_sign] <- sgn * nchar(s)
      }
      u_map[idx] <- parsed
    }
  }
  u_map[match(adduct, u)]
}

#' Validate a character column against a PCRE pattern
#'
#' @param x Vector to check.
#' @param col_name Column name used in error messages.
#' @param pattern PCRE pattern.
#' @param pattern_label Human-readable regex shown in error messages.
#'
#' @return `x`, invisibly.
#' @noRd
validate_regex_column <- function(x, col_name, pattern, pattern_label) {
  if (!is.character(x)) {
    stop("Column '", col_name, "' must be character.", call. = FALSE)
  }
  u <- unique(x)
  u <- u[!is.na(u)]
  if (length(u) > 0L && !all(grepl(pattern, u, perl = TRUE))) {
    stop(
      "Non-NA values in '",
      col_name,
      "' must match '",
      pattern_label,
      "'.",
      call. = FALSE
    )
  }
  invisible(x)
}

#' Validate an `inchikey` character column against `INCHIKEY_PCRE`
#'
#' Deduplicates non-`NA` entries before regex matching.
#'
#' @param ik Vector to check.
#'
#' @return `ik`, invisibly.
#' @noRd
validate_inchikey_column <- function(ik) {
  validate_regex_column(
    ik,
    col_name = "inchikey",
    pattern = INCHIKEY_PCRE,
    pattern_label = "^[A-Z]{14}-[A-Z]{10}-[A-Z]$"
  )
}

#' Validate derived InChIKey layers against `inchikey`
#'
#' Checks format and cross-layer agreement for `inchikey_connectivity_layer`
#' and `inchikey_no_stereo` when present.
#'
#' @param df Spectral `data.frame`.
#'
#' @return `df`, invisibly.
#' @noRd
validate_inchikey_layers <- function(df) {
  ik <- df$inchikey
  if ("inchikey_connectivity_layer" %in% names(df)) {
    conn <- df$inchikey_connectivity_layer
    validate_regex_column(
      conn,
      col_name = "inchikey_connectivity_layer",
      pattern = INCHIKEY_CONN_PCRE,
      pattern_label = "^[A-Z]{14}$"
    )
    both <- !is.na(conn) & !is.na(ik)
    if (any(both) && !all(startsWith(ik[both], conn[both]))) {
      stop(
        "Columns 'inchikey_connectivity_layer' and 'inchikey' disagree.",
        call. = FALSE
      )
    }
  }
  if ("inchikey_no_stereo" %in% names(df)) {
    ns <- df$inchikey_no_stereo
    validate_regex_column(
      ns,
      col_name = "inchikey_no_stereo",
      pattern = INCHIKEY_NO_STEREO_PCRE,
      pattern_label = "^[A-Z]{14}(-[A-Z]{10})?-[A-Z]$"
    )
    both <- !is.na(ns) & !is.na(ik)
    if (any(both)) {
      ns_b <- ns[both]
      ik_b <- ik[both]
      if (
        !all(startsWith(ik_b, substr(ns_b, 1L, 14L))) ||
          !all(endsWith(ns_b, substr(ik_b, 27L, 27L)))
      ) {
        stop(
          "Columns 'inchikey_no_stereo' and 'inchikey' disagree.",
          call. = FALSE
        )
      }
    }
  }
  invisible(df)
}

#' Validate adduct charge consistency with `polarity` and `precursorCharge`
#'
#' @param df Spectral `data.frame`.
#' @param check_types Logical scalar; when `TRUE`, checks column types before
#'   comparing parsed charges.
#'
#' @return `df`, invisibly.
#' @noRd
validate_adduct_chemistry <- function(df, check_types = FALSE) {
  if (!"adduct" %in% names(df)) {
    return(invisible(df))
  }
  if (isTRUE(check_types)) {
    validate_adduct_column(df$adduct)
  }
  ad_chg <- parse_adduct_charge(df$adduct)
  if ("polarity" %in% names(df)) {
    if (isTRUE(check_types)) {
      validate_polarity_column(df$polarity)
    }
    pol_parsed <- parse_polarity_values(df$polarity)
    bad_pol <- !is.na(ad_chg) &
      !is.na(pol_parsed) &
      ((pol_parsed == 1L & ad_chg < 0L) | (pol_parsed == 0L & ad_chg > 0L))
    if (any(bad_pol)) {
      stop(
        "Inconsistent 'adduct' and 'polarity': adduct terminal charge sign ",
        "contradicts polarity.",
        call. = FALSE
      )
    }
  }
  if ("precursorCharge" %in% names(df)) {
    if (isTRUE(check_types)) {
      validate_charge_column(df$precursorCharge)
    }
    chg <- df$precursorCharge
    if (any(!is.na(ad_chg) & !is.na(chg) & chg != ad_chg)) {
      stop(
        "Inconsistent 'adduct' and 'precursorCharge': adduct terminal charge ",
        "contradicts precursorCharge.",
        call. = FALSE
      )
    }
  }
  invisible(df)
}

#' Validate an `adduct` character column for non-blank entries
#'
#' Deduplicates non-`NA` entries before scanning with `NON_WS_PCRE`.
#'
#' @param ad Vector to check.
#'
#' @return `ad`, invisibly.
#' @noRd
validate_adduct_column <- function(ad) {
  if (!is.character(ad)) {
    stop("Column 'adduct' must be character.", call. = FALSE)
  }
  u <- unique(ad)
  u <- u[!is.na(u)]
  if (length(u) > 0L && !all(grepl(NON_WS_PCRE, u, perl = TRUE))) {
    stop("Non-NA values in 'adduct' must be non-empty strings.", call. = FALSE)
  }
  invisible(ad)
}

#' Validate a `collision_energy` column (numeric >= 0 or non-blank character)
#'
#' @param ce Vector to check.
#'
#' @return `ce`, invisibly.
#' @noRd
validate_ce_column <- function(ce) {
  if (is.numeric(ce)) {
    return(validate_numeric_column(
      ce,
      col_name = "collision_energy",
      predicate = function(v) v >= 0,
      detail = "finite and >= 0",
      min_bound = 0,
      strict_min = FALSE
    ))
  }
  if (is.character(ce)) {
    u <- unique(ce)
    u <- u[!is.na(u)]
    if (length(u) > 0L && !all(grepl(NON_WS_PCRE, u, perl = TRUE))) {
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

#' Validate a `polarity` column
#'
#' Accepts numeric/integer values in \eqn{\{-1, 0, 1\}}{\{-1, 0, 1\}},
#' character labels in `POLARITY_POS`/`POLARITY_NEG`, or all-`NA` logical
#' vectors.
#'
#' @param pol Vector to check.
#'
#' @return `pol`, invisibly.
#' @noRd
validate_polarity_column <- function(pol) {
  if (is.numeric(pol)) {
    if (is.integer(pol)) {
      if (length(pol) > 0L) {
        if (anyNA(pol)) {
          if (any(!is.na(pol) & pol != -1L & pol != 0L & pol != 1L)) {
            stop(
              "Non-NA values in 'polarity' must be in {-1, 0, 1}.",
              call. = FALSE
            )
          }
        } else {
          rng <- range(pol)
          if (rng[1L] < -1L || rng[2L] > 1L) {
            stop(
              "Non-NA values in 'polarity' must be in {-1, 0, 1}.",
              call. = FALSE
            )
          }
        }
      }
      return(invisible(pol))
    }
    return(validate_numeric_column(
      pol,
      col_name = "polarity",
      predicate = function(v) v %in% c(-1, 0, 1),
      detail = "in {-1, 0, 1}"
    ))
  }
  if (is.character(pol)) {
    u <- unique(pol)
    u <- u[!is.na(u)]
    if (length(u) > 0L) {
      pol_valid <- tolower(u)
      if (!all(pol_valid %in% c(POLARITY_POS, POLARITY_NEG))) {
        stop(
          "Character values in 'polarity' must be positive/negative.",
          call. = FALSE
        )
      }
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

#' Validate harmonized spectral metadata columns
#'
#' Verifies presence of `SCHEMA_REQUIRED_META_COLS` and at least one column in
#' `SCHEMA_POLARITY_COLS`, enforces strict positivity on `precursor_mz`,
#' `precursorMz`, and (when present) `exact_mass`, checks `precursor_mz`/
#' `precursorMz` agreement within \eqn{10^{-6}\text{ Da}}{1e-6 Da}
#' (short-circuiting via [base::identical()] when both share one SEXP), and
#' validates `inchikey`, optional `inchikey_connectivity_layer` and
#' `inchikey_no_stereo`, `adduct`, `collision_energy`, and (when
#' `check_polarity = TRUE`) `polarity` and `precursorCharge`.
#'
#' @param df Spectral `data.frame`.
#' @param check_polarity Logical scalar (`TRUE` by default). Set to `FALSE`
#'   when `polarity` and `precursorCharge` were already validated by
#'   [harmonize_spectra_df()].
#'
#' @return `df`, invisibly.
#' @noRd
validate_metadata_columns <- function(df, check_polarity = TRUE) {
  missing_meta <- setdiff(SCHEMA_REQUIRED_META_COLS, names(df))
  if (length(missing_meta) > 0L) {
    stop(
      "Missing required metadata column(s): ",
      paste(missing_meta, collapse = ", "),
      call. = FALSE
    )
  }
  if (!any(SCHEMA_POLARITY_COLS %in% names(df))) {
    stop(
      "Metadata must include at least one of 'polarity' or 'precursorCharge'.",
      call. = FALSE
    )
  }

  validate_numeric_column(
    df$precursor_mz,
    col_name = "precursor_mz",
    predicate = function(v) v > 0,
    detail = "finite and strictly positive",
    min_bound = 0,
    strict_min = TRUE
  )
  if ("precursorMz" %in% names(df)) {
    if (!identical(df$precursor_mz, df$precursorMz)) {
      validate_numeric_column(
        df$precursorMz,
        col_name = "precursorMz",
        predicate = function(v) v > 0,
        detail = "finite and strictly positive",
        min_bound = 0,
        strict_min = TRUE
      )
      both_present <- !is.na(df$precursor_mz) & !is.na(df$precursorMz)
      if (
        any(both_present) &&
          any(
            abs(df$precursor_mz[both_present] - df$precursorMz[both_present]) >
              PRECURSOR_MZ_TOL
          )
      ) {
        stop(
          "Columns 'precursor_mz' and 'precursorMz' disagree.",
          call. = FALSE
        )
      }
    }
  }
  if ("exact_mass" %in% names(df)) {
    validate_numeric_column(
      df$exact_mass,
      col_name = "exact_mass",
      predicate = function(v) v > 0,
      detail = "finite and strictly positive",
      min_bound = 0,
      strict_min = TRUE
    )
  }
  validate_inchikey_column(df$inchikey)
  validate_inchikey_layers(df)
  validate_adduct_column(df$adduct)
  validate_ce_column(df$collision_energy)

  if (isTRUE(check_polarity)) {
    has_pol <- "polarity" %in% names(df)
    has_chg <- "precursorCharge" %in% names(df)
    if (has_pol) {
      validate_polarity_column(df$polarity)
    }
    if (has_pol && has_chg) {
      validate_polarity_charge(df$polarity, df$precursorCharge)
    } else if (has_chg) {
      validate_charge_column(df$precursorCharge)
    }
  }

  invisible(df)
}

#' Validate a prepared structure-organism pair (SOP) table
#'
#' Checks presence of `SCHEMA_SOP_COLS`, non-zero row count, and non-blank
#' non-`NA` character values in `structure_smiles` and
#' `structure_smiles_no_stereo`. Called before creating the export directory or
#' writing `.rda` files.
#'
#' @param prepared_df A `data.frame` read from `*_prepared.tsv.gz`.
#' @param lib_id Library identifier used in error messages.
#'
#' @return `prepared_df`, invisibly.
#' @noRd
validate_prepared_sop_df <- function(prepared_df, lib_id) {
  missing_sop <- setdiff(SCHEMA_SOP_COLS, names(prepared_df))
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
  for (col_nm in c("structure_smiles", "structure_smiles_no_stereo")) {
    smiles <- prepared_df[[col_nm]]
    if (
      !is.character(smiles) ||
        anyNA(smiles) ||
        !all(grepl(NON_WS_PCRE, unique(smiles), perl = TRUE))
    ) {
      stop(
        "Column '",
        col_nm,
        "' in prepared SOP table for '",
        lib_id,
        "' must contain non-empty character values.",
        call. = FALSE
      )
    }
  }
  invisible(prepared_df)
}

#' Validate a portable spectral library data.frame
#'
#' Checks structural integrity of peak list columns (`mz` sorted non-decreasing,
#' `intensity`), verifies that every column is 1D with length `nrow(df)`, and
#' optionally validates harmonized spectral metadata columns and bracketed
#' adduct charge consistency.
#'
#' @param df A `data.frame` containing spectral data with `mz` and `intensity`
#'   list columns.
#' @param check_metadata Logical scalar (`FALSE` by default). When `TRUE`,
#'   also validates core metadata column presence, types, and formats.
#' @param check_chemistry Logical scalar (`FALSE` by default). When `TRUE`,
#'   parses bracketed terminal charges from `adduct` and rejects sign
#'   inversions with `polarity` and multiplicity contradictions with
#'   `precursorCharge`.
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
validate_spectra_df <- function(
  df,
  check_metadata = FALSE,
  check_chemistry = FALSE
) {
  if (!is.data.frame(df)) {
    stop("df must be a data.frame.", call. = FALSE)
  }
  validate_single_flag(check_metadata, "check_metadata")
  validate_single_flag(check_chemistry, "check_chemistry")
  if (anyDuplicated(names(df))) {
    stop("df must not have duplicate column names.", call. = FALSE)
  }

  missing_peaks <- setdiff(SCHEMA_PEAK_COLS, names(df))
  if (length(missing_peaks) > 0L) {
    stop(
      "Missing required peak column(s): ",
      paste(missing_peaks, collapse = ", "),
      call. = FALSE
    )
  }

  validate_numeric_peaks(df$mz, "mz", must_be_sorted = TRUE)
  validate_numeric_peaks(df$intensity, "intensity")

  n_rows <- nrow(df)
  for (nm in names(df)) {
    col <- df[[nm]]
    if (!is.null(dim(col)) || length(col) != n_rows) {
      stop(
        "Column '",
        nm,
        "' must be a 1D vector or list of length nrow(df).",
        call. = FALSE
      )
    }
  }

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
  if (isTRUE(check_chemistry)) {
    validate_adduct_chemistry(df, check_types = !isTRUE(check_metadata))
  }

  invisible(df)
}
