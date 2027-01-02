#' Convert Spectra object to portable data.frame
#'
#' Converts a `Spectra` object to a plain `data.frame` where metadata columns
#' are preserved (converting S4 `List` columns via `as.list()` and other S4
#' columns such as `S4Vectors::Rle` via `as.vector()`) and peak vectors (`mz`,
#' `intensity`, plus any extra `peaksVariables()`) are stored as list columns.
#'
#' @param spectra A `Spectra` object.
#'
#' @return A `data.frame` with metadata columns plus `mz` and `intensity` as
#'   list columns (one entry per spectrum).
#'
#' @seealso [df_to_spectra()], [validate_spectra_df()]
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
  is_s4_list <- vapply(cols, inherits, logical(1), "List", USE.NAMES = FALSE)
  if (any(is_s4_list)) {
    cols[is_s4_list] <- lapply(cols[is_s4_list], as.list)
  }
  is_s4_other <- vapply(cols, isS4, logical(1), USE.NAMES = FALSE)
  if (any(is_s4_other)) {
    cols[is_s4_other] <- lapply(cols[is_s4_other], as.vector)
  }
  if (n_spec == 0L) {
    cols$mz <- list()
    cols$intensity <- list()
  } else {
    extra_pk_vars <- setdiff(Spectra::peaksVariables(spectra), SCHEMA_PEAK_COLS)
    pks <- Spectra::peaksData(
      spectra,
      columns = SCHEMA_PEAK_COLS,
      return.type = "list"
    )
    if (all(vapply(pks, is.double, logical(1), USE.NAMES = FALSE))) {
      cols$mz <- lapply(pks, `[`, quote(expr = ), 1L)
      cols$intensity <- lapply(pks, `[`, quote(expr = ), 2L)
    } else {
      cols$mz <- lapply(pks, function(m) {
        v <- m[, 1L]
        storage.mode(v) <- "double"
        v
      })
      cols$intensity <- lapply(pks, function(m) {
        v <- m[, 2L]
        storage.mode(v) <- "double"
        v
      })
    }
    for (pv in extra_pk_vars) {
      ex_pks <- Spectra::peaksData(spectra, columns = pv, return.type = "list")
      cols[[pv]] <- lapply(ex_pks, `[`, quote(expr = ), 1L)
    }
  }

  attr(cols, "row.names") <- .set_row_names(n_spec)
  class(cols) <- "data.frame"
  cols
}

#' Convert data.frame back to Spectra object
#'
#' Reconstructs a `Spectra` object backed by `Spectra::MsBackendMemory()` from
#' a portable `data.frame` containing `mz` and `intensity` list columns along
#' with metadata columns. Backfills `precursorMz` from numeric `precursor_mz`,
#' normalizes `polarity` and `precursorCharge` to `integer`, and guards against
#' `MsBackendMemory`'s missing `drop = FALSE` on minimal metadata tables.
#'
#' @param df A `data.frame` with metadata columns plus `mz` and `intensity` as
#'   list columns.
#' @param validate Logical scalar (`TRUE` by default). When `TRUE`, validates
#'   peak structure with [validate_spectra_df()] before constructing the
#'   `Spectra` object.
#'
#' @return A `Spectra` object.
#'
#' @seealso [spectra_to_df()], [validate_spectra_df()],
#'   [load_spectral_library()]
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
  } else if (!is.data.frame(df) || !all(SCHEMA_PEAK_COLS %in% names(df))) {
    stop(
      "df must be a data.frame containing 'mz' and 'intensity' columns.",
      call. = FALSE
    )
  }

  data <- df
  n_rows <- nrow(data)
  if ("precursor_mz" %in% names(data) && is.numeric(data$precursor_mz)) {
    pmz_s <- as.double(data$precursor_mz)
    if (
      !"precursorMz" %in% names(data) ||
        (is.logical(data$precursorMz) && all(is.na(data$precursorMz)))
    ) {
      data$precursorMz <- pmz_s
    } else if (is.numeric(data$precursorMz)) {
      pmz_c <- if (is.double(data$precursorMz)) {
        data$precursorMz
      } else {
        as.double(data$precursorMz)
      }
      if (!identical(pmz_s, pmz_c)) {
        if (isTRUE(validate)) {
          both <- !is.na(pmz_s) & !is.na(pmz_c)
          if (
            any(both) &&
              any(
                abs(pmz_s[both] - pmz_c[both]) > PRECURSOR_MZ_TOL,
                na.rm = TRUE
              )
          ) {
            stop(
              "Columns 'precursor_mz' and 'precursorMz' disagree.",
              call. = FALSE
            )
          }
        }
        na_c <- is.na(pmz_c)
        if (any(na_c)) {
          pmz_c[na_c] <- pmz_s[na_c]
        }
      }
      data$precursorMz <- pmz_c
    } else if (isTRUE(validate)) {
      stop("Column 'precursorMz' must be numeric.", call. = FALSE)
    }
  }
  if ("polarity" %in% names(data)) {
    if (isTRUE(validate)) {
      validate_polarity_column(data$polarity)
    }
    if (!is.integer(data$polarity)) {
      data$polarity <- parse_polarity_values(data$polarity)
    }
  }
  if ("precursorCharge" %in% names(data)) {
    if (is.logical(data$precursorCharge) && all(is.na(data$precursorCharge))) {
      data$precursorCharge <- rep.int(NA_integer_, n_rows)
    } else {
      if (isTRUE(validate)) {
        validate_charge_column(data$precursorCharge)
      }
      if (!is.integer(data$precursorCharge)) {
        data$precursorCharge <- as.integer(data$precursorCharge)
      }
    }
  }
  if (
    sum(!names(data) %in% c(SCHEMA_PEAK_COLS, "dataStorage")) == 0L ||
      (n_rows == 0L && sum(!names(data) %in% SCHEMA_PEAK_COLS) == 1L)
  ) {
    if (!"dataStorage" %in% names(data)) {
      data$dataStorage <- rep.int("<memory>", n_rows)
    }
    if (!"dataOrigin" %in% names(data)) {
      data$dataOrigin <- rep.int(NA_character_, n_rows)
    }
  }

  backend <- Spectra::backendInitialize(Spectra::MsBackendMemory(), data = data)
  Spectra::Spectra(backend)
}
