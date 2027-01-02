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
  if (n_spec == 0L) {
    cols$mz <- list()
    cols$intensity <- list()
  } else {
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
        if (!is.double(v)) {
          storage.mode(v) <- "double"
        }
        v
      })
      cols$intensity <- lapply(pks, function(m) {
        v <- m[, 2L]
        if (!is.double(v)) {
          storage.mode(v) <- "double"
        }
        v
      })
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

  backend <- Spectra::backendInitialize(Spectra::MsBackendMemory(), data = df)
  Spectra::Spectra(backend)
}
