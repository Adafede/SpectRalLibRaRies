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

load_dataset_object <- function(ds_name) {
  env <- new.env(parent = emptyenv())
  suppressWarnings(utils::data(
    list = ds_name,
    package = "SpectRalLibRaRies",
    envir = env
  ))
  if (!exists(ds_name, envir = env, inherits = FALSE)) {
    stop(
      "Dataset '",
      ds_name,
      "' is not available in SpectRalLibRaRies.",
      call. = FALSE
    )
  }
  get(ds_name, envir = env, inherits = FALSE)
}

#' Load a shipped spectral library dataset
#'
#' Validates `library` against [library_registry()], loads the requested
#' `<dataset_prefix>_<polarity>` dataset into an isolated environment via
#' [utils::data()], optionally harmonizes and validates metadata, and returns
#' either a plain `data.frame` or a `Spectra` object.
#'
#' @param library Character scalar identifying a library in
#'   [library_registry()].
#' @param polarity Ionization polarity (`"pos"` or `"neg"`).
#' @param as Output representation (`"df"` for a base `data.frame`, or
#'   `"Spectra"` for a `Spectra` object via [df_to_spectra()]).
#' @param harmonize Logical scalar (`FALSE` by default). When `TRUE`, runs
#'   [harmonize_spectra_df()] with `polarity` and `library = spec$nam_lib`.
#' @param validate Logical scalar (`FALSE` by default). When `TRUE`, validates
#'   peaks and metadata via [validate_spectra_df()] with
#'   `check_metadata = TRUE`.
#' @param collapse_synonyms Logical scalar (`FALSE` by default). Forwarded to
#'   [harmonize_spectra_df()] when `harmonize = TRUE` to collapse list-column
#'   `synonyms` into semicolon-delimited character strings (`"; "` separator).
#'   Setting `collapse_synonyms = TRUE` when `harmonize = FALSE` raises an
#'   error.
#'
#' @return A `data.frame` when `as = "df"`, or a `Spectra` object when
#'   `as = "Spectra"`.
#'
#' @seealso [load_prepared_structures()], [harmonize_spectra_df()],
#'   [validate_spectra_df()], [df_to_spectra()]
#'
#' @examples
#' df <- load_spectral_library("multims2", polarity = "neg")
#' nrow(df)
#'
#' sp <- load_spectral_library("multims2", polarity = "neg", as = "Spectra")
#' length(sp)
#'
#' \donttest{
#' gnps <- load_spectral_library(
#'   "gnps",
#'   polarity = "pos",
#'   as = "Spectra",
#'   harmonize = TRUE,
#'   collapse_synonyms = TRUE
#' )
#' length(gnps)
#' }
#'
#' @export
load_spectral_library <- function(
  library,
  polarity = c("pos", "neg"),
  as = c("df", "Spectra"),
  harmonize = FALSE,
  validate = FALSE,
  collapse_synonyms = FALSE
) {
  spec <- get_library_spec(library)
  polarity <- match.arg(polarity)
  as <- match.arg(as)
  validate_single_flag(harmonize, "harmonize")
  validate_single_flag(validate, "validate")
  validate_single_flag(collapse_synonyms, "collapse_synonyms")
  if (isTRUE(collapse_synonyms) && !isTRUE(harmonize)) {
    stop(
      "collapse_synonyms = TRUE requires harmonize = TRUE.",
      call. = FALSE
    )
  }

  ds_name <- paste0(spec$dataset_prefix, "_", polarity)
  df <- load_dataset_object(ds_name)

  processed <- process_spectra_df(
    df = df,
    polarity = polarity,
    library_name = spec$nam_lib,
    harmonize = harmonize,
    validate = validate,
    collapse_synonyms = collapse_synonyms
  )
  df <- processed$df
  peaks_validated <- processed$peaks_validated

  if (identical(as, "Spectra")) {
    return(df_to_spectra(df, validate = !peaks_validated))
  }
  df
}

#' Load a prepared chemical structure table
#'
#' Validates `library` against [library_registry()] and loads its
#' `<dataset_prefix>_prepared` structure-organism pair table into an isolated
#' environment via [utils::data()].
#'
#' @inheritParams load_spectral_library
#'
#' @return A plain `data.frame` with columns `structure_smiles`,
#'   `structure_smiles_no_stereo`, and `organism_name`.
#'
#' @seealso [load_spectral_library()], [library_registry()]
#'
#' @examples
#' prep <- load_prepared_structures("multims2")
#' head(prep)
#'
#' \donttest{
#' gnps_prep <- load_prepared_structures("gnps")
#' nrow(gnps_prep)
#' }
#'
#' @export
load_prepared_structures <- function(library) {
  spec <- get_library_spec(library)
  ds_name <- paste0(spec$dataset_prefix, "_prepared")
  load_dataset_object(ds_name)
}
