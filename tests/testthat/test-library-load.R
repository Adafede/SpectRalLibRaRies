test_that("load_spectral_library mocks datasets and collapse_synonyms", {
  make_mock_df <- function() {
    df <- data.frame(
      adduct = c(" [M-H]- ", " [M-H]- "),
      inchikey = c(
        "ryyvlzvuvijvgh-uhfffaoysa-n",
        "zfxyfbgIufbojw-uhfffaoysa-n"
      ),
      collision_energy = c(" 20 V ", " 30 V "),
      precursor_mz = c(193.0720, 179.0564),
      precursorCharge = c(-1L, -1L),
      stringsAsFactors = FALSE
    )
    df$synonyms <- list(c(" SynA ", "SynA", "NA"), c("B", "C"))
    df$mz <- list(c(110.071, 138.066), c(124.051, 179.056))
    df$intensity <- list(c(40, 100), c(100, 60))
    df
  }

  state <- new.env(parent = emptyenv())
  state$requested <- character()
  testthat::local_mocked_bindings(
    load_dataset_object = function(ds_name) {
      state$requested <- c(state$requested, ds_name)
      if (identical(ds_name, "multims2_prepared")) {
        return(data.frame(
          structure_smiles = "C",
          structure_smiles_no_stereo = "C",
          organism_name = NA_character_,
          stringsAsFactors = FALSE
        ))
      }
      make_mock_df()
    },
    .package = "SpectRalLibRaRies"
  )

  df_raw <- load_spectral_library("multims2", polarity = "neg")
  expect_identical(class(df_raw), "data.frame")
  expect_true(is.list(df_raw$synonyms))
  expect_false("library" %in% names(df_raw))
  expect_false("polarity" %in% names(df_raw))
  expect_identical(df_raw$inchikey[1L], "ryyvlzvuvijvgh-uhfffaoysa-n")
  expect_identical(state$requested[1L], "multims2_neg")

  expect_error(
    load_spectral_library(
      "multims2",
      polarity = "neg",
      harmonize = FALSE,
      validate = TRUE
    ),
    "inchikey"
  )

  testthat::with_mocked_bindings(
    load_dataset_object = function(ds_name) {
      bad_df <- make_mock_df()
      bad_df$mz[[1L]][1L] <- -1
      bad_df
    },
    .package = "SpectRalLibRaRies",
    {
      expect_error(
        load_spectral_library(
          "multims2",
          polarity = "neg",
          as = "Spectra",
          validate = FALSE
        ),
        "finite and non-negative"
      )
    }
  )

  df_keep_syn <- load_spectral_library(
    "multims2",
    polarity = "neg",
    harmonize = TRUE,
    validate = TRUE,
    collapse_synonyms = FALSE
  )
  expect_true(is.list(df_keep_syn$synonyms))
  expect_identical(df_keep_syn$polarity, c(0L, 0L))
  expect_identical(df_keep_syn$library, c("multims2", "multims2"))

  df_coll_syn <- load_spectral_library(
    "multims2",
    polarity = "neg",
    harmonize = TRUE,
    validate = TRUE,
    collapse_synonyms = TRUE
  )
  expect_identical(df_coll_syn$synonyms, c("SynA", "B; C"))

  sp_coll_syn <- load_spectral_library(
    "multims2",
    polarity = "neg",
    as = "Spectra",
    harmonize = TRUE,
    validate = TRUE,
    collapse_synonyms = TRUE
  )
  expect_s4_class(sp_coll_syn, "Spectra")
  expect_identical(length(sp_coll_syn), 2L)

  sp_harm_noval <- load_spectral_library(
    "multims2",
    polarity = "neg",
    as = "Spectra",
    harmonize = TRUE,
    validate = FALSE
  )
  expect_s4_class(sp_harm_noval, "Spectra")
  expect_identical(length(sp_harm_noval), 2L)

  prep_mock <- load_prepared_structures("multims2")
  expect_identical(class(prep_mock), "data.frame")
  expect_identical(tail(state$requested, 1L), "multims2_prepared")

  testthat::with_mocked_bindings(
    load_dataset_object = function(ds_name) {
      bad_pol <- make_mock_df()
      bad_pol$inchikey <- c(
        "RYYVLZVUVIJVGH-UHFFFAOYSA-N",
        "ZFXYFBGIUFBOJW-UHFFFAOYSA-N"
      )
      bad_pol$polarity <- c(1L, 1L)
      bad_pol$precursorCharge <- c(1L, 1L)
      bad_pol
    },
    .package = "SpectRalLibRaRies",
    {
      expect_error(
        load_spectral_library(
          "multims2",
          polarity = "neg",
          harmonize = FALSE,
          validate = TRUE
        ),
        "Inconsistent 'polarity'"
      )
    }
  )

  testthat::with_mocked_bindings(
    load_dataset_object = function(ds_name) {
      unk_pol <- make_mock_df()
      unk_pol$inchikey <- c(
        "RYYVLZVUVIJVGH-UHFFFAOYSA-N",
        "ZFXYFBGIUFBOJW-UHFFFAOYSA-N"
      )
      unk_pol$polarity <- c(-1L, NA_integer_)
      unk_pol
    },
    .package = "SpectRalLibRaRies",
    {
      ok_unk <- load_spectral_library(
        "multims2",
        polarity = "neg",
        harmonize = FALSE,
        validate = TRUE
      )
      expect_identical(nrow(ok_unk), 2L)
    }
  )
})

test_that("load_spectral_library returns data.frame or Spectra cleanly", {
  testthat::skip_if_not(
    "multims2_neg" %in%
      utils::data(package = "SpectRalLibRaRies")$results[, "Item"],
    "Shipped datasets are not installed."
  )

  df_neg <- load_spectral_library("multims2", polarity = "neg")
  expect_identical(class(df_neg), "data.frame")
  expect_gt(nrow(df_neg), 0L)
  expect_true(all(df_neg$precursorCharge < 0L))

  df_harm <- load_spectral_library(
    "multims2",
    polarity = "neg",
    harmonize = TRUE,
    validate = TRUE,
    collapse_synonyms = TRUE
  )
  expect_identical(class(df_harm), "data.frame")
  expect_true(all(df_harm$polarity == 0L))
  expect_true(all(df_harm$library == "multims2"))
  expect_true(is.character(df_harm$synonyms))

  sp_pos <- load_spectral_library(
    "multims2",
    polarity = "pos",
    as = "Spectra"
  )
  expect_s4_class(sp_pos, "Spectra")
  expect_gt(length(sp_pos), 0L)

  sp_harm <- load_spectral_library(
    "multims2",
    polarity = "neg",
    as = "Spectra",
    harmonize = TRUE,
    validate = TRUE
  )
  expect_s4_class(sp_harm, "Spectra")
  expect_identical(length(sp_harm), nrow(df_neg))

  rm(df_neg, df_harm, sp_pos, sp_harm)
  gc(FALSE)
})

test_that("load_spectral_library validates arguments", {
  expect_error(load_spectral_library("unknown_lib"), "Unknown library")
  expect_error(
    load_spectral_library("multims2", polarity = "neutral"),
    "should be one of"
  )
  expect_error(
    load_spectral_library("multims2", as = "list"),
    "should be one of"
  )
  expect_error(
    load_spectral_library("multims2", harmonize = NA),
    "harmonize"
  )
  expect_error(
    load_spectral_library("multims2", validate = "yes"),
    "validate"
  )
  expect_error(
    load_spectral_library("multims2", collapse_synonyms = NA),
    "collapse_synonyms"
  )
  expect_error(
    load_spectral_library("multims2", collapse_synonyms = "yes"),
    "collapse_synonyms"
  )
  expect_error(
    load_spectral_library("multims2", collapse_synonyms = c(TRUE, FALSE)),
    "collapse_synonyms"
  )
  expect_error(
    load_spectral_library(
      "multims2",
      harmonize = FALSE,
      collapse_synonyms = TRUE
    ),
    "requires harmonize = TRUE"
  )
})

test_that("load_prepared_structures loads SOP table and validates library", {
  expect_error(load_prepared_structures("unknown_lib"), "Unknown library")

  testthat::skip_if_not(
    "multims2_prepared" %in%
      utils::data(package = "SpectRalLibRaRies")$results[, "Item"],
    "Shipped datasets are not installed."
  )

  prep <- load_prepared_structures("multims2")
  expect_identical(class(prep), "data.frame")
  expect_gt(nrow(prep), 0L)
  expect_true(all(
    c(
      "structure_smiles",
      "structure_smiles_no_stereo",
      "organism_name"
    ) %in%
      names(prep)
  ))
})

test_that("load_dataset_object returns object or errors if missing", {
  load_obj <- getFromNamespace("load_dataset_object", "SpectRalLibRaRies")
  expect_error(load_obj("nonexistent_dataset_xyz"), "is not available")

  expected_df <- data.frame(x = 1L)
  testthat::local_mocked_bindings(
    data = function(list, package, envir) {
      assign(list, expected_df, envir = envir)
      invisible(list)
    },
    .package = "utils"
  )
  expect_identical(load_obj("mocked_dataset"), expected_df)

  # Only 'not found' warnings are muffled; other warnings propagate
  testthat::local_mocked_bindings(
    data = function(list, package, envir) {
      warning("unrelated data warning")
      assign(list, expected_df, envir = envir)
      invisible(list)
    },
    .package = "utils"
  )
  expect_warning(load_obj("mocked_dataset"), "unrelated data warning")
})
