test_that("load_spectral_library returns data.frame or Spectra cleanly", {
  df_neg <- load_spectral_library("multims2", polarity = "neg")
  expect_identical(class(df_neg), "data.frame")
  expect_gt(nrow(df_neg), 0L)
  expect_true(all(df_neg$precursorCharge < 0L))

  df_harm <- load_spectral_library(
    "multims2",
    polarity = "neg",
    harmonize = TRUE,
    validate = TRUE
  )
  expect_identical(class(df_harm), "data.frame")
  expect_true(all(df_harm$polarity == 0L))
  expect_true(all(df_harm$library == "multims2"))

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
})

test_that("load_prepared_structures loads SOP table and validates library", {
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
  expect_error(load_prepared_structures("unknown_lib"), "Unknown library")
})

test_that("load_dataset_object errors on missing dataset name", {
  load_obj <- getFromNamespace("load_dataset_object", "SpectRalLibRaRies")
  expect_error(load_obj("nonexistent_dataset_xyz"), "is not available")
})
