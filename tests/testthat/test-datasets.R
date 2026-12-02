load_pkg_dataset <- function(name) {
  e <- new.env(parent = emptyenv())
  utils::data(list = name, package = "SpectRalLibRaRies", envir = e)
  e[[name]]
}

test_that("all 21 expected datasets are registered in the package index", {
  prefixes <- library_registry()$dataset_prefix
  expected <- as.vector(outer(prefixes, c("_pos", "_neg", "_prepared"), paste0))
  available <- utils::data(package = "SpectRalLibRaRies")$results[, "Item"]
  expect_true(all(expected %in% available))
})

test_that("representative polarity datasets satisfy spectral invariants", {
  for (ds in c("multims2_neg", "multims2_pos")) {
    df <- load_pkg_dataset(ds)
    expect_identical(class(df), "data.frame")
    expect_gt(nrow(df), 0L)
    expect_true(all(lengths(df$mz) > 0L))
    expect_identical(validate_spectra_df(df, check_metadata = TRUE), df)

    if (endsWith(ds, "_pos")) {
      expect_true(all(df$precursorCharge > 0L))
    } else {
      expect_true(all(df$precursorCharge < 0L))
    }

    slice <- df[seq_len(min(25L, nrow(df))), , drop = FALSE]
    sp <- df_to_spectra(slice)
    restored <- spectra_to_df(sp)
    expect_identical(nrow(restored), nrow(slice))
    expect_identical(restored$mz, slice$mz)
    expect_identical(restored$intensity, slice$intensity)
    rm(df, slice, sp, restored)
    gc(FALSE)
  }
})

test_that("massbank_neg passes strict metadata checks after harmonization", {
  df <- load_pkg_dataset("massbank_neg")
  expect_identical(class(df), "data.frame")
  expect_gt(nrow(df), 0L)
  expect_true(all(lengths(df$mz) > 0L))
  expect_true(all(df$precursorCharge < 0L))
  expect_identical(validate_spectra_df(df, check_metadata = FALSE), df)

  harm <- harmonize_spectra_df(df, polarity = "neg", library = "massbank")
  expect_identical(validate_spectra_df(harm, check_metadata = TRUE), harm)
  rm(df, harm)
  gc(FALSE)
})

test_that("all prepared structure datasets satisfy SOP schema invariants", {
  req_cols <- c(
    "structure_smiles",
    "structure_smiles_no_stereo",
    "organism_name"
  )
  for (prefix in library_registry()$dataset_prefix) {
    ds <- paste0(prefix, "_prepared")
    df <- load_pkg_dataset(ds)
    expect_identical(class(df), "data.frame")
    expect_gt(nrow(df), 0L)
    expect_true(all(req_cols %in% names(df)))
    expect_type(df$structure_smiles, "character")
    expect_false(anyNA(df$structure_smiles))
    expect_true(all(nzchar(df$structure_smiles)))
    rm(df)
    gc(FALSE)
  }
})
