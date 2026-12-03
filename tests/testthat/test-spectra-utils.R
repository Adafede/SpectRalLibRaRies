make_valid_spectra_df <- function() {
  df <- data.frame(
    compound_id = c("CMPD1", "CMPD2"),
    name = c("Caffeine", "Theophylline"),
    precursor_mz = c(195.0877, 181.0720),
    adduct = c("[M+H]+", "[M+H]+"),
    inchikey = c(
      "RYYVLZVUVIJVGH-UHFFFAOYSA-N",
      "ZFXYFBGIUFBOJW-UHFFFAOYSA-N"
    ),
    collision_energy = c("20 V", "30 V"),
    polarity = c(1L, 1L),
    precursorCharge = c(1L, 1L),
    stringsAsFactors = FALSE
  )
  df$mz <- list(c(110.071, 138.066, 195.088), c(124.051, 181.072))
  df$intensity <- list(c(40, 100, 80), c(100, 60))
  df
}

test_that("spectra_to_df and df_to_spectra round-trip rows cleanly", {
  df <- make_valid_spectra_df()
  sp <- df_to_spectra(df)
  expect_s4_class(sp, "Spectra")
  expect_identical(length(sp), 2L)

  restored <- spectra_to_df(sp)
  expect_identical(class(restored), "data.frame")
  expect_identical(nrow(restored), 2L)
  expect_identical(restored$mz, df$mz)
  expect_identical(restored$intensity, df$intensity)
  expect_identical(restored$inchikey, df$inchikey)

  df_one <- df[1L, , drop = FALSE]
  sp_one <- df_to_spectra(df_one)
  restored_one <- spectra_to_df(sp_one)
  expect_identical(nrow(restored_one), 1L)
  expect_identical(restored_one$mz, df_one$mz)
  expect_identical(restored_one$intensity, df_one$intensity)

  df_empty <- df[0L, , drop = FALSE]
  sp_empty <- df_to_spectra(df_empty)
  expect_identical(length(sp_empty), 0L)
  restored_empty <- spectra_to_df(sp_empty)
  expect_identical(nrow(restored_empty), 0L)
  expect_true(is.list(restored_empty$mz))
  expect_true(is.list(restored_empty$intensity))
})

test_that("df_to_spectra and spectra_to_df preserve list-column metadata", {
  df <- make_valid_spectra_df()
  df$synonyms <- list(c("1,3,7-Trimethylxanthine", "Guaranine"), "1,3-DMX")
  sp <- df_to_spectra(df)
  restored <- spectra_to_df(sp)
  expect_identical(restored$synonyms, df$synonyms)
})

test_that("spectra_to_df and df_to_spectra validate structural inputs", {
  expect_error(spectra_to_df("not_spectra"), "Spectra object")
  expect_error(
    df_to_spectra(list(mz = list(), intensity = list())),
    "data.frame"
  )

  df <- make_valid_spectra_df()
  expect_error(df_to_spectra(df, validate = NA), "validate")
  expect_error(
    df_to_spectra(df[, setdiff(names(df), "intensity"), drop = FALSE]),
    "intensity"
  )

  bad_type <- df
  bad_type$mz <- c(100, 200)
  expect_error(df_to_spectra(bad_type), "list column")

  bad_elem <- df
  bad_elem$mz[[1L]] <- c("100", "200")
  expect_error(df_to_spectra(bad_elem), "numeric vectors")

  bad_len <- df
  bad_len$intensity[[1L]] <- c(10, 20)
  expect_error(df_to_spectra(bad_len), "equal lengths")

  for (bad_val in list(NA_real_, NaN, Inf, -Inf, -1)) {
    bad_mz <- df
    bad_mz$mz[[1L]][1L] <- bad_val
    expect_error(validate_spectra_df(bad_mz), "finite and non-negative")

    bad_int <- df
    bad_int$intensity[[2L]][1L] <- bad_val
    expect_error(validate_spectra_df(bad_int), "finite and non-negative")
  }
})

test_that("validate_spectra_df enforces metadata invariants when requested", {
  df <- make_valid_spectra_df()
  expect_identical(validate_spectra_df(df, check_metadata = TRUE), df)
  expect_error(validate_spectra_df(df, check_metadata = NA), "check_metadata")

  for (req_col in c("precursor_mz", "adduct", "inchikey", "collision_energy")) {
    missing_df <- df[, setdiff(names(df), req_col), drop = FALSE]
    expect_error(
      validate_spectra_df(missing_df, check_metadata = TRUE),
      req_col
    )
  }

  no_pol_df <- df[,
    setdiff(names(df), c("polarity", "precursorCharge")),
    drop = FALSE
  ]
  expect_error(
    validate_spectra_df(no_pol_df, check_metadata = TRUE),
    "polarity"
  )

  for (bad_pmz in c(0, -5, NaN, Inf)) {
    bad_df <- df
    bad_df$precursor_mz[1L] <- bad_pmz
    expect_error(
      validate_spectra_df(bad_df, check_metadata = TRUE),
      "precursor_mz"
    )
  }

  for (bad_ik in c("", "INVALID", "ryyvlzvuvijvgh-uhfffaoysa-n")) {
    bad_df <- df
    bad_df$inchikey[1L] <- bad_ik
    expect_error(validate_spectra_df(bad_df, check_metadata = TRUE), "inchikey")
  }

  bad_adduct <- df
  bad_adduct$adduct[1L] <- "   "
  expect_error(validate_spectra_df(bad_adduct, check_metadata = TRUE), "adduct")

  bad_ce_chr <- df
  bad_ce_chr$collision_energy[1L] <- " "
  expect_error(
    validate_spectra_df(bad_ce_chr, check_metadata = TRUE),
    "collision_energy"
  )

  bad_ce_num <- df
  bad_ce_num$collision_energy <- c(-10, 20)
  expect_error(
    validate_spectra_df(bad_ce_num, check_metadata = TRUE),
    "collision_energy"
  )

  ok_ce_num <- df
  ok_ce_num$collision_energy <- c(0, 20)
  expect_identical(
    validate_spectra_df(ok_ce_num, check_metadata = TRUE),
    ok_ce_num
  )

  bad_pol <- df
  bad_pol$polarity <- c(2L, 1L)
  expect_error(validate_spectra_df(bad_pol, check_metadata = TRUE), "polarity")

  bad_chg <- df
  bad_chg$precursorCharge <- c(0L, 1L)
  expect_error(
    validate_spectra_df(bad_chg, check_metadata = TRUE),
    "precursorCharge"
  )

  na_opt <- df
  na_opt$inchikey[1L] <- NA_character_
  na_opt$adduct[2L] <- NA_character_
  na_opt$collision_energy[1L] <- NA_character_
  expect_identical(validate_spectra_df(na_opt, check_metadata = TRUE), na_opt)
})

test_that("harmonize_spectra_df normalizes fields, polarity, and edge cases", {
  raw_df <- data.frame(
    adduct = c(" [M+H]+ ", "NA"),
    inchikey = c("ryyvlzvuvijvgh-uhfffaoysa-n", ""),
    inchikey_connectivity_layer = c(NA_character_, "null"),
    collision_energy = c(" 20 V ", "N/A"),
    precursor_mz = c(NA_real_, 181.0720),
    precursorMz = c(195.0877, NA_real_),
    precursorCharge = c(NA_integer_, 2L),
    stringsAsFactors = FALSE
  )
  raw_df$mz <- list(c(110.071, 138.066), c(124.051, 181.072))
  raw_df$intensity <- list(c(40, 100), c(100, 60))

  harm <- harmonize_spectra_df(raw_df, polarity = "pos", library = "testlib")
  expect_identical(harm$adduct, c("[M+H]+", NA_character_))
  expect_identical(
    harm$inchikey,
    c("RYYVLZVUVIJVGH-UHFFFAOYSA-N", NA_character_)
  )
  expect_identical(
    harm$inchikey_connectivity_layer,
    c("RYYVLZVUVIJVGH", NA_character_)
  )
  expect_identical(harm$collision_energy, c("20 V", NA_character_))
  expect_equal(harm$precursor_mz, c(195.0877, 181.0720))
  expect_equal(harm$precursorMz, c(195.0877, 181.0720))
  expect_identical(harm$polarity, c(1L, 1L))
  expect_identical(harm$precursorCharge, c(1L, 2L))
  expect_identical(harm$library, c("testlib", "testlib"))
  expect_identical(validate_spectra_df(harm, check_metadata = TRUE), harm)

  raw_neg_df <- raw_df
  raw_neg_df$precursorCharge <- c(NA_integer_, -2L)
  harm_neg <- harmonize_spectra_df(raw_neg_df, polarity = "negative")
  expect_identical(harm_neg$polarity, c(0L, 0L))
  expect_identical(harm_neg$precursorCharge, c(-1L, -2L))
  expect_error(
    harmonize_spectra_df(raw_df, polarity = "negative"),
    "precursorCharge"
  )

  empty_harm <- harmonize_spectra_df(
    raw_df[0L, , drop = FALSE],
    polarity = "pos",
    library = "testlib"
  )
  expect_identical(nrow(empty_harm), 0L)
  expect_identical(empty_harm$polarity, integer(0))

  expect_error(harmonize_spectra_df(raw_df, polarity = "neutral"), "polarity")
  expect_error(harmonize_spectra_df(raw_df, library = ""), "library")
})
