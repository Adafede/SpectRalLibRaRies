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

  sp_noval <- df_to_spectra(df, validate = FALSE)
  expect_s4_class(sp_noval, "Spectra")
  expect_error(
    df_to_spectra(list(mz = list(), intensity = list()), validate = FALSE),
    "containing 'mz' and 'intensity'"
  )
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
    validate_spectra_df(list(mz = list(), intensity = list())),
    "df must be a data.frame"
  )
  expect_error(
    df_to_spectra(list(mz = list(), intensity = list())),
    "data.frame"
  )

  df <- make_valid_spectra_df()
  expect_error(df_to_spectra(df, validate = NA), "validate")
  expect_error(
    df_to_spectra(df[, setdiff(names(df), "intensity"), drop = FALSE]),
    "Missing required peak column\\(s\\): intensity"
  )

  expect_error(validate_spectra_df(df[0L, , drop = FALSE]), regexp = NA)
  no_meta_df <- df[, c("mz", "intensity"), drop = FALSE]
  expect_identical(validate_spectra_df(no_meta_df), no_meta_df)

  one_peak_bad <- df[1L, , drop = FALSE]
  one_peak_bad$mz <- list(-0.5)
  one_peak_bad$intensity <- list(10)
  expect_error(validate_spectra_df(one_peak_bad), "finite and non-negative")

  zero_peak_ok <- df[1L, , drop = FALSE]
  zero_peak_ok$mz <- list(c(0, 100))
  zero_peak_ok$intensity <- list(c(0, 50))
  expect_identical(validate_spectra_df(zero_peak_ok), zero_peak_ok)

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

test_that("validate_numeric_peaks handles chunked iteration accurately", {
  val_peaks <- getFromNamespace("validate_numeric_peaks", "SpectRalLibRaRies")
  good_col <- list(c(10, 20), numeric(0), c(30, 40), 50, c(60, 70))
  expect_identical(val_peaks(good_col, "mz", chunk_size = 2L), good_col)

  bad_col <- good_col
  bad_col[[5L]] <- c(60, -1)
  expect_error(
    val_peaks(bad_col, "mz", chunk_size = 2L),
    "finite and non-negative"
  )
})

test_that("validate_spectra_df enforces metadata invariants when requested", {
  df <- make_valid_spectra_df()
  expect_identical(validate_spectra_df(df, check_metadata = TRUE), df)
  expect_error(validate_spectra_df(df, check_metadata = NA), "check_metadata")

  for (req_col in c("precursor_mz", "adduct", "inchikey", "collision_energy")) {
    missing_df <- df[, setdiff(names(df), req_col), drop = FALSE]
    expect_error(
      validate_spectra_df(missing_df, check_metadata = TRUE),
      paste0("Missing required metadata column\\(s\\): ", req_col)
    )
  }

  no_chg_ok <- df[, setdiff(names(df), "precursorCharge"), drop = FALSE]
  expect_identical(
    validate_spectra_df(no_chg_ok, check_metadata = TRUE),
    no_chg_ok
  )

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

  bad_pmz_type <- df
  bad_pmz_type$precursor_mz <- c("195.0877", "181.0720")
  expect_error(
    validate_spectra_df(bad_pmz_type, check_metadata = TRUE),
    "Column 'precursor_mz' must be numeric"
  )

  bad_ik_type <- df
  bad_ik_type$inchikey <- c(1, 2)
  expect_error(
    validate_spectra_df(bad_ik_type, check_metadata = TRUE),
    "character"
  )

  for (bad_ik in c("", "INVALID", "ryyvlzvuvijvgh-uhfffaoysa-n")) {
    bad_df <- df
    bad_df$inchikey[1L] <- bad_ik
    expect_error(validate_spectra_df(bad_df, check_metadata = TRUE), "inchikey")
  }
  bad_ik_one <- df[1L, , drop = FALSE]
  bad_ik_one$inchikey <- "INVALID"
  expect_error(
    validate_spectra_df(bad_ik_one, check_metadata = TRUE),
    "inchikey"
  )

  bad_ad_type <- df
  bad_ad_type$adduct <- c(1, 2)
  expect_error(
    validate_spectra_df(bad_ad_type, check_metadata = TRUE),
    "character"
  )

  bad_adduct <- df[1L, , drop = FALSE]
  bad_adduct$adduct <- "   "
  expect_error(validate_spectra_df(bad_adduct, check_metadata = TRUE), "adduct")

  bad_ce_type <- df
  bad_ce_type$collision_energy <- c(TRUE, FALSE)
  expect_error(
    validate_spectra_df(bad_ce_type, check_metadata = TRUE),
    "character or numeric"
  )

  bad_ce_chr <- df[1L, , drop = FALSE]
  bad_ce_chr$collision_energy <- " "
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

  ok_pol_chr <- df
  ok_pol_chr$polarity <- c("POSITIVE", "Pos")
  expect_identical(
    validate_spectra_df(ok_pol_chr, check_metadata = TRUE),
    ok_pol_chr
  )

  bad_pol_chr <- df[1L, , drop = FALSE]
  bad_pol_chr$polarity <- "weird"
  expect_error(
    validate_spectra_df(bad_pol_chr, check_metadata = TRUE),
    "positive/negative"
  )

  bad_pol_type <- df
  bad_pol_type$polarity <- c(TRUE, FALSE)
  expect_error(
    validate_spectra_df(bad_pol_type, check_metadata = TRUE),
    "numeric, integer, or character"
  )

  bad_chg <- df
  bad_chg$precursorCharge <- c(0L, 1L)
  expect_error(
    validate_spectra_df(bad_chg, check_metadata = TRUE),
    "precursorCharge"
  )

  bad_chg_type_val <- df
  bad_chg_type_val$precursorCharge <- c("1", "1")
  expect_error(
    validate_spectra_df(bad_chg_type_val, check_metadata = TRUE),
    "Column 'precursorCharge' must be numeric"
  )

  na_pol_lgl <- df
  na_pol_lgl$polarity <- c(NA, NA)
  expect_identical(
    validate_spectra_df(na_pol_lgl, check_metadata = TRUE),
    na_pol_lgl
  )

  mismatch_pos <- df
  mismatch_pos$precursorCharge <- c(-1L, 1L)
  expect_error(
    validate_spectra_df(mismatch_pos, check_metadata = TRUE),
    "Inconsistent 'precursorCharge'"
  )

  mismatch_neg <- df
  mismatch_neg$polarity <- c("negative", "neg")
  expect_error(
    validate_spectra_df(mismatch_neg, check_metadata = TRUE),
    "Inconsistent 'precursorCharge'"
  )

  mismatch_neg_num <- df
  mismatch_neg_num$polarity <- c(0L, 0L)
  expect_error(
    validate_spectra_df(mismatch_neg_num, check_metadata = TRUE),
    "negative polarity requires negative"
  )

  mismatch_pos_chr <- df
  mismatch_pos_chr$polarity <- c(NA_character_, "pos")
  mismatch_pos_chr$precursorCharge <- c(1L, -1L)
  expect_error(
    validate_spectra_df(mismatch_pos_chr, check_metadata = TRUE),
    "positive polarity requires positive"
  )

  na_pol_neg_chg <- df
  na_pol_neg_chg$polarity <- c(NA_character_, "neg")
  na_pol_neg_chg$precursorCharge <- c(-1L, -1L)
  expect_identical(
    validate_spectra_df(na_pol_neg_chg, check_metadata = TRUE),
    na_pol_neg_chg
  )

  unknown_pol <- df
  unknown_pol$polarity <- c(-1L, -1L)
  expect_identical(
    validate_spectra_df(unknown_pol, check_metadata = TRUE),
    unknown_pol
  )

  na_opt <- df
  na_opt$inchikey[1L] <- NA_character_
  na_opt$adduct[2L] <- NA_character_
  na_opt$collision_energy[1L] <- NA_character_
  expect_identical(validate_spectra_df(na_opt, check_metadata = TRUE), na_opt)
})

test_that("harmonize_spectra_df normalizes fields, synonyms, and polarity", {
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

  raw_pos_bad <- raw_df
  raw_pos_bad$precursorCharge <- c(-1L, 2L)
  expect_error(
    harmonize_spectra_df(raw_pos_bad, polarity = "pos"),
    "precursorCharge"
  )

  no_chg_df <- raw_df[, setdiff(names(raw_df), "precursorCharge"), drop = FALSE]
  harm_no_chg <- harmonize_spectra_df(no_chg_df, polarity = "pos")
  expect_identical(harm_no_chg$precursorCharge, c(1L, 1L))

  bad_chg_type <- raw_df
  bad_chg_type$precursorCharge <- c("1", "2")
  expect_error(
    harmonize_spectra_df(bad_chg_type, polarity = "pos"),
    "precursorCharge"
  )

  only_snake <- raw_df[, setdiff(names(raw_df), "precursorMz"), drop = FALSE]
  only_snake$precursor_mz <- c(195.0877, 181.0720)
  expect_equal(
    harmonize_spectra_df(only_snake)$precursorMz,
    c(195.0877, 181.0720)
  )

  only_camel <- raw_df[, setdiff(names(raw_df), "precursor_mz"), drop = FALSE]
  only_camel$precursorMz <- c(195.0877, 181.0720)
  expect_equal(
    harmonize_spectra_df(only_camel)$precursor_mz,
    c(195.0877, 181.0720)
  )

  neither_pmz <- raw_df[,
    setdiff(names(raw_df), c("precursor_mz", "precursorMz")),
    drop = FALSE
  ]
  expect_false("precursor_mz" %in% names(harmonize_spectra_df(neither_pmz)))

  bad_pmz_snake <- raw_df
  bad_pmz_snake$precursor_mz <- c("195", "181")
  expect_error(harmonize_spectra_df(bad_pmz_snake), "precursor_mz")

  bad_pmz_camel <- raw_df
  bad_pmz_camel$precursorMz <- c("195", "181")
  expect_error(harmonize_spectra_df(bad_pmz_camel), "precursorMz")

  syn_list_df <- raw_df
  syn_list_df$synonyms <- list(c(" SynA ", "SynA", "NA"), NULL)
  expect_true(is.list(harmonize_spectra_df(syn_list_df)$synonyms))
  expect_true(is.list(
    harmonize_spectra_df(syn_list_df, collapse_synonyms = FALSE)$synonyms
  ))
  harm_syn_list <- harmonize_spectra_df(syn_list_df, collapse_synonyms = TRUE)
  expect_identical(harm_syn_list$synonyms, c("SynA", NA_character_))

  syn_offset_df <- raw_df
  syn_offset_df$synonyms <- list(a = " First ", b = c(" Second ", " Third "))
  expect_identical(
    harmonize_spectra_df(syn_offset_df, collapse_synonyms = TRUE)$synonyms,
    c("First", "Second; Third")
  )
  expect_identical(
    harmonize_spectra_df(
      syn_offset_df[1L, , drop = FALSE],
      collapse_synonyms = TRUE
    )$synonyms,
    "First"
  )

  syn_empty_df <- raw_df
  syn_empty_df$synonyms <- list(character(0), c("  ", "N/A"))
  expect_identical(
    harmonize_spectra_df(syn_empty_df, collapse_synonyms = TRUE)$synonyms,
    c(NA_character_, NA_character_)
  )

  syn_zero_df <- raw_df
  syn_zero_df$synonyms <- list(NULL, character(0))
  expect_identical(
    harmonize_spectra_df(syn_zero_df, collapse_synonyms = TRUE)$synonyms,
    c(NA_character_, NA_character_)
  )

  syn_one_df <- raw_df
  syn_one_df$synonyms <- list(" Solo ", NULL)
  expect_identical(
    harmonize_spectra_df(syn_one_df, collapse_synonyms = TRUE)$synonyms,
    c("Solo", NA_character_)
  )

  syn_mixed_df <- raw_df
  syn_mixed_df$synonyms <- list(c(1L, 2L), 3L)
  expect_identical(
    harmonize_spectra_df(syn_mixed_df, collapse_synonyms = TRUE)$synonyms,
    c("1; 2", "3")
  )

  syn_rows0_df <- raw_df[0L, , drop = FALSE]
  syn_rows0_df$synonyms <- list()
  expect_identical(
    harmonize_spectra_df(syn_rows0_df, collapse_synonyms = TRUE)$synonyms,
    character(0)
  )

  syn_chr_df <- raw_df
  syn_chr_df$synonyms <- c(" Caf ", "NA")
  expect_identical(
    harmonize_spectra_df(syn_chr_df, collapse_synonyms = TRUE)$synonyms,
    c("Caf", NA_character_)
  )

  empty_harm <- harmonize_spectra_df(
    raw_df[0L, , drop = FALSE],
    polarity = "pos",
    library = "testlib"
  )
  expect_identical(nrow(empty_harm), 0L)
  expect_identical(empty_harm$polarity, integer(0))

  expect_error(
    harmonize_spectra_df(raw_df, polarity = "neutral"),
    "polarity must be one of"
  )
  expect_error(harmonize_spectra_df(raw_df, library = ""), "library")
  expect_error(harmonize_spectra_df(raw_df, library = NA_character_), "library")
  expect_error(harmonize_spectra_df(raw_df, library = c("a", "b")), "library")
  expect_error(harmonize_spectra_df(raw_df, library = 123), "library")
  expect_error(
    harmonize_spectra_df(raw_df, collapse_synonyms = NA),
    "collapse_synonyms"
  )
  expect_false("library" %in% names(harmonize_spectra_df(raw_df)))

  no_ik <- raw_df[, setdiff(names(raw_df), "inchikey"), drop = FALSE]
  expect_false("inchikey" %in% names(harmonize_spectra_df(no_ik)))

  no_conn <- raw_df[,
    setdiff(names(raw_df), "inchikey_connectivity_layer"),
    drop = FALSE
  ]
  expect_false(
    "inchikey_connectivity_layer" %in% names(harmonize_spectra_df(no_conn))
  )

  keep_conn <- raw_df
  keep_conn$inchikey <- c("ryyvlzvuvijvgh-uhfffaoysa-n", "invalid-ik")
  keep_conn$inchikey_connectivity_layer <- c("EXISTINGCONN12", NA_character_)
  harm_conn <- harmonize_spectra_df(keep_conn)
  expect_identical(
    harm_conn$inchikey_connectivity_layer,
    c("EXISTINGCONN12", NA_character_)
  )

  num_conn <- raw_df
  num_conn$inchikey_connectivity_layer <- c(1, 2)
  expect_identical(
    harmonize_spectra_df(num_conn)$inchikey_connectivity_layer,
    c(1, 2)
  )

  num_ik <- raw_df
  num_ik$inchikey <- c(1, 2)
  expect_identical(harmonize_spectra_df(num_ik)$inchikey, c(1, 2))

  syn_num_df <- raw_df
  syn_num_df$synonyms <- c(10L, 20L)
  expect_identical(
    harmonize_spectra_df(syn_num_df, collapse_synonyms = TRUE)$synonyms,
    c(10L, 20L)
  )
})

test_that("harmonize_spectra_df validates charge and NULL-polarity inputs", {
  raw_df <- make_valid_spectra_df()
  pol_null_ok <- raw_df
  pol_null_ok$polarity <- c(1L, 1L)
  pol_null_ok$precursorCharge <- c(1L, 2L)
  expect_identical(
    harmonize_spectra_df(pol_null_ok, polarity = NULL)$precursorCharge,
    c(1L, 2L)
  )

  pol_null_bad <- pol_null_ok
  pol_null_bad$precursorCharge <- c(-1L, 2L)
  expect_error(
    harmonize_spectra_df(pol_null_bad, polarity = NULL),
    "Inconsistent 'precursorCharge'"
  )

  pol_null_chr_chg <- pol_null_ok
  pol_null_chr_chg$precursorCharge <- c("-1", "-2")
  expect_error(
    harmonize_spectra_df(pol_null_chr_chg, polarity = NULL),
    "Column 'precursorCharge' must be numeric"
  )

  # All-NA non-logical precursorCharge is rejected on both paths
  all_na_chr_chg <- raw_df
  all_na_chr_chg$precursorCharge <- c(NA_character_, NA_character_)
  expect_error(
    harmonize_spectra_df(all_na_chr_chg, polarity = "pos"),
    "Column 'precursorCharge' must be numeric"
  )
  expect_error(
    harmonize_spectra_df(all_na_chr_chg, polarity = NULL),
    "Column 'precursorCharge' must be numeric"
  )

  zero_chg <- raw_df
  zero_chg$precursorCharge <- c(0L, 1L)
  expect_error(
    harmonize_spectra_df(zero_chg, polarity = "pos"),
    "finite non-zero 32-bit integers"
  )
  zero_chg_neg <- raw_df
  zero_chg_neg$precursorCharge <- c(0L, -1L)
  expect_error(
    harmonize_spectra_df(zero_chg_neg, polarity = "neg"),
    "finite non-zero 32-bit integers"
  )
  expect_error(
    harmonize_spectra_df(
      transform(zero_chg, polarity = c(1L, 1L)),
      polarity = NULL
    ),
    "finite non-zero 32-bit integers"
  )
  expect_error(
    harmonize_spectra_df(
      transform(zero_chg_neg, polarity = c(0L, 0L)),
      polarity = NULL
    ),
    "finite non-zero 32-bit integers"
  )

  # Non-NULL library overwrites dirty/non-character library column directly
  dirty_lib <- raw_df
  dirty_lib$library <- c(1L, 2L)
  expect_identical(
    harmonize_spectra_df(dirty_lib, library = " override ")$library,
    c("override", "override")
  )
  chr_dirty_lib <- raw_df
  chr_dirty_lib$library <- c(" old ", "NA")
  expect_identical(
    harmonize_spectra_df(chr_dirty_lib)$library,
    c("old", NA_character_)
  )
})

test_that("harmonize_spectra_df flattens mixed synonyms and checks bad chg", {
  raw_df <- make_valid_spectra_df()
  # Mixed factor + character and nested lists in normalize_synonyms_list()
  syn_mixed_df <- raw_df
  syn_mixed_df$synonyms <- list(
    factor(c("Caffeine", "Guaranine")),
    "Theophylline"
  )
  expect_identical(
    harmonize_spectra_df(syn_mixed_df, collapse_synonyms = TRUE)$synonyms,
    c("Caffeine; Guaranine", "Theophylline")
  )

  syn_nested_df <- raw_df
  syn_nested_df$synonyms <- list(list(NULL), "Theophylline")
  expect_identical(
    harmonize_spectra_df(syn_nested_df, collapse_synonyms = TRUE)$synonyms,
    c(NA_character_, "Theophylline")
  )

  syn_nested_multi <- raw_df
  syn_nested_multi$synonyms <- list(list(c("A", "B")), "C")
  expect_identical(
    harmonize_spectra_df(syn_nested_multi, collapse_synonyms = TRUE)$synonyms,
    c("A; B", "C")
  )

  syn_nested_all_null <- raw_df
  syn_nested_all_null$synonyms <- list(list(NULL), NULL)
  expect_identical(
    harmonize_spectra_df(
      syn_nested_all_null,
      collapse_synonyms = TRUE
    )$synonyms,
    c(NA_character_, NA_character_)
  )

  # Clean whitespace & missing-value normalization + InChIKey backfill paths
  clean_df <- raw_df
  clean_df$adduct <- c("[M+H]+", "[M+H]+")
  clean_df$inchikey_connectivity_layer <- c("RYYVLZVUVIJVGH", "ZFXYFBGIUFBOJW")
  expect_identical(
    harmonize_spectra_df(clean_df)$inchikey_connectivity_layer,
    c("RYYVLZVUVIJVGH", "ZFXYFBGIUFBOJW")
  )
  bad_ik_na_conn <- raw_df
  bad_ik_na_conn$inchikey <- c("NOT_AN_INCHIKEY", NA_character_)
  bad_ik_na_conn$inchikey_connectivity_layer <- c(NA_character_, NA_character_)
  expect_identical(
    harmonize_spectra_df(bad_ik_na_conn)$inchikey_connectivity_layer,
    c(NA_character_, NA_character_)
  )

  # NaN, fractional, and integer-overflow precursorCharge values fail fast
  for (bad_pos in list(NaN, 0.5, 1.5, 1e12)) {
    bad_chg_df <- raw_df
    bad_chg_df$precursorCharge <- c(bad_pos, 1)
    expect_error(
      harmonize_spectra_df(bad_chg_df, polarity = "pos"),
      "finite non-zero 32-bit integers"
    )
  }
  for (bad_neg in list(NaN, -0.5, -1.5, -1e12)) {
    bad_chg_df <- raw_df
    bad_chg_df$precursorCharge <- c(bad_neg, -1)
    expect_error(
      harmonize_spectra_df(bad_chg_df, polarity = "neg"),
      "finite non-zero 32-bit integers"
    )
  }

  # Valid and wrong-sign double-storage precursorCharge vectors
  dbl_pos_df <- raw_df
  dbl_pos_df$precursorCharge <- c(1, NA_real_)
  expect_identical(
    harmonize_spectra_df(dbl_pos_df, polarity = "pos")$precursorCharge,
    c(1L, 1L)
  )
  dbl_neg_df <- raw_df
  dbl_neg_df$precursorCharge <- c(-2, NA_real_)
  dbl_neg_df$polarity <- c(0L, 0L)
  expect_identical(
    harmonize_spectra_df(dbl_neg_df, polarity = "neg")$precursorCharge,
    c(-2L, -1L)
  )
  dbl_bad_pos <- raw_df
  dbl_bad_pos$precursorCharge <- c(-1, 1)
  expect_error(
    harmonize_spectra_df(dbl_bad_pos, polarity = "pos"),
    "Inconsistent 'precursorCharge' for positive polarity"
  )
  dbl_bad_neg <- raw_df
  dbl_bad_neg$precursorCharge <- c(1, -1)
  expect_error(
    harmonize_spectra_df(dbl_bad_neg, polarity = "neg"),
    "Inconsistent 'precursorCharge' for negative polarity"
  )
})

test_that("validation guards reject malformed chunks, dims, dupes, and types", {
  val_peaks <- getFromNamespace("validate_numeric_peaks", "SpectRalLibRaRies")
  val_exp <- getFromNamespace(
    "validate_expected_polarity",
    "SpectRalLibRaRies"
  )

  for (bad_cs in list(0L, -1L, 1.5, NA_real_, Inf, "2", c(1L, 2L))) {
    expect_error(
      val_peaks(list(c(1, 2)), "mz", chunk_size = bad_cs),
      "chunk_size"
    )
  }

  df <- make_valid_spectra_df()
  mat_df <- df
  mat_df$mz[[1L]] <- matrix(c(1, 2, 3, 4), nrow = 2L)
  expect_error(validate_spectra_df(mat_df), "numeric vectors")

  dup_df <- cbind(df, precursor_mz = df$precursor_mz)
  expect_error(validate_spectra_df(dup_df), "duplicate column names")

  named_df <- df
  names(named_df$mz) <- c("x", "y")
  names(named_df$intensity) <- c("a", "b")
  expect_identical(validate_spectra_df(named_df), named_df)

  bad_pol_fac <- df
  bad_pol_fac$polarity <- factor(c(NA_character_, NA_character_))
  expect_error(
    validate_spectra_df(bad_pol_fac, check_metadata = TRUE),
    "numeric, integer, or character"
  )

  for (bad_chg in list(0.5, 1.5, 1e12, -1e12, NaN, Inf)) {
    bad_chg_df <- df
    bad_chg_df$precursorCharge <- c(bad_chg, 1)
    expect_error(
      validate_spectra_df(bad_chg_df, check_metadata = TRUE),
      "finite non-zero 32-bit integers"
    )
  }

  bad_camel_df <- df
  bad_camel_df$precursorMz <- c(-1, 181.0720)
  expect_error(
    validate_spectra_df(bad_camel_df, check_metadata = TRUE),
    "precursorMz"
  )

  ok_camel_df <- df
  ok_camel_df$precursorMz <- df$precursor_mz
  expect_identical(
    validate_spectra_df(ok_camel_df, check_metadata = TRUE),
    ok_camel_df
  )

  disagree_camel_df <- df
  disagree_camel_df$precursorMz <- df$precursor_mz + c(0.01, 0)
  expect_error(
    validate_spectra_df(disagree_camel_df, check_metadata = TRUE),
    "disagree"
  )

  # validate_expected_polarity checks
  expect_identical(val_exp(df, "pos"), df)
  expect_error(val_exp(df, "neg"), "Inconsistent 'polarity'")
  expect_error(val_exp(df, "invalid"), "polarity must be one of")

  df_chr_pol <- df
  df_chr_pol$polarity <- c("neg", "negative")
  df_chr_pol$precursorCharge <- c(-1L, -1L)
  expect_identical(val_exp(df_chr_pol, "neg"), df_chr_pol)
  expect_error(val_exp(df_chr_pol, "pos"), "Inconsistent 'polarity'")

  df_na_pol <- df
  df_na_pol$polarity <- c(NA, NA)
  expect_identical(val_exp(df_na_pol, "pos"), df_na_pol)

  df_unk_pol <- df
  df_unk_pol$polarity <- c(-1L, NA_integer_)
  df_unk_pol$precursorCharge <- c(-1L, -1L)
  expect_identical(val_exp(df_unk_pol, "neg"), df_unk_pol)

  df_opp_chg <- df[, setdiff(names(df), "polarity"), drop = FALSE]
  expect_error(val_exp(df_opp_chg, "neg"), "Inconsistent 'precursorCharge'")
  df_opp_chg_pos <- df_opp_chg
  df_opp_chg_pos$precursorCharge <- c(-1L, 1L)
  expect_error(val_exp(df_opp_chg_pos, "pos"), "Inconsistent 'precursorCharge'")
})

test_that("spectra_to_df converts S4 List columns to plain base lists", {
  df <- make_valid_spectra_df()
  sp <- df_to_spectra(df)
  sp$tags <- Spectra::mz(sp)
  restored <- spectra_to_df(sp)
  expect_identical(class(restored), "data.frame")
  expect_true(is.list(restored$tags))
  expect_false(inherits(restored$tags, "List"))
  expect_identical(restored$tags, df$mz)
  expect_no_warning(utils::capture.output(restored))
})

test_that("harmonize_spectra_df handles pmz, inchikey, synonyms, polarity", {
  df <- make_valid_spectra_df()
  df$precursorMz <- df$precursor_mz
  df$molecular_formula <- c(" C8H10N4O2 ", "null")
  df$inchikey_no_stereo <- c("ryyvlzvuvijvgh-uhfffaoysa-n", "NA")
  harm <- harmonize_spectra_df(df)
  expect_identical(harm$molecular_formula, c("C8H10N4O2", NA_character_))
  expect_identical(
    harm$inchikey_no_stereo,
    c("RYYVLZVUVIJVGH-UHFFFAOYSA-N", "ZFXYFBGIUFBOJW-N")
  )

  # sync_precursor_mz edge cases
  nan_pmz <- df
  nan_pmz$precursorMz[1L] <- NaN
  expect_error(harmonize_spectra_df(nan_pmz), "finite")

  diff_pmz <- df
  diff_pmz$precursorMz[1L] <- df$precursor_mz[1L] + 0.01
  expect_error(harmonize_spectra_df(diff_pmz), "disagree")

  inf_pmz <- df
  inf_pmz$precursor_mz[1L] <- Inf
  inf_pmz$precursorMz[1L] <- Inf
  expect_error(harmonize_spectra_df(inf_pmz), "finite")

  # Single-sided Inf / NaN rejected
  only_snake_inf <- df[, setdiff(names(df), "precursorMz"), drop = FALSE]
  only_snake_inf$precursor_mz[1L] <- Inf
  expect_error(harmonize_spectra_df(only_snake_inf), "finite")

  only_camel_nan <- df[, setdiff(names(df), "precursor_mz"), drop = FALSE]
  only_camel_nan$precursorMz <- c(NaN, 181.0720)
  expect_error(harmonize_spectra_df(only_camel_nan), "finite")

  # Within-tolerance values canonicalized to identical doubles
  tol_pmz <- df
  tol_pmz$precursorMz <- df$precursor_mz + c(5e-7, -5e-7)
  harm_tol <- harmonize_spectra_df(tol_pmz)
  expect_identical(harm_tol$precursor_mz, harm_tol$precursorMz)

  # Independent inchikey_connectivity_layer when inchikey is absent
  no_ik_conn <- df[, setdiff(names(df), "inchikey"), drop = FALSE]
  no_ik_conn$inchikey_connectivity_layer <- c("ryyvlzvuvijvgh", NA_character_)
  expect_identical(
    harmonize_spectra_df(no_ik_conn)$inchikey_connectivity_layer,
    c("RYYVLZVUVIJVGH", NA_character_)
  )

  # Synonyms: factor, S4 List, nested S4 List, and POSIXlt
  syn_fac <- df
  syn_fac$synonyms <- factor(c(" Caf ", "NA"))
  expect_identical(
    harmonize_spectra_df(syn_fac, collapse_synonyms = TRUE)$synonyms,
    c("Caf", NA_character_)
  )

  s4_list <- Spectra::mz(df_to_spectra(df))
  syn_s4 <- df
  syn_s4$synonyms <- s4_list
  expect_identical(
    harmonize_spectra_df(syn_s4, collapse_synonyms = TRUE)$synonyms,
    c("110.071; 138.066; 195.088", "124.051; 181.072")
  )

  syn_nested_s4 <- df
  syn_nested_s4$synonyms <- list(s4_list[1L], "Z")
  expect_identical(
    harmonize_spectra_df(syn_nested_s4, collapse_synonyms = TRUE)$synonyms,
    c("110.071; 138.066; 195.088", "Z")
  )

  syn_posix <- df
  syn_posix$synonyms <- list(as.POSIXlt("2025-01-02", tz = "UTC"), "Ok")
  expect_identical(
    harmonize_spectra_df(syn_posix, collapse_synonyms = TRUE)$synonyms,
    c("2025-01-02", "Ok")
  )

  # Reject opposite-polarity column before overwriting polarity
  opp_pol <- df
  opp_pol$polarity <- c(0L, 0L)
  opp_pol$precursorCharge <- c(1L, 1L)
  expect_error(
    harmonize_spectra_df(opp_pol, polarity = "pos"),
    "Inconsistent 'polarity'"
  )
})

test_that("harmonize_spectra_df normalizes NULL-polarity metadata", {
  base_row <- make_valid_spectra_df()[1L, , drop = FALSE]
  make_n <- function(n) {
    out <- base_row[rep.int(1L, n), , drop = FALSE]
    rownames(out) <- NULL
    out
  }

  # Character polarity + integer-valued double precursorCharge -> Spectra
  df_chr <- make_n(6L)
  df_chr$polarity <- c(
    " pos ",
    "positive",
    "NEG",
    "negative",
    "NA",
    NA_character_
  )
  df_chr$precursorCharge <- c(1, 2, -1, -2, 1, NA_real_)
  harm_chr <- harmonize_spectra_df(df_chr, polarity = NULL)
  expect_identical(
    harm_chr$polarity,
    c(1L, 1L, 0L, 0L, NA_integer_, NA_integer_)
  )
  expect_identical(
    harm_chr$precursorCharge,
    c(1L, 2L, -1L, -2L, 1L, NA_integer_)
  )
  sp_chr <- df_to_spectra(harm_chr)
  expect_s4_class(sp_chr, "Spectra")
  expect_identical(Spectra::polarity(sp_chr), harm_chr$polarity)
  expect_identical(Spectra::precursorCharge(sp_chr), harm_chr$precursorCharge)

  # Logical-NA polarity -> integer NA
  df_lgl <- make_n(2L)
  df_lgl$polarity <- c(NA, NA)
  df_lgl$precursorCharge <- c(1, -1)
  harm_lgl <- harmonize_spectra_df(df_lgl, polarity = NULL)
  expect_identical(harm_lgl$polarity, c(NA_integer_, NA_integer_))
  expect_identical(harm_lgl$precursorCharge, c(1L, -1L))
  expect_s4_class(df_to_spectra(harm_lgl), "Spectra")

  # Integer-valued double polarity in {-1, 0, 1} + NA -> integer
  df_dbl <- make_n(4L)
  df_dbl$polarity <- c(1, 0, -1, NA_real_)
  df_dbl$precursorCharge <- c(1, -1, 2, NA_real_)
  harm_dbl <- harmonize_spectra_df(df_dbl, polarity = NULL)
  expect_identical(harm_dbl$polarity, c(1L, 0L, -1L, NA_integer_))
  expect_identical(harm_dbl$precursorCharge, c(1L, -1L, 2L, NA_integer_))
  expect_s4_class(df_to_spectra(harm_dbl), "Spectra")

  # Zero-row data.frame preserves integer storage
  df_zero <- df_chr[0L, , drop = FALSE]
  harm_zero <- harmonize_spectra_df(df_zero, polarity = NULL)
  expect_identical(harm_zero$polarity, integer(0))
  expect_identical(harm_zero$precursorCharge, integer(0))
  expect_s4_class(df_to_spectra(harm_zero), "Spectra")

  # Invalid polarity rejected even without precursorCharge
  df_only_pol <- df_dbl[
    1L,
    setdiff(names(df_dbl), "precursorCharge"),
    drop = FALSE
  ]
  for (bad_pol in list("weird", 2, 0.5, TRUE)) {
    tmp_bad <- df_only_pol
    tmp_bad$polarity <- bad_pol
    expect_error(harmonize_spectra_df(tmp_bad, polarity = NULL), "polarity")
  }

  # Inconsistent character polarity and double charge rejected
  df_mismatch <- make_n(2L)
  df_mismatch$polarity <- c("pos", "neg")
  df_mismatch$precursorCharge <- c(1, 2)
  expect_error(
    harmonize_spectra_df(df_mismatch, polarity = NULL),
    "Inconsistent 'precursorCharge'"
  )

  # Whitespace/literal "NA" polarity strings work consistently for non-NULL
  # polarity as well as NULL polarity
  df_ws_pol <- make_n(2L)
  df_ws_pol$polarity <- c(" pos ", "NA")
  df_ws_pol$precursorCharge <- c(NA, NA)
  harm_ws_pos <- harmonize_spectra_df(df_ws_pol, polarity = "pos")
  expect_identical(harm_ws_pos$polarity, c(1L, 1L))
  expect_identical(harm_ws_pos$precursorCharge, c(1L, 1L))

  # All-NA logical precursorCharge is accepted when polarity = NULL
  harm_ws_null <- harmonize_spectra_df(df_ws_pol, polarity = NULL)
  expect_identical(harm_ws_null$polarity, c(1L, NA_integer_))
  expect_identical(harm_ws_null$precursorCharge, c(NA_integer_, NA_integer_))
})

test_that("harmonize_spectra_df unwraps AsIs synonyms and NA connectivity", {
  df_asis <- data.frame(
    precursor_mz = c(195.0877, 181.0720),
    synonyms = I(list(
      c(" 1,3,7-Trimethylxanthine ", "Guaranine", "NA"),
      "1,3-DMX"
    )),
    mz = I(list(c(110.071, 138.066), c(124.051, 181.072))),
    intensity = I(list(c(40, 100), c(100, 60)))
  )
  harm_asis <- harmonize_spectra_df(df_asis, collapse_synonyms = TRUE)
  expect_identical(
    harm_asis$synonyms,
    c("1,3,7-Trimethylxanthine; Guaranine", "1,3-DMX")
  )
  expect_false(inherits(harm_asis$synonyms, "AsIs"))

  df_nested <- data.frame(precursor_mz = c(195.0877, 181.0720))
  df_nested$synonyms <- list(I(list(c("SynA", "SynB"))), "SynC")
  df_nested$mz <- list(c(110.071, 138.066), c(124.051, 181.072))
  df_nested$intensity <- list(c(40, 100), c(100, 60))
  expect_identical(
    harmonize_spectra_df(df_nested, collapse_synonyms = TRUE)$synonyms,
    c("SynA; SynB", "SynC")
  )

  df_asis_chr <- df_nested
  df_asis_chr$synonyms <- I(c(" Caf ", "NA"))
  harm_asis_chr <- harmonize_spectra_df(df_asis_chr, collapse_synonyms = TRUE)
  expect_identical(harm_asis_chr$synonyms, c("Caf", NA_character_))
  expect_false(inherits(harm_asis_chr$synonyms, "AsIs"))

  df_asis_posix <- df_nested
  df_asis_posix$synonyms <- list(
    I(as.POSIXlt("2025-01-02", tz = "UTC")),
    "Ok"
  )
  expect_identical(
    harmonize_spectra_df(df_asis_posix, collapse_synonyms = TRUE)$synonyms,
    c("2025-01-02", "Ok")
  )

  df_conn_na <- data.frame(
    precursor_mz = 195.0877,
    adduct = "[M+H]+",
    inchikey = "ryyvlzvuvijvgh-uhfffaoysa-n",
    inchikey_connectivity_layer = NA,
    collision_energy = "20 V",
    polarity = 1L,
    stringsAsFactors = FALSE
  )
  df_conn_na$mz <- list(c(110.071, 138.066))
  df_conn_na$intensity <- list(c(40, 100))
  harm_conn_na <- harmonize_spectra_df(df_conn_na, polarity = "pos")
  expect_identical(harm_conn_na$inchikey_connectivity_layer, "RYYVLZVUVIJVGH")

  df_conn_lgl <- df_conn_na
  df_conn_lgl$inchikey_connectivity_layer <- TRUE
  expect_identical(
    harmonize_spectra_df(
      df_conn_lgl,
      polarity = "pos"
    )$inchikey_connectivity_layer,
    TRUE
  )

  df_ik_nl <- df_conn_na
  df_ik_nl$inchikey <- "RYYVLZVUVIJVGH-UHFFFAOYSA-N\n"
  df_ik_nl$inchikey_connectivity_layer <- NA_character_
  expect_error(
    validate_spectra_df(df_ik_nl, check_metadata = TRUE),
    "inchikey"
  )
  ik_nl_direct <- getFromNamespace(
    "normalize_inchikey_columns",
    "SpectRalLibRaRies"
  )(as.list(df_ik_nl))
  expect_identical(ik_nl_direct$inchikey_connectivity_layer, NA_character_)
})

test_that("validate_spectra_df rejects nested data.frames and bad lengths", {
  df_nested_pk <- data.frame(compound_id = c("C1", "C2", "C3"))
  df_nested_pk$mz <- data.frame(p1 = c(100, 200, 300), p2 = c(150, 250, 350))
  df_nested_pk$intensity <- data.frame(p1 = c(10, 20, 30), p2 = c(30, 40, 50))
  expect_error(validate_spectra_df(df_nested_pk), "list column")
  expect_error(df_to_spectra(df_nested_pk), "list column")

  df_bad_len <- as.list(make_valid_spectra_df())
  df_bad_len$mz <- list(c(110.071, 138.066))
  df_bad_len$intensity <- list(c(40, 100))
  attr(df_bad_len, "row.names") <- .set_row_names(2L)
  class(df_bad_len) <- "data.frame"
  expect_error(validate_spectra_df(df_bad_len), "nrow\\(df\\)")
})

test_that("harmonize_spectra_df coerces all-NA logical char_cols", {
  df_na <- data.frame(
    precursor_mz = 195.0877,
    precursorMz = 195.0877,
    adduct = NA,
    inchikey = NA,
    collision_energy = NA,
    name = NA,
    smiles = NA,
    synonyms = NA,
    polarity = NA,
    stringsAsFactors = FALSE
  )
  df_na$mz <- list(c(110.071, 138.066))
  df_na$intensity <- list(c(40, 100))

  expect_error(validate_spectra_df(df_na, check_metadata = TRUE), "inchikey")

  harm <- harmonize_spectra_df(
    df_na,
    polarity = "pos",
    library = "lib",
    collapse_synonyms = TRUE
  )
  for (col in c(
    "adduct",
    "inchikey",
    "collision_energy",
    "name",
    "smiles",
    "synonyms"
  )) {
    expect_identical(harm[[col]], NA_character_, info = col)
  }
  expect_identical(harm$polarity, 1L)
  expect_silent(validate_spectra_df(harm, check_metadata = TRUE))
})

test_that("peak validation covers empty-chunk, 1D array, and chunk boundary", {
  val_peaks <- getFromNamespace("validate_numeric_peaks", "SpectRalLibRaRies")

  # 1-row empty-spectrum branch: length(vals) == 0L
  one_empty <- list(numeric(0))
  expect_identical(val_peaks(one_empty, "mz"), one_empty)

  # 1D array rejected as non-plain vector
  arr_1d <- list(array(100, dim = 1L))
  expect_error(val_peaks(arr_1d, "mz"), "numeric vectors")

  # Chunk-boundary peak validation (chunk_size = 4L, n = 9L)
  col9 <- list(
    c(10, 20),
    numeric(0),
    30,
    c(40, 50, 60),
    numeric(0),
    numeric(0),
    numeric(0),
    numeric(0),
    c(70, 80)
  )
  expect_identical(val_peaks(col9, "mz", chunk_size = 4L), col9)
  col9_bad <- col9
  col9_bad[[9L]] <- c(70, -0.01)
  expect_error(
    val_peaks(col9_bad, "mz", chunk_size = 4L),
    "finite and non-negative"
  )
})

test_that("Spectra <-> data.frame round-trip is idempotent for k = 0, 1, 5", {
  for (use_int in c(FALSE, TRUE)) {
    df <- data.frame(
      id = c("k0", "k1", "k5"),
      stringsAsFactors = FALSE
    )
    if (use_int) {
      df$mz <- list(integer(0), 150L, c(100L, 110L, 120L, 130L, 140L))
      df$intensity <- list(integer(0), 30L, c(10L, 20L, 30L, 40L, 50L))
    } else {
      df$mz <- list(numeric(0), 150, c(100, 110, 120, 130, 140))
      df$intensity <- list(numeric(0), 30, c(10, 20, 30, 40, 50))
    }
    sp1 <- df_to_spectra(df)
    d1 <- spectra_to_df(sp1)
    sp2 <- df_to_spectra(d1)
    d2 <- spectra_to_df(sp2)
    meta_cols <- setdiff(names(d1), c("mz", "intensity"))
    expect_identical(
      d2[, meta_cols, drop = FALSE],
      d1[, meta_cols, drop = FALSE]
    )
    expect_identical(lapply(d2$mz, unname), lapply(d1$mz, unname))
    expect_identical(
      lapply(d2$intensity, unname),
      lapply(d1$intensity, unname)
    )
    for (i in seq_len(nrow(df))) {
      expect_identical(unname(d1$mz[[i]]), as.double(df$mz[[i]]))
      expect_identical(unname(d1$intensity[[i]]), as.double(df$intensity[[i]]))
    }
    expect_identical(d1$mz, as.list(Spectra::mz(sp1)))
    expect_identical(d1$intensity, as.list(Spectra::intensity(sp1)))
    expect_identical(d2$mz, as.list(Spectra::mz(sp2)))
    expect_identical(d2$intensity, as.list(Spectra::intensity(sp2)))
  }
})

test_that("precursor_mz tolerance boundaries and disjoint NA pairs work", {
  df <- make_valid_spectra_df()

  # Disjoint precursor_mz / precursorMz: any(both_present) == FALSE
  df_disjoint <- df
  df_disjoint$precursor_mz <- c(195.0877, NA_real_)
  df_disjoint$precursorMz <- c(NA_real_, 181.0720)
  expect_identical(
    validate_spectra_df(df_disjoint, check_metadata = TRUE),
    df_disjoint
  )
  harm_disjoint <- harmonize_spectra_df(df_disjoint)
  expect_equal(harm_disjoint$precursor_mz, c(195.0877, 181.0720))
  expect_identical(harm_disjoint$precursor_mz, harm_disjoint$precursorMz)

  # 0.999e-6 Da passes and canonicalizes asymmetrically to precursor_mz
  df_in <- df
  df_in$precursorMz <- df$precursor_mz + c(0.999e-6, -0.999e-6)
  expect_identical(validate_spectra_df(df_in, check_metadata = TRUE), df_in)
  harm_in <- harmonize_spectra_df(df_in)
  expect_identical(harm_in$precursor_mz, df$precursor_mz)
  expect_identical(harm_in$precursorMz, df$precursor_mz)

  # 1.001e-6 Da rejected by both validate and harmonize
  df_out <- df
  df_out$precursorMz <- df$precursor_mz + c(1.001e-6, 0)
  expect_error(
    validate_spectra_df(df_out, check_metadata = TRUE),
    "disagree"
  )
  expect_error(harmonize_spectra_df(df_out), "disagree")

  # All-NA precursorMz fast-path and integer precursor_mz canonicalization
  df_all_na_camel <- df
  df_all_na_camel$precursorMz <- c(NA_real_, NA_real_)
  harm_na_camel <- harmonize_spectra_df(df_all_na_camel)
  expect_identical(harm_na_camel$precursor_mz, df$precursor_mz)
  expect_identical(harm_na_camel$precursorMz, df$precursor_mz)

  df_int_pmz <- df
  df_int_pmz$precursor_mz <- c(195L, 181L)
  df_int_pmz$precursorMz <- c(195L, 181L)
  harm_int_pmz <- harmonize_spectra_df(df_int_pmz)
  expect_true(is.double(harm_int_pmz$precursor_mz))
  expect_identical(harm_int_pmz$precursor_mz, harm_int_pmz$precursorMz)

  df_int_snake_only <- df[, setdiff(names(df), "precursorMz"), drop = FALSE]
  df_int_snake_only$precursor_mz <- c(195L, 181L)
  harm_iso <- harmonize_spectra_df(df_int_snake_only)
  expect_true(is.double(harm_iso$precursor_mz))
  expect_identical(harm_iso$precursor_mz, harm_iso$precursorMz)

  df_int_camel_only <- df[, setdiff(names(df), "precursor_mz"), drop = FALSE]
  df_int_camel_only$precursorMz <- c(195L, 181L)
  harm_ico <- harmonize_spectra_df(df_int_camel_only)
  expect_true(is.double(harm_ico$precursor_mz))
  expect_identical(harm_ico$precursor_mz, harm_ico$precursorMz)

  df_int_diff <- df
  df_int_diff$precursor_mz <- c(195L, 181L)
  df_int_diff$precursorMz <- c(195, 181)
  harm_id <- harmonize_spectra_df(df_int_diff)
  expect_true(is.double(harm_id$precursor_mz))
  expect_identical(harm_id$precursor_mz, harm_id$precursorMz)

  df_dbl_int <- df
  df_dbl_int$precursor_mz <- c(195, 181)
  df_dbl_int$precursorMz <- c(195L, 181L)
  harm_di <- harmonize_spectra_df(df_dbl_int)
  expect_true(is.double(harm_di$precursorMz))
  expect_identical(harm_di$precursor_mz, harm_di$precursorMz)
})

test_that("harmonize_spectra_df is idempotent and conserves peaks/columns", {
  raw_df <- make_valid_spectra_df()
  raw_df$adduct <- c(" [M+H]+ ", "NA")
  raw_df$inchikey <- c(
    "ryyvlzvuvijvgh-uhfffaoysa-n",
    "ZFXYFBGIUFBOJW-UHFFFAOYSA-N"
  )
  raw_df$collision_energy <- c(" 20 V ", "  ")
  raw_df$synonyms <- list(c(" B ", "A", "B", "NA"), c("C", "D", "E"))

  h1 <- harmonize_spectra_df(
    raw_df,
    polarity = "pos",
    library = "libA",
    collapse_synonyms = TRUE
  )
  h2 <- harmonize_spectra_df(
    h1,
    polarity = "pos",
    library = "libA",
    collapse_synonyms = TRUE
  )
  expect_identical(h2, h1)
  expect_identical(h1$mz, raw_df$mz)
  expect_identical(h1$intensity, raw_df$intensity)
  expect_true(all(names(raw_df) %in% names(h1)))
  expect_identical(h1$synonyms, c("B; A", "C; D; E"))
})

test_that("normalize_synonyms_list covers arities 0..25, UTF-8, and fallback", {
  norm_syn <- getFromNamespace("normalize_synonyms_list", "SpectRalLibRaRies")
  uniq_mask <- getFromNamespace("row_val_unique_mask", "SpectRalLibRaRies")

  # Arities 0..25 with duplicates, whitespace, and UTF-8 tokens
  arities <- 0L:25L
  syn_in <- lapply(arities, function(k) {
    if (k == 0L) {
      character(0)
    } else {
      toks <- paste0("caf\u00e9_", seq_len(k))
      c(toks, toks[1L], " ", "NA")
    }
  })
  expected <- vapply(
    arities,
    function(k) {
      if (k == 0L) {
        NA_character_
      } else {
        paste(paste0("caf\u00e9_", seq_len(k)), collapse = "; ")
      }
    },
    character(1),
    USE.NAMES = FALSE
  )
  expect_identical(norm_syn(syn_in), expected)

  # Exact-key fallback mask matches exact-double mask
  m_rows <- c(1L, 1L, 1L, 2L, 2L)
  val_id <- c(1L, 2L, 1L, 2L, 2L)
  expect_identical(
    uniq_mask(m_rows, val_id, n_rows = 2L, n_vals = 2L),
    c(TRUE, TRUE, FALSE, TRUE, FALSE)
  )
  expect_identical(
    uniq_mask(m_rows, val_id, n_rows = 2L, n_vals = 2L, max_key = 1),
    c(TRUE, TRUE, FALSE, TRUE, FALSE)
  )

  # Multi-element rows containing only NA / missing tokens
  expect_identical(
    norm_syn(list(c(" ", "NA"), c("null", "N/A"))),
    c(NA_character_, NA_character_)
  )
  # Factor order + nested NULL preservation
  expect_identical(
    norm_syn(list(
      factor(c("Zed", "Alpha", "Zed"), levels = c("Alpha", "Zed")),
      list(NULL, "Beta"),
      "Gamma"
    )),
    c("Zed; Alpha", "Beta", "Gamma")
  )
  # Multi-only list with no length-1 entries (covers direct flat reuse)
  expect_identical(
    norm_syn(list(c("X", "Y"), c("Y", "X", "Y"))),
    c("X; Y", "Y; X")
  )
})

test_that("deduplicated whitespace cleaning and fast-path guards work", {
  clean_chr <- getFromNamespace("clean_character_metadata", "SpectRalLibRaRies")
  parse_pol <- getFromNamespace("parse_polarity_values", "SpectRalLibRaRies")
  val_num <- getFromNamespace("validate_numeric_column", "SpectRalLibRaRies")
  val_pol <- getFromNamespace("validate_polarity_column", "SpectRalLibRaRies")
  val_chg <- getFromNamespace("validate_charge_column", "SpectRalLibRaRies")
  toupper_opt <- getFromNamespace("toupper_if_needed", "SpectRalLibRaRies")
  norm_chg <- getFromNamespace(
    "normalize_precursor_charge",
    "SpectRalLibRaRies"
  )

  # >= 64 whitespace values with high duplication (dedup path)
  ws_dup <- rep(c(" [M+H]+ ", " [M-H]- ", "  "), length.out = 90L)
  expect_identical(
    clean_chr(ws_dup),
    rep(c("[M+H]+", "[M-H]-", NA_character_), length.out = 90L)
  )
  # >= 64 unique whitespace values (direct gsub path)
  ws_uniq <- paste0(" val_", seq_len(70L), " ")
  expect_identical(clean_chr(ws_uniq), paste0("val_", seq_len(70L)))

  # parse_polarity_values integer & double & non-atomic branches
  expect_identical(
    parse_pol(c(-1L, 0L, 1L, 2L, NA_integer_)),
    c(-1L, 0L, 1L, NA_integer_, NA_integer_)
  )
  expect_identical(
    parse_pol(c(-1, 0, 1, 1.5, NA_real_)),
    c(-1L, 0L, 1L, NA_integer_, NA_integer_)
  )
  expect_identical(parse_pol(c(TRUE, FALSE)), c(NA_integer_, NA_integer_))

  # validate_numeric_column empty & Inf fast-path
  expect_identical(
    val_num(numeric(0), "x", function(v) v > 0, "positive", min_bound = 0),
    numeric(0)
  )
  expect_error(
    val_num(c(1, Inf), "x", function(v) v > 0, "positive", min_bound = 0),
    "positive"
  )

  # validate_polarity_column integer branches (with and without NA)
  expect_identical(val_pol(c(-1L, 0L, 1L)), c(-1L, 0L, 1L))
  expect_error(val_pol(c(-2L, 1L)), "in \\{-1, 0, 1\\}")
  expect_identical(val_pol(c(-1L, 0L, NA_integer_)), c(-1L, 0L, NA_integer_))
  expect_error(val_pol(c(0L, 2L, NA_integer_)), "in \\{-1, 0, 1\\}")
  expect_identical(val_pol(integer(0)), integer(0))

  # validate_charge_column integer fast-path and charge-only metadata table
  expect_identical(val_chg(c(1L, 2L, NA_integer_)), c(1L, 2L, NA_integer_))
  expect_error(val_chg(c(0L, 1L)), "32-bit integers")
  chg_only_df <- make_valid_spectra_df()
  chg_only_df$polarity <- NULL
  expect_identical(
    validate_spectra_df(chg_only_df, check_metadata = TRUE),
    chg_only_df
  )
  chg_only_bad <- chg_only_df
  chg_only_bad$precursorCharge <- c(0L, 1L)
  expect_error(
    validate_spectra_df(chg_only_bad, check_metadata = TRUE),
    "32-bit integers"
  )

  # toupper_if_needed skips uppercase ASCII and handles lowercase
  upper_ik <- c("RYYVLZVUVIJVGH-UHFFFAOYSA-N", NA_character_)
  expect_identical(toupper_opt(upper_ik), upper_ik)
  expect_identical(toupper_opt(c("abc-def")), "ABC-DEF")

  # normalize_precursor_charge integer path with NA
  expect_identical(norm_chg(c(NA_integer_, 2L), TRUE, 1L), c(1L, 2L))
  expect_error(norm_chg(c(-1L, 2L), TRUE, 1L), "positive charges")
  expect_identical(norm_chg(c(NA_real_, -2), FALSE, -1L), c(-1L, -2L))
})

test_that("validate_spectra_df rejects unsorted mz, 2D/ragged cols, bad mass", {
  df <- make_valid_spectra_df()
  val_peaks <- getFromNamespace("validate_numeric_peaks", "SpectRalLibRaRies")

  # Unsorted mz rejected; tied (non-decreasing) mz and unsorted intensity ok
  unsorted <- df
  unsorted$mz[[1L]] <- c(138.066, 110.071, 195.088)
  expect_error(validate_spectra_df(unsorted), "non-decreasing order")
  expect_error(df_to_spectra(unsorted), "non-decreasing order")
  expect_error(
    val_peaks(list(c(1, 2)), "mz", must_be_sorted = NA),
    "must_be_sorted"
  )

  tied_ok <- df
  tied_ok$mz[[1L]] <- c(110.071, 110.071, 195.088)
  tied_ok$intensity[[1L]] <- c(100, 40, 80)
  expect_identical(validate_spectra_df(tied_ok), tied_ok)

  # 2D matrix metadata column and ragged metadata column rejected
  mat_meta <- df
  mat_meta$extra_mat <- matrix(1:4, nrow = 2L)
  expect_error(
    validate_spectra_df(mat_meta),
    "1D vector or list of length nrow\\(df\\)"
  )

  ragged_meta <- as.list(df)
  ragged_meta$compound_id <- "ONLY_ONE"
  attr(ragged_meta, "row.names") <- .set_row_names(2L)
  class(ragged_meta) <- "data.frame"
  expect_error(
    validate_spectra_df(ragged_meta),
    "1D vector or list of length nrow\\(df\\)"
  )

  # exact_mass must be strictly positive and finite when present
  em_ok <- df
  em_ok$exact_mass <- c(194.0804, 180.0647)
  expect_identical(validate_spectra_df(em_ok, check_metadata = TRUE), em_ok)
  for (bad_em in list(c(0, 180), c(-1, 180), c(Inf, 180), c(NaN, 180))) {
    em_bad <- df
    em_bad$exact_mass <- bad_em
    expect_error(
      validate_spectra_df(em_bad, check_metadata = TRUE),
      "exact_mass"
    )
  }
  em_chr <- df
  em_chr$exact_mass <- c("194", "180")
  expect_error(
    validate_spectra_df(em_chr, check_metadata = TRUE),
    "Column 'exact_mass' must be numeric"
  )
})

test_that("InChIKey sentinel '-', backfill, and layer checks work", {
  df <- make_valid_spectra_df()
  df$inchikey_connectivity_layer <- c("-", "ZFXYFBGIUFBOJW")
  df$inchikey_no_stereo <- c("-", "ZFXYFBGIUFBOJW-N")
  expect_error(
    validate_spectra_df(df, check_metadata = TRUE),
    "inchikey_connectivity_layer"
  )

  harm <- harmonize_spectra_df(df)
  expect_identical(
    harm$inchikey_connectivity_layer,
    c("RYYVLZVUVIJVGH", "ZFXYFBGIUFBOJW")
  )
  expect_identical(
    harm$inchikey_no_stereo,
    c("RYYVLZVUVIJVGH-N", "ZFXYFBGIUFBOJW-N")
  )
  expect_identical(validate_spectra_df(harm, check_metadata = TRUE), harm)

  # Full 27-char inchikey_no_stereo agreeing on layers 1 and 3 also passes
  df_full_ns <- df
  df_full_ns$inchikey_connectivity_layer <- c(
    "RYYVLZVUVIJVGH",
    "ZFXYFBGIUFBOJW"
  )
  df_full_ns$inchikey_no_stereo <- df$inchikey
  expect_identical(
    validate_spectra_df(df_full_ns, check_metadata = TRUE),
    df_full_ns
  )

  # Sentinel '-' with missing inchikey stays NA_character_
  df_na_ik <- df
  df_na_ik$inchikey <- c(NA_character_, NA_character_)
  df_na_ik$inchikey_connectivity_layer <- c("-", "-")
  df_na_ik$inchikey_no_stereo <- c("-", "-")
  harm_na_ik <- harmonize_spectra_df(df_na_ik)
  expect_identical(
    harm_na_ik$inchikey_connectivity_layer,
    c(NA_character_, NA_character_)
  )
  expect_identical(
    harm_na_ik$inchikey_no_stereo,
    c(NA_character_, NA_character_)
  )

  # Cross-layer format and mismatch rejections
  bad_conn_type <- df_full_ns
  bad_conn_type$inchikey_connectivity_layer <- c(1, 2)
  expect_error(
    validate_spectra_df(bad_conn_type, check_metadata = TRUE),
    "inchikey_connectivity_layer"
  )
  bad_conn_val <- df_full_ns
  bad_conn_val$inchikey_connectivity_layer[1L] <- "WRONGCONNVALUE"
  expect_error(
    validate_spectra_df(bad_conn_val, check_metadata = TRUE),
    "inchikey_connectivity_layer' and 'inchikey' disagree"
  )

  bad_ns_fmt <- df_full_ns
  bad_ns_fmt$inchikey_no_stereo[1L] <- "-"
  expect_error(
    validate_spectra_df(bad_ns_fmt, check_metadata = TRUE),
    "inchikey_no_stereo"
  )
  bad_ns_l1 <- df_full_ns
  bad_ns_l1$inchikey_no_stereo[1L] <- "AAAAAAAAAAAAAA-N"
  expect_error(
    validate_spectra_df(bad_ns_l1, check_metadata = TRUE),
    "inchikey_no_stereo' and 'inchikey' disagree"
  )
  bad_ns_l3 <- df_full_ns
  bad_ns_l3$inchikey_no_stereo[1L] <- "RYYVLZVUVIJVGH-M"
  expect_error(
    validate_spectra_df(bad_ns_l3, check_metadata = TRUE),
    "inchikey_no_stereo' and 'inchikey' disagree"
  )

  # All-NA logical precursor_mz / precursorMz coerced to NA_real_ in harmonize
  df_lgl_pmz <- make_valid_spectra_df()
  df_lgl_pmz$precursor_mz <- c(NA, NA)
  df_lgl_pmz$precursorMz <- c(NA, NA)
  harm_lgl_pmz <- harmonize_spectra_df(df_lgl_pmz)
  expect_identical(harm_lgl_pmz$precursor_mz, c(NA_real_, NA_real_))
  expect_identical(harm_lgl_pmz$precursorMz, c(NA_real_, NA_real_))
})

test_that("adduct charge parsing, check_chemistry, and multicharge fill work", {
  parse_ad <- getFromNamespace("parse_adduct_charge", "SpectRalLibRaRies")
  expect_identical(parse_ad(character(0)), integer(0))
  expect_identical(
    parse_ad(c(NA_character_, NA_character_)),
    c(NA_integer_, NA_integer_)
  )
  expect_identical(
    parse_ad(c(
      "[M+H]+",
      "[M-H]-",
      "[M+2H]2+",
      "[M+2H]+2",
      "[M+2H]++",
      "[M-2H]2-",
      "[M-2H]-2",
      "[M-2H]--",
      "[M+3H]3+",
      "[M-3H]3-",
      " [M+3H]+3 ",
      "[M+H]0+",
      "[M+H]999999999999+",
      "[M+H]+-",
      "M+H+",
      "[M+H]",
      "-",
      NA_character_
    )),
    c(
      1L,
      -1L,
      2L,
      2L,
      2L,
      -2L,
      -2L,
      -2L,
      3L,
      -3L,
      3L,
      NA_integer_,
      NA_integer_,
      NA_integer_,
      NA_integer_,
      NA_integer_,
      NA_integer_,
      NA_integer_
    )
  )

  df <- make_valid_spectra_df()
  expect_error(validate_spectra_df(df, check_chemistry = NA), "check_chemistry")
  expect_identical(
    validate_spectra_df(df, check_metadata = TRUE, check_chemistry = TRUE),
    df
  )

  df_multi_ok <- df
  df_multi_ok$adduct <- c("[M+2H]2+", "[M+2H]++")
  df_multi_ok$precursorCharge <- c(2L, 2L)
  expect_identical(
    validate_spectra_df(
      df_multi_ok,
      check_metadata = TRUE,
      check_chemistry = TRUE
    ),
    df_multi_ok
  )

  df_inv_pol <- df
  df_inv_pol$adduct <- c("[M-H]-", "[M+H]+")
  expect_identical(
    validate_spectra_df(df_inv_pol, check_metadata = TRUE),
    df_inv_pol
  )
  expect_error(
    validate_spectra_df(
      df_inv_pol,
      check_metadata = TRUE,
      check_chemistry = TRUE
    ),
    "adduct' and 'polarity"
  )

  df_bad_mult <- df
  df_bad_mult$adduct <- c("[M+2H]2+", "[M+H]+")
  expect_error(
    validate_spectra_df(
      df_bad_mult,
      check_metadata = TRUE,
      check_chemistry = TRUE
    ),
    "adduct' and 'precursorCharge"
  )

  # check_metadata = FALSE with check_chemistry = TRUE
  no_ad <- df[, setdiff(names(df), "adduct"), drop = FALSE]
  expect_identical(
    validate_spectra_df(no_ad, check_metadata = FALSE, check_chemistry = TRUE),
    no_ad
  )
  min_chem_bad <- df[, c(
    "mz",
    "intensity",
    "adduct",
    "polarity",
    "precursorCharge"
  )]
  min_chem_bad$adduct <- c("[M-2H]-2", "[M+H]+")
  expect_error(
    validate_spectra_df(min_chem_bad, check_chemistry = TRUE),
    "adduct' and 'polarity"
  )
  min_chem_chg <- df[, c(
    "mz",
    "intensity",
    "adduct",
    "polarity",
    "precursorCharge"
  )]
  min_chem_chg$adduct <- c("[M+2H]2+", "[M+H]+")
  expect_error(
    validate_spectra_df(min_chem_chg, check_chemistry = TRUE),
    "adduct' and 'precursorCharge"
  )

  # Multicharge backfill in harmonize_spectra_df()
  mc_scalar_na <- df
  mc_scalar_na$adduct <- c(NA_character_, NA_character_)
  mc_scalar_na$precursorCharge <- c(NA, NA)
  expect_identical(
    harmonize_spectra_df(mc_scalar_na, polarity = "pos")$precursorCharge,
    c(1L, 1L)
  )
  mc_pos <- df[c(1L, 1L, 1L, 2L), , drop = FALSE]
  rownames(mc_pos) <- NULL
  mc_pos$adduct <- c("[M+2H]2+", "[M+3H]+++", "[M-H]-", "[M+2H]2+")
  mc_pos$precursorCharge <- c(NA_integer_, NA_integer_, NA_integer_, 1L)
  harm_mc_pos <- harmonize_spectra_df(mc_pos, polarity = "pos")
  expect_identical(harm_mc_pos$precursorCharge, c(2L, 3L, 1L, 1L))

  mc_neg <- df
  mc_neg$adduct <- c("[M-2H]2-", "[M-3H]-3")
  mc_neg$polarity <- c(0L, 0L)
  mc_neg$precursorCharge <- c(NA, NA)
  harm_mc_neg <- harmonize_spectra_df(mc_neg, polarity = "neg")
  expect_identical(harm_mc_neg$precursorCharge, c(-2L, -3L))

  mc_no_chg <- df[, setdiff(names(df), "precursorCharge"), drop = FALSE]
  mc_no_chg$adduct <- c("[M+2H]2+", "[M+H]+")
  expect_identical(
    harmonize_spectra_df(mc_no_chg, polarity = "pos")$precursorCharge,
    c(2L, 1L)
  )
})

test_that("df_to_spectra handles pmz backfill, coercions, and minimal meta", {
  df <- make_valid_spectra_df()
  sp <- df_to_spectra(df)
  expect_identical(Spectra::precursorMz(sp), df$precursor_mz)

  # joinPeaksGnps shift match uses backfilled precursorMz
  df_gnps <- data.frame(
    precursor_mz = c(100.0, 114.01565),
    stringsAsFactors = FALSE
  )
  df_gnps$mz <- list(c(50.0, 80.0), c(50.0, 94.01565))
  df_gnps$intensity <- list(c(100, 100), c(100, 100))
  sp_gnps <- df_to_spectra(df_gnps)
  expect_identical(Spectra::precursorMz(sp_gnps), c(100.0, 114.01565))
  sim_mat <- Spectra::compareSpectra(
    sp_gnps,
    MAPFUN = Spectra::joinPeaksGnps,
    tolerance = 0.01
  )
  expect_equal(sim_mat[1L, 2L], 4 / 9)
  sp_no_pmz <- df_to_spectra(df_gnps[, c("mz", "intensity"), drop = FALSE])
  sim_no_pmz <- Spectra::compareSpectra(
    sp_no_pmz,
    MAPFUN = Spectra::joinPeaksGnps,
    tolerance = 0.01
  )
  expect_equal(sim_no_pmz[1L, 2L], 0.25)
  expect_gt(sim_mat[1L, 2L], sim_no_pmz[1L, 2L])

  # All-NA logical precursorMz and partial-NA integer precursorMz backfill
  df_lgl_pmz <- df
  df_lgl_pmz$precursorMz <- c(NA, NA)
  expect_identical(
    Spectra::precursorMz(df_to_spectra(df_lgl_pmz)),
    df$precursor_mz
  )

  df_int_pmz <- df
  df_int_pmz$precursor_mz <- c(195L, 181L)
  df_int_pmz$precursorMz <- c(195L, NA_integer_)
  expect_identical(Spectra::precursorMz(df_to_spectra(df_int_pmz)), c(195, 181))

  df_dis <- df
  df_dis$precursorMz <- df$precursor_mz + c(0.5, 0)
  expect_error(df_to_spectra(df_dis, validate = TRUE), "disagree")
  expect_s4_class(df_to_spectra(df_dis, validate = FALSE), "Spectra")

  df_bad_pmz_c <- df
  df_bad_pmz_c$precursorMz <- c("195", "181")
  expect_error(
    df_to_spectra(df_bad_pmz_c, validate = TRUE),
    "Column 'precursorMz' must be numeric"
  )

  # Character / double / logical-NA polarity and precursorCharge coercions
  df_coerce <- df
  df_coerce$polarity <- c("pos", "negative")
  df_coerce$precursorCharge <- c(1, -2)
  sp_coerce <- df_to_spectra(df_coerce)
  expect_identical(Spectra::polarity(sp_coerce), c(1L, 0L))
  expect_identical(Spectra::precursorCharge(sp_coerce), c(1L, -2L))

  df_na_coerce <- df
  df_na_coerce$polarity <- c(NA, NA)
  df_na_coerce$precursorCharge <- c(NA, NA)
  sp_na_coerce <- df_to_spectra(df_na_coerce)
  expect_identical(Spectra::polarity(sp_na_coerce), c(NA_integer_, NA_integer_))
  expect_identical(
    Spectra::precursorCharge(sp_na_coerce),
    c(NA_integer_, NA_integer_)
  )

  # MsBackendMemory missing drop = FALSE guards
  df_m0 <- df[, c("mz", "intensity"), drop = FALSE]
  expect_identical(length(df_to_spectra(df_m0)), 2L)
  expect_identical(length(df_to_spectra(df_m0[0L, , drop = FALSE])), 0L)

  df_m0_ds <- df_m0
  df_m0_ds$dataStorage <- c("<memory>", "<memory>")
  expect_identical(length(df_to_spectra(df_m0_ds)), 2L)

  df_0_1 <- data.frame(compound_id = character(0), stringsAsFactors = FALSE)
  df_0_1$mz <- list()
  df_0_1$intensity <- list()
  expect_identical(length(df_to_spectra(df_0_1)), 0L)

  df_0_do <- data.frame(dataOrigin = character(0), stringsAsFactors = FALSE)
  df_0_do$mz <- list()
  df_0_do$intensity <- list()
  expect_identical(length(df_to_spectra(df_0_do)), 0L)
})

test_that("spectra_to_df converts S4 Rle and preserves extra peaksVariables", {
  df <- make_valid_spectra_df()
  df$pk_note <- list(c("a", "b", "c"), c("d", "e"))
  df$pk_rank <- list(c(1L, 2L, 3L), c(1L, 2L))
  backend <- Spectra::backendInitialize(
    Spectra::MsBackendMemory(),
    data = df,
    peaksVariables = c("mz", "intensity", "pk_note", "pk_rank")
  )
  sp <- Spectra::Spectra(backend)
  sp$group_rle <- S4Vectors::Rle(c("g1", "g1"))

  restored <- spectra_to_df(sp)
  expect_false(isS4(restored$group_rle))
  expect_identical(restored$group_rle, c("g1", "g1"))
  expect_identical(restored$pk_note, df$pk_note)
  expect_identical(restored$pk_rank, df$pk_rank)

  sp_empty <- sp[integer(0)]
  restored_empty <- spectra_to_df(sp_empty)
  expect_identical(nrow(restored_empty), 0L)
  expect_false(isS4(restored_empty$group_rle))
  expect_identical(restored_empty$mz, list())
  expect_identical(restored_empty$intensity, list())
})
