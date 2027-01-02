test_that("library_registry and read_library_paths align cleanly", {
  reg <- library_registry()
  expect_identical(class(reg), "data.frame")
  expect_identical(nrow(reg), 7L)
  expect_identical(anyDuplicated(reg$id), 0L)
  expect_true(all(reg$download_mode %in% c("zenodo", "url")))
  expect_true(all(reg$archive_type %in% c("none", "gzip", "zip")))

  cfg <- read_library_paths()
  expect_true(is.list(cfg$urls))
  expect_true(all(reg$yaml_key %in% names(cfg$urls)))

  spec_fn <- getFromNamespace("get_library_spec", "SpectRalLibRaRies")
  spec <- spec_fn("multims2")
  expect_identical(class(spec), "data.frame")
  expect_identical(nrow(spec), 1L)
})

test_that("read_library_paths validates path and YAML structure", {
  expect_error(read_library_paths("/nonexistent/paths.yaml"), "does not exist")

  bad_yaml <- tempfile(fileext = ".yaml")
  on.exit(unlink(bad_yaml), add = TRUE)
  writeLines("other_key:\n  foo: bar", bad_yaml)
  expect_error(read_library_paths(bad_yaml), "urls")

  scalar_yaml <- tempfile(fileext = ".yaml")
  on.exit(unlink(scalar_yaml), add = TRUE)
  writeLines("just_a_string", scalar_yaml)
  expect_error(read_library_paths(scalar_yaml), "urls")

  empty_urls_yaml <- tempfile(fileext = ".yaml")
  on.exit(unlink(empty_urls_yaml), add = TRUE)
  writeLines("urls: {}", empty_urls_yaml)
  expect_error(read_library_paths(empty_urls_yaml), "urls")

  src_dir <- tempfile("paths_fallback_")
  dir.create(file.path(src_dir, "inst"), recursive = TRUE)
  on.exit(unlink(src_dir, recursive = TRUE), add = TRUE)
  writeLines(
    c("urls:", "  demo:", "    doi: 10.5281/zenodo.999"),
    file.path(src_dir, "inst", "paths.yaml")
  )
  old_wd <- getwd()
  on.exit(setwd(old_wd), add = TRUE)
  setwd(src_dir)
  testthat::local_mocked_bindings(
    system.file = function(...) "",
    .package = "base"
  )
  fallback_cfg <- read_library_paths()
  expect_identical(fallback_cfg$urls$demo$doi, "10.5281/zenodo.999")
})

test_that("decompress_gzip_file handles valid and malformed inputs", {
  decompress_fn <- getFromNamespace("decompress_gzip_file", "SpectRalLibRaRies")

  tmp_dir <- tempfile("gz_test_")
  dir.create(tmp_dir)
  on.exit(unlink(tmp_dir, recursive = TRUE), add = TRUE)

  gz_path <- file.path(tmp_dir, "sample.mgf.gz")
  payload <- c("BEGIN IONS", "PEPMASS=195.0877", "110.071 40", "END IONS")
  con <- gzfile(gz_path, "wt")
  writeLines(payload, con)
  close(con)

  out_path <- expect_no_warning(decompress_fn(gz_path))
  expect_true(file.exists(out_path))
  expect_identical(readLines(out_path), payload)

  expect_no_warning(decompress_fn(gz_path, dest = out_path))
  new_dest <- file.path(tmp_dir, "fresh.mgf")
  expect_identical(
    decompress_fn(gz_path, dest = new_dest, overwrite = FALSE),
    new_dest
  )
  expect_identical(readLines(new_dest), payload)

  expect_error(
    decompress_fn(gz_path, dest = out_path, overwrite = FALSE),
    "already exists"
  )
  expect_error(decompress_fn(gz_path, dest = gz_path), "must differ")
  expect_error(
    decompress_fn(file.path(tmp_dir, "missing.gz")),
    "does not exist"
  )

  empty_gz <- file.path(tmp_dir, "empty.mgf.gz")
  con_empty <- gzfile(empty_gz, "wb")
  close(con_empty)
  expect_error(decompress_fn(empty_gz), "empty")

  plain_file <- file.path(tmp_dir, "not_gzip.mgf.gz")
  writeLines("not gzip content", plain_file)
  expect_error(decompress_fn(plain_file), "not a valid gzip archive")

  nested_dest <- file.path(tmp_dir, "sub", "out.mgf")
  expect_identical(decompress_fn(gz_path, dest = nested_dest), nested_dest)
  expect_true(file.exists(nested_dest))

  fail_dest <- file.path(tmp_dir, "fail.mgf")
  testthat::with_mocked_bindings(
    file.rename = function(from, to) FALSE,
    .package = "base",
    {
      expect_error(
        decompress_fn(gz_path, dest = fail_dest),
        "Failed to move decompressed file"
      )
    }
  )
  expect_false(file.exists(fail_dest))
  expect_identical(list.files(tmp_dir, pattern = "^\\.tmp_gz_"), character(0))

  # Mid-stream read error closes both connections and removes temp file
  orig_read_bin <- base::readBin
  rb_state <- new.env(parent = emptyenv())
  rb_state$calls <- 0L
  mid_dest <- file.path(tmp_dir, "mid_err.mgf")
  testthat::with_mocked_bindings(
    readBin = function(...) {
      rb_state$calls <- rb_state$calls + 1L
      if (rb_state$calls == 2L) {
        stop("simulated mid-stream read error", call. = FALSE)
      }
      orig_read_bin(...)
    },
    .package = "base",
    {
      expect_error(
        decompress_fn(gz_path, dest = mid_dest),
        "simulated mid-stream read error"
      )
    }
  )
  expect_false(file.exists(mid_dest))
  expect_identical(list.files(tmp_dir, pattern = "^\\.tmp_gz_"), character(0))

  # Read warning from gzfile() is escalated to an error
  rb_state$calls <- 0L
  warn_dest <- file.path(tmp_dir, "warn_err.mgf")
  testthat::with_mocked_bindings(
    readBin = function(...) {
      rb_state$calls <- rb_state$calls + 1L
      if (rb_state$calls == 2L) {
        warning("simulated corrupt gzip stream")
      }
      orig_read_bin(...)
    },
    .package = "base",
    {
      expect_error(
        decompress_fn(gz_path, dest = warn_dest),
        "simulated corrupt gzip stream"
      )
    }
  )
  expect_false(file.exists(warn_dest))
  expect_identical(list.files(tmp_dir, pattern = "^\\.tmp_gz_"), character(0))
})

test_that("extract_zip_member extracts single matching archive entry", {
  extract_fn <- getFromNamespace("extract_zip_member", "SpectRalLibRaRies")

  tmp_dir <- tempfile("zip_test_")
  nested_dir <- file.path(tmp_dir, "repo-abc123", "data")
  dir.create(nested_dir, recursive = TRUE)
  on.exit(unlink(tmp_dir, recursive = TRUE), add = TRUE)

  mgf_rel <- file.path("repo-abc123", "data", "multims2_spectra.mgf")
  mgf_abs <- file.path(tmp_dir, mgf_rel)
  writeLines(c("BEGIN IONS", "PEPMASS=112.0505", "END IONS"), mgf_abs)

  zip_path <- file.path(tmp_dir, "archive.zip")
  old_wd <- getwd()
  on.exit(setwd(old_wd), add = TRUE)
  setwd(tmp_dir)
  utils::zip(zipfile = zip_path, files = mgf_rel, flags = "-q")
  unlink(file.path(tmp_dir, "repo-abc123"), recursive = TRUE)

  exdir <- file.path(tmp_dir, "nested", "out")
  extracted <- extract_fn(
    zip_path = zip_path,
    member_pattern = "multims2_spectra\\.mgf$",
    exdir = exdir
  )
  expect_true(file.exists(extracted))
  expect_identical(basename(extracted), "multims2_spectra.mgf")

  expect_error(
    extract_fn(zip_path, member_pattern = "missing\\.mgf$", exdir = exdir),
    "No archive entry"
  )
  expect_error(extract_fn(file.path(tmp_dir, "missing.zip")), "does not exist")

  multi_dir <- file.path(tmp_dir, "multi")
  dir.create(multi_dir)
  writeLines("a", file.path(multi_dir, "one.mgf"))
  writeLines("b", file.path(multi_dir, "two.mgf"))
  multi_zip <- file.path(tmp_dir, "multi.zip")
  utils::zip(
    zipfile = multi_zip,
    files = c("multi/one.mgf", "multi/two.mgf"),
    flags = "-q"
  )
  expect_error(
    extract_fn(multi_zip, member_pattern = "\\.mgf$", exdir = exdir),
    "Expected a single archive entry"
  )

  empty_dir <- file.path(tmp_dir, "empty_arc")
  dir.create(empty_dir)
  file.create(file.path(empty_dir, "empty.mgf"))
  empty_zip <- file.path(tmp_dir, "empty.zip")
  utils::zip(zipfile = empty_zip, files = "empty_arc/empty.mgf", flags = "-q")
  expect_error(
    extract_fn(empty_zip, member_pattern = "empty\\.mgf$", exdir = exdir),
    "empty"
  )
  expect_false(file.exists(file.path(exdir, "empty_arc", "empty.mgf")))

  for (bad_entry in c(
    "../evil.mgf",
    "a/../b.mgf",
    "/abs/evil.mgf",
    "C:/evil.mgf",
    "dir/"
  )) {
    testthat::with_mocked_bindings(
      unzip = function(zipfile, files = NULL, list = FALSE, exdir = ".") {
        data.frame(Name = bad_entry, stringsAsFactors = FALSE)
      },
      .package = "utils",
      {
        expect_error(
          extract_fn(zip_path, member_pattern = ".*", exdir = exdir),
          "Unsafe archive entry path"
        )
      }
    )
  }

  orig_unzip <- utils::unzip
  testthat::local_mocked_bindings(
    unzip = function(zipfile, files = NULL, list = FALSE, exdir = ".") {
      if (isTRUE(list)) {
        return(orig_unzip(zipfile, list = TRUE))
      }
      character(0)
    },
    .package = "utils"
  )
  expect_error(
    extract_fn(
      zip_path = zip_path,
      member_pattern = "multims2_spectra\\.mgf$",
      exdir = exdir
    ),
    "Failed to extract"
  )
})

test_that("read_prepared_tsv reads plain and gzipped TSVs cleanly", {
  read_tsv_fn <- getFromNamespace("read_prepared_tsv", "SpectRalLibRaRies")

  tmp_dir <- tempfile("tsv_test_")
  dir.create(tmp_dir)
  on.exit(unlink(tmp_dir, recursive = TRUE), add = TRUE)

  df_in <- data.frame(
    structure_smiles = c(
      "Cn1cnc2n(C)c(=O)n(C)c(=O)c12",
      "Cn1cnc2[nH]c(=O)n(C)c(=O)c12"
    ),
    structure_smiles_no_stereo = c(
      "Cn1cnc2n(C)c(=O)n(C)c(=O)c12",
      "Cn1cnc2[nH]c(=O)n(C)c(=O)c12"
    ),
    organism_name = c(NA_character_, NA_character_),
    "extra col" = c("00123", "00456"),
    check.names = FALSE,
    stringsAsFactors = FALSE
  )

  gz_tsv <- file.path(tmp_dir, "test_prepared.tsv.gz")
  con <- gzfile(gz_tsv, "wt")
  utils::write.table(df_in, con, sep = "\t", row.names = FALSE, quote = FALSE)
  close(con)

  df_out <- read_tsv_fn(gz_tsv)
  expect_identical(class(df_out), "data.frame")
  expect_identical(names(df_out), names(df_in))
  expect_identical(df_out$structure_smiles, df_in$structure_smiles)
  expect_identical(df_out[["extra col"]], c("00123", "00456"))
  expect_error(
    read_tsv_fn(file.path(tmp_dir, "missing.tsv.gz")),
    "does not exist"
  )

  # Ragged rows are rejected because fill = FALSE
  ragged_tsv <- file.path(tmp_dir, "ragged.tsv.gz")
  con_rag <- gzfile(ragged_tsv, "wt")
  writeLines(c("a\tb\tc", "1\t2"), con_rag)
  close(con_rag)
  expect_error(read_tsv_fn(ragged_tsv))
})

test_that("export_library_rda validates inputs and writes RDA files", {
  tmp_root <- tempfile("export_test_")
  exp_dir <- file.path(tmp_root, "interim", "spectra", "exp")
  sop_dir <- file.path(tmp_root, "interim", "sop")
  out_dir <- file.path(tmp_root, "deep", "out")
  dir.create(exp_dir, recursive = TRUE)
  dir.create(sop_dir, recursive = TRUE)
  on.exit(unlink(tmp_root, recursive = TRUE), add = TRUE)

  make_pol_df <- function(pol_charge, adduct_str) {
    d <- data.frame(
      compound_id = "C1",
      name = "Test",
      precursor_mz = 150.05,
      adduct = adduct_str,
      inchikey = "ryyvlzvuvijvgh-uhfffaoysa-n",
      collision_energy = " 20 V ",
      precursorCharge = pol_charge,
      stringsAsFactors = FALSE
    )
    d$mz <- list(c(100.0, 150.05))
    d$intensity <- list(c(50, 100))
    d
  }

  saveRDS(
    df_to_spectra(make_pol_df(1L, "[M+H]+")),
    file.path(exp_dir, "multims2_pos.rds")
  )
  saveRDS(
    df_to_spectra(make_pol_df(-1L, "[M-H]-")),
    file.path(exp_dir, "multims2_neg.rds")
  )

  sop_df <- data.frame(
    structure_smiles = "C",
    structure_smiles_no_stereo = "C",
    organism_name = NA_character_,
    stringsAsFactors = FALSE
  )
  con <- gzfile(file.path(sop_dir, "multims2_prepared.tsv.gz"), "wt")
  utils::write.table(sop_df, con, sep = "\t", row.names = FALSE, quote = FALSE)
  close(con)

  written <- export_library_rda(
    library = "multims2",
    interim_dir = file.path(tmp_root, "interim"),
    out_dir = out_dir
  )
  expect_true(all(file.exists(written)))

  env_check <- new.env(parent = emptyenv())
  load(written[["pos"]], envir = env_check)
  load(written[["neg"]], envir = env_check)
  load(written[["prepared"]], envir = env_check)

  expect_identical(class(env_check$multims2_pos), "data.frame")
  expect_identical(env_check$multims2_pos$polarity, 1L)
  expect_identical(
    env_check$multims2_pos$inchikey,
    "RYYVLZVUVIJVGH-UHFFFAOYSA-N"
  )
  expect_identical(env_check$multims2_pos$collision_energy, "20 V")
  expect_identical(env_check$multims2_neg$polarity, 0L)
  expect_identical(class(env_check$multims2_prepared), "data.frame")

  raw_dir <- file.path(tmp_root, "out_raw")
  written_raw <- export_library_rda(
    library = "multims2",
    interim_dir = file.path(tmp_root, "interim"),
    out_dir = raw_dir,
    harmonize = FALSE,
    validate = FALSE
  )
  env_raw <- new.env(parent = emptyenv())
  load(written_raw[["pos"]], envir = env_raw)
  expect_identical(
    env_raw$multims2_pos$inchikey,
    "ryyvlzvuvijvgh-uhfffaoysa-n"
  )
  expect_identical(env_raw$multims2_pos$collision_energy, " 20 V ")

  saveRDS(
    df_to_spectra(make_pol_df(1L, "[M+H]+")),
    file.path(exp_dir, "gnps_11566051_pos.rds")
  )
  saveRDS(
    df_to_spectra(make_pol_df(-1L, "[M-H]-")),
    file.path(exp_dir, "gnps_11566051_neg.rds")
  )
  con_gnps <- gzfile(file.path(sop_dir, "gnps_11566051_prepared.tsv.gz"), "wt")
  utils::write.table(
    sop_df,
    con_gnps,
    sep = "\t",
    row.names = FALSE,
    quote = FALSE
  )
  close(con_gnps)

  pref_dir <- file.path(tmp_root, "out_prefix")
  written_pref <- export_library_rda(
    library = "gnps",
    interim_dir = file.path(tmp_root, "interim"),
    out_dir = pref_dir,
    interim_prefix = "gnps_11566051"
  )
  expect_identical(basename(written_pref[["pos"]]), "gnps_pos.rda")
  expect_true(all(file.exists(written_pref)))

  raw_val_exp <- file.path(tmp_root, "raw_val_interim", "spectra", "exp")
  raw_val_sop <- file.path(tmp_root, "raw_val_interim", "sop")
  dir.create(raw_val_exp, recursive = TRUE)
  dir.create(raw_val_sop, recursive = TRUE)
  make_valid_pol_df <- function(pol_val, chg_val, adduct_str) {
    d <- make_pol_df(chg_val, adduct_str)
    d$inchikey <- "RYYVLZVUVIJVGH-UHFFFAOYSA-N"
    d$polarity <- pol_val
    d
  }
  saveRDS(
    df_to_spectra(make_valid_pol_df(1L, 1L, "[M+H]+")),
    file.path(raw_val_exp, "multims2_pos.rds")
  )
  saveRDS(
    df_to_spectra(make_valid_pol_df(0L, -1L, "[M-H]-")),
    file.path(raw_val_exp, "multims2_neg.rds")
  )
  file.copy(
    file.path(sop_dir, "multims2_prepared.tsv.gz"),
    file.path(raw_val_sop, "multims2_prepared.tsv.gz")
  )
  raw_val_dir <- file.path(tmp_root, "out_raw_validated")
  written_raw_val <- export_library_rda(
    library = "multims2",
    interim_dir = file.path(tmp_root, "raw_val_interim"),
    out_dir = raw_val_dir,
    harmonize = FALSE,
    validate = TRUE
  )
  expect_true(all(file.exists(written_raw_val)))

  bad_sop_dir <- file.path(tmp_root, "bad_interim", "sop")
  bad_exp_dir <- file.path(tmp_root, "bad_interim", "spectra", "exp")
  dir.create(bad_sop_dir, recursive = TRUE)
  dir.create(bad_exp_dir, recursive = TRUE)
  file.copy(
    file.path(exp_dir, "multims2_pos.rds"),
    file.path(bad_exp_dir, "multims2_pos.rds")
  )
  file.copy(
    file.path(exp_dir, "multims2_neg.rds"),
    file.path(bad_exp_dir, "multims2_neg.rds")
  )
  bad_sop <- data.frame(
    structure_smiles = "C",
    structure_smiles_no_stereo = "C",
    stringsAsFactors = FALSE
  )
  con_bad <- gzfile(file.path(bad_sop_dir, "multims2_prepared.tsv.gz"), "wt")
  utils::write.table(
    bad_sop,
    con_bad,
    sep = "\t",
    row.names = FALSE,
    quote = FALSE
  )
  close(con_bad)
  bad_sop_out <- file.path(tmp_root, "bad_sop_out")
  expect_error(
    export_library_rda(
      "multims2",
      interim_dir = file.path(tmp_root, "bad_interim"),
      out_dir = bad_sop_out
    ),
    "missing column"
  )
  expect_false(dir.exists(bad_sop_out))

  one_missing_dir <- file.path(tmp_root, "one_missing")
  dir.create(file.path(one_missing_dir, "spectra", "exp"), recursive = TRUE)
  dir.create(file.path(one_missing_dir, "sop"), recursive = TRUE)
  file.copy(
    file.path(exp_dir, "multims2_pos.rds"),
    file.path(one_missing_dir, "spectra", "exp", "multims2_pos.rds")
  )
  file.copy(
    file.path(exp_dir, "multims2_neg.rds"),
    file.path(one_missing_dir, "spectra", "exp", "multims2_neg.rds")
  )
  expect_error(
    export_library_rda("multims2", interim_dir = one_missing_dir),
    "Missing interim file"
  )

  bad_meta_dir <- file.path(tmp_root, "bad_meta")
  dir.create(file.path(bad_meta_dir, "spectra", "exp"), recursive = TRUE)
  dir.create(file.path(bad_meta_dir, "sop"), recursive = TRUE)
  bad_pol_df <- make_pol_df(1L, "[M+H]+")
  bad_pol_df$inchikey <- "BAD_IK"
  saveRDS(
    df_to_spectra(bad_pol_df),
    file.path(bad_meta_dir, "spectra", "exp", "multims2_pos.rds")
  )
  saveRDS(
    df_to_spectra(make_pol_df(-1L, "[M-H]-")),
    file.path(bad_meta_dir, "spectra", "exp", "multims2_neg.rds")
  )
  file.copy(
    file.path(sop_dir, "multims2_prepared.tsv.gz"),
    file.path(bad_meta_dir, "sop", "multims2_prepared.tsv.gz")
  )
  expect_error(
    export_library_rda(
      "multims2",
      interim_dir = bad_meta_dir,
      out_dir = out_dir
    ),
    "inchikey"
  )

  expect_error(
    export_library_rda(
      "unknown_lib",
      interim_dir = file.path(tmp_root, "interim")
    ),
    "Unknown library"
  )
  expect_error(
    export_library_rda(
      "gnps",
      interim_dir = file.path(tmp_root, "interim"),
      out_dir = out_dir
    ),
    "Missing interim file"
  )
  expect_error(
    export_library_rda(
      "multims2",
      interim_dir = file.path(tmp_root, "interim"),
      out_dir = out_dir,
      compress = "lzma"
    ),
    "compress must be one of"
  )
  expect_error(
    export_library_rda(
      "multims2",
      interim_dir = file.path(tmp_root, "interim"),
      out_dir = out_dir,
      interim_prefix = ""
    ),
    "interim_prefix"
  )
})

test_that("export_library_rda rejects malformed SOP tables before writing", {
  tmp_root <- tempfile("export_sop_test_")
  exp_dir <- file.path(tmp_root, "interim", "spectra", "exp")
  sop_dir <- file.path(tmp_root, "interim", "sop")
  dir.create(exp_dir, recursive = TRUE)
  dir.create(sop_dir, recursive = TRUE)
  on.exit(unlink(tmp_root, recursive = TRUE), add = TRUE)

  make_pol_df <- function(pol_charge, adduct_str) {
    d <- data.frame(
      compound_id = "C1",
      name = "Test",
      precursor_mz = 150.05,
      adduct = adduct_str,
      inchikey = "ryyvlzvuvijvgh-uhfffaoysa-n",
      collision_energy = " 20 V ",
      precursorCharge = pol_charge,
      stringsAsFactors = FALSE
    )
    d$mz <- list(c(100.0, 150.05))
    d$intensity <- list(c(50, 100))
    d
  }
  saveRDS(
    df_to_spectra(make_pol_df(1L, "[M+H]+")),
    file.path(exp_dir, "multims2_pos.rds")
  )
  saveRDS(
    df_to_spectra(make_pol_df(-1L, "[M-H]-")),
    file.path(exp_dir, "multims2_neg.rds")
  )
  sop_df <- data.frame(
    structure_smiles = "C",
    structure_smiles_no_stereo = "C",
    organism_name = NA_character_,
    stringsAsFactors = FALSE
  )

  for (bad_case in list(
    sop_df[0L, , drop = FALSE],
    data.frame(
      structure_smiles = NA_character_,
      structure_smiles_no_stereo = "C",
      organism_name = NA_character_,
      stringsAsFactors = FALSE
    ),
    data.frame(
      structure_smiles = "   ",
      structure_smiles_no_stereo = "C",
      organism_name = NA_character_,
      stringsAsFactors = FALSE
    ),
    data.frame(
      structure_smiles = "C",
      structure_smiles_no_stereo = NA_character_,
      organism_name = NA_character_,
      stringsAsFactors = FALSE
    ),
    data.frame(
      structure_smiles = "C",
      structure_smiles_no_stereo = "   ",
      organism_name = NA_character_,
      stringsAsFactors = FALSE
    )
  )) {
    bad_val_dir <- tempfile("bad_sop_val_", tmpdir = tmp_root)
    dir.create(file.path(bad_val_dir, "spectra", "exp"), recursive = TRUE)
    dir.create(file.path(bad_val_dir, "sop"), recursive = TRUE)
    file.copy(
      file.path(exp_dir, "multims2_pos.rds"),
      file.path(bad_val_dir, "spectra", "exp", "multims2_pos.rds")
    )
    file.copy(
      file.path(exp_dir, "multims2_neg.rds"),
      file.path(bad_val_dir, "spectra", "exp", "multims2_neg.rds")
    )
    con_bv <- gzfile(
      file.path(bad_val_dir, "sop", "multims2_prepared.tsv.gz"),
      "wt"
    )
    utils::write.table(
      bad_case,
      con_bv,
      sep = "\t",
      row.names = FALSE,
      quote = FALSE
    )
    close(con_bv)
    bv_out <- tempfile("bv_out_", tmpdir = tmp_root)
    expect_error(
      export_library_rda(
        "multims2",
        interim_dir = bad_val_dir,
        out_dir = bv_out
      )
    )
    expect_false(dir.exists(bv_out))
  }
})

test_that("export_library_rda rolls back atomically on staging/commit error", {
  tmp_root <- tempfile("export_rb_test_")
  exp_dir <- file.path(tmp_root, "interim", "spectra", "exp")
  sop_dir <- file.path(tmp_root, "interim", "sop")
  dir.create(exp_dir, recursive = TRUE)
  dir.create(sop_dir, recursive = TRUE)
  on.exit(unlink(tmp_root, recursive = TRUE), add = TRUE)

  make_pol_df <- function(pol_charge, adduct_str) {
    d <- data.frame(
      compound_id = "C1",
      name = "Test",
      precursor_mz = 150.05,
      adduct = adduct_str,
      inchikey = "ryyvlzvuvijvgh-uhfffaoysa-n",
      collision_energy = " 20 V ",
      precursorCharge = pol_charge,
      stringsAsFactors = FALSE
    )
    d$mz <- list(c(100.0, 150.05))
    d$intensity <- list(c(50, 100))
    d
  }
  saveRDS(
    df_to_spectra(make_pol_df(1L, "[M+H]+")),
    file.path(exp_dir, "multims2_pos.rds")
  )
  saveRDS(
    df_to_spectra(make_pol_df(-1L, "[M-H]-")),
    file.path(exp_dir, "multims2_neg.rds")
  )
  sop_df <- data.frame(
    structure_smiles = "C",
    structure_smiles_no_stereo = "C",
    organism_name = NA_character_,
    stringsAsFactors = FALSE
  )
  con <- gzfile(file.path(sop_dir, "multims2_prepared.tsv.gz"), "wt")
  utils::write.table(sop_df, con, sep = "\t", row.names = FALSE, quote = FALSE)
  close(con)

  # Atomic rollback when neg fails after pos succeeds
  rb_dir <- file.path(tmp_root, "rollback_out")
  export_library_rda(
    "multims2",
    interim_dir = file.path(tmp_root, "interim"),
    out_dir = rb_dir
  )
  orig_pos <- readBin(
    file.path(rb_dir, "multims2_pos.rda"),
    "raw",
    n = file.info(file.path(rb_dir, "multims2_pos.rda"))$size
  )
  rb_in <- file.path(tmp_root, "rb_interim")
  dir.create(file.path(rb_in, "spectra", "exp"), recursive = TRUE)
  dir.create(file.path(rb_in, "sop"), recursive = TRUE)
  file.copy(
    file.path(exp_dir, "multims2_pos.rds"),
    file.path(rb_in, "spectra", "exp", "multims2_pos.rds")
  )
  bad_neg <- make_pol_df(-1L, "[M-H]-")
  bad_neg$inchikey <- "BAD_NEG"
  saveRDS(
    df_to_spectra(bad_neg),
    file.path(rb_in, "spectra", "exp", "multims2_neg.rds")
  )
  file.copy(
    file.path(sop_dir, "multims2_prepared.tsv.gz"),
    file.path(rb_in, "sop", "multims2_prepared.tsv.gz")
  )
  expect_error(
    export_library_rda("multims2", interim_dir = rb_in, out_dir = rb_dir),
    "inchikey"
  )
  after_pos <- readBin(
    file.path(rb_dir, "multims2_pos.rda"),
    "raw",
    n = file.info(file.path(rb_dir, "multims2_pos.rda"))$size
  )
  expect_identical(after_pos, orig_pos)
  expect_identical(
    list.files(rb_dir, pattern = "^\\.(tmp|bak)_", all.files = TRUE),
    character(0)
  )

  # Filename-pattern mocks for backup, commit, and rollback failures
  orig_rename <- base::file.rename
  testthat::with_mocked_bindings(
    file.rename = function(from, to) {
      if (grepl("\\.bak_pos_", basename(to))) {
        return(FALSE)
      }
      orig_rename(from, to)
    },
    .package = "base",
    {
      expect_error(
        export_library_rda(
          "multims2",
          interim_dir = file.path(tmp_root, "interim"),
          out_dir = rb_dir
        ),
        "Failed to back up"
      )
    }
  )

  testthat::with_mocked_bindings(
    file.rename = function(from, to) {
      if (
        grepl("^\\.tmp_neg_", basename(from)) &&
          identical(basename(to), "multims2_neg.rda")
      ) {
        return(FALSE)
      }
      orig_rename(from, to)
    },
    .package = "base",
    {
      expect_error(
        export_library_rda(
          "multims2",
          interim_dir = file.path(tmp_root, "interim"),
          out_dir = rb_dir
        ),
        "Failed to move output file"
      )
    }
  )
  restored_pos <- readBin(
    file.path(rb_dir, "multims2_pos.rda"),
    "raw",
    n = file.info(file.path(rb_dir, "multims2_pos.rda"))$size
  )
  expect_identical(restored_pos, orig_pos)

  # Partial target is unlinked before restore; failed restore warns & keeps bak
  expect_warning(
    testthat::with_mocked_bindings(
      file.rename = function(from, to) {
        if (
          grepl("^\\.tmp_neg_", basename(from)) &&
            identical(basename(to), "multims2_neg.rda")
        ) {
          writeLines("partial", file.path(rb_dir, "multims2_pos.rda"))
          return(FALSE)
        }
        if (
          grepl("\\.bak_pos_", basename(from)) &&
            identical(basename(to), "multims2_pos.rda")
        ) {
          return(FALSE)
        }
        orig_rename(from, to)
      },
      .package = "base",
      {
        expect_error(
          export_library_rda(
            "multims2",
            interim_dir = file.path(tmp_root, "interim"),
            out_dir = rb_dir
          ),
          "Failed to move output file"
        )
      }
    ),
    "Backup preserved on disk"
  )
  expect_false(file.exists(file.path(rb_dir, "multims2_pos.rda")))
  kept_baks <- list.files(
    rb_dir,
    pattern = "^\\.bak_pos_",
    all.files = TRUE,
    full.names = TRUE
  )
  expect_length(kept_baks, 1L)
  expect_identical(
    readBin(kept_baks[[1L]], "raw", n = file.info(kept_baks[[1L]])$size),
    orig_pos
  )
  unlink(kept_baks)

  # Fresh dir commit failure unlinks created pos file
  fresh_fail <- file.path(tmp_root, "fresh_fail")
  testthat::with_mocked_bindings(
    file.rename = function(from, to) {
      if (identical(basename(to), "multims2_neg.rda")) {
        return(FALSE)
      }
      orig_rename(from, to)
    },
    .package = "base",
    {
      expect_error(
        export_library_rda(
          "multims2",
          interim_dir = file.path(tmp_root, "interim"),
          out_dir = fresh_fail
        ),
        "Failed to move output file"
      )
    }
  )
  expect_identical(
    list.files(fresh_fail, all.files = TRUE, no.. = TRUE),
    character(0)
  )
})

test_that("prepare_spectral_library validates arguments upfront", {
  expect_error(prepare_spectral_library("unknown_lib"), "Unknown library")
  expect_error(
    prepare_spectral_library("multims2", source_dir = ""),
    "source_dir"
  )
  expect_error(
    prepare_spectral_library("gnps", log_file = "auto", logs_dir = ""),
    "logs_dir"
  )
  expect_error(
    prepare_spectral_library(
      "multims2",
      paths_file = "/nonexistent/paths.yaml"
    ),
    "does not exist"
  )
})

test_that("prepare_spectral_library handles mocked sources and logger", {
  tmp_root <- tempfile("prep_mock_")
  dir.create(tmp_root, recursive = TRUE)
  on.exit(unlink(tmp_root, recursive = TRUE), add = TRUE)

  captured <- new.env(parent = emptyenv())
  testthat::local_mocked_bindings(
    get_last_version_from_zenodo = function(doi, pattern, path) {
      captured$zenodo <- list(doi = doi, pattern = pattern, path = path)
      if (grepl("\\.gz$", path)) {
        con <- gzfile(path, "wt")
        writeLines(c("BEGIN IONS", "PEPMASS=100.0", "END IONS"), con)
        close(con)
      } else if (grepl("\\.zip$", path)) {
        stage_dir <- tempfile("zip_stage_")
        dir.create(stage_dir)
        on.exit(unlink(stage_dir, recursive = TRUE), add = TRUE)
        writeLines(
          c("BEGIN IONS", "PEPMASS=112.0", "END IONS"),
          file.path(stage_dir, "multims2_spectra.mgf")
        )
        old_wd <- getwd()
        on.exit(setwd(old_wd), add = TRUE)
        setwd(stage_dir)
        utils::zip(zipfile = path, files = "multims2_spectra.mgf", flags = "-q")
      } else {
        writeLines("BEGIN IONS\nEND IONS", path)
      }
      invisible(path)
    },
    get_file = function(url, export) {
      captured$url <- list(url = url, export = export)
      writeLines("NAME: Test", export)
      invisible(export)
    },
    prepare_libraries_spectra = function(...) {
      captured$prepare_args <- list(...)
      list(status = "ok", input = captured$prepare_args$input)
    },
    .package = "tima"
  )

  before_app <- logger::log_appender()
  log_path <- file.path(tmp_root, "deep", "logs", "gnps.log")
  res_gnps <- prepare_spectral_library(
    "gnps",
    source_dir = file.path(tmp_root, "deep_src", "a", "src_gnps"),
    log_file = log_path
  )
  expect_identical(res_gnps$status, "ok")
  expect_identical(captured$zenodo$doi, "10.5281/zenodo.11566051")
  expect_identical(captured$prepare_args$nam_lib, "gnps")
  expect_identical(captured$prepare_args$col_ad, "ADDUCT")
  expect_null(captured$prepare_args$col_ce)
  expect_true(file.exists(log_path))
  log_lines <- readLines(log_path)
  expect_true(any(grepl(
    "Preparing spectral library: gnps",
    log_lines,
    fixed = TRUE
  )))
  expect_true(any(grepl("Prepared gnps", log_lines, fixed = TRUE)))
  expect_identical(logger::log_appender(), before_app)

  res_env <- prepare_spectral_library(
    "enveda180",
    source_dir = file.path(tmp_root, "src_enveda")
  )
  expect_true(grepl("\\.mgf$", res_env$input))
  expect_true(file.exists(res_env$input))

  res_ms2 <- prepare_spectral_library(
    "multims2",
    source_dir = file.path(tmp_root, "src_multims2")
  )
  expect_identical(basename(res_ms2$input), "multims2_spectra.mgf")
  expect_true(file.exists(res_ms2$input))

  res_mb <- prepare_spectral_library(
    "massbank",
    source_dir = file.path(tmp_root, "src_mb")
  )
  expect_true(grepl("MassBank_NISTformat\\.msp$", captured$url$url))
  expect_identical(basename(res_mb$input), "MassBank_NISTformat.msp")

  # log_file = "auto" resolves to file.path(logs_dir, spec$log_file)
  auto_logs_dir <- file.path(tmp_root, "auto_logs")
  res_auto <- prepare_spectral_library(
    "gnps",
    source_dir = file.path(tmp_root, "src_auto"),
    log_file = "auto",
    logs_dir = auto_logs_dir
  )
  expect_identical(res_auto$status, "ok")
  auto_log_path <- file.path(auto_logs_dir, "gnps.log")
  expect_true(file.exists(auto_log_path))
  auto_log_lines <- readLines(auto_log_path)
  expect_true(any(grepl(
    "Preparing spectral library: gnps",
    auto_log_lines,
    fixed = TRUE
  )))
  expect_identical(logger::log_appender(), before_app)
})

test_that("prepare_spectral_library validates config and restores logger", {
  tmp_root <- tempfile("prep_err_")
  dir.create(tmp_root, recursive = TRUE)
  on.exit(unlink(tmp_root, recursive = TRUE), add = TRUE)

  bad_key_yaml <- file.path(tmp_root, "missing_key.yaml")
  writeLines("urls:\n  other:\n    doi: x", bad_key_yaml)
  expect_error(
    prepare_spectral_library(
      "gnps",
      source_dir = tmp_root,
      paths_file = bad_key_yaml
    ),
    "Missing URL configuration key"
  )

  no_pat_yaml <- file.path(tmp_root, "no_pat.yaml")
  writeLines("urls:\n  gnps:\n    doi: 10.5281/zenodo.1", no_pat_yaml)
  expect_error(
    prepare_spectral_library(
      "gnps",
      source_dir = tmp_root,
      paths_file = no_pat_yaml
    ),
    "No file patterns"
  )

  no_doi_yaml <- file.path(tmp_root, "no_doi.yaml")
  writeLines("urls:\n  gnps:\n    patterns:\n      a: a.mgf", no_doi_yaml)
  expect_error(
    prepare_spectral_library(
      "gnps",
      source_dir = tmp_root,
      paths_file = no_doi_yaml
    ),
    "Missing Zenodo DOI"
  )

  no_url_yaml <- file.path(tmp_root, "no_url.yaml")
  writeLines(
    "urls:\n  massbank:\n    patterns:\n      a: a.msp",
    no_url_yaml
  )
  expect_error(
    prepare_spectral_library(
      "massbank",
      source_dir = tmp_root,
      paths_file = no_url_yaml
    ),
    "Missing URL or version"
  )

  no_ver_yaml <- file.path(tmp_root, "no_ver.yaml")
  writeLines(
    c(
      "urls:",
      "  massbank:",
      "    url: https://example.org",
      "    patterns:",
      "      a: a.msp"
    ),
    no_ver_yaml
  )
  expect_error(
    prepare_spectral_library(
      "massbank",
      source_dir = tmp_root,
      paths_file = no_ver_yaml
    ),
    "Missing URL or version"
  )

  blank_doi_yaml <- file.path(tmp_root, "blank_doi.yaml")
  writeLines(
    "urls:\n  gnps:\n    doi: '   '\n    patterns:\n      a: a.mgf",
    blank_doi_yaml
  )
  expect_error(
    prepare_spectral_library(
      "gnps",
      source_dir = tmp_root,
      paths_file = blank_doi_yaml
    ),
    "Missing Zenodo DOI"
  )

  blank_url_yaml <- file.path(tmp_root, "blank_url.yaml")
  writeLines(
    c(
      "urls:",
      "  massbank:",
      "    url: '  '",
      "    version: '2025'",
      "    patterns:",
      "      a: a.msp"
    ),
    blank_url_yaml
  )
  expect_error(
    prepare_spectral_library(
      "massbank",
      source_dir = tmp_root,
      paths_file = blank_url_yaml
    ),
    "Missing URL or version"
  )

  testthat::local_mocked_bindings(
    get_last_version_from_zenodo = function(doi, pattern, path) {
      invisible(path)
    },
    .package = "tima"
  )
  expect_error(
    prepare_spectral_library(
      "gnps",
      source_dir = file.path(tmp_root, "src_empty_dl")
    ),
    "Downloaded file\\(s\\) missing or empty"
  )

  testthat::local_mocked_bindings(
    get_last_version_from_zenodo = function(doi, pattern, path) {
      writeLines("BEGIN IONS\nEND IONS", path)
      invisible(path)
    },
    prepare_libraries_spectra = function(...) {
      stop("simulated prepare failure", call. = FALSE)
    },
    .package = "tima"
  )

  before_app <- logger::log_appender()
  err_log <- file.path(tmp_root, "err.log")
  expect_error(
    prepare_spectral_library(
      "gnps",
      source_dir = file.path(tmp_root, "src_err"),
      log_file = err_log
    ),
    "simulated prepare failure"
  )
  expect_identical(logger::log_appender(), before_app)

  # Invalid paths_file must not create log dir or alter logger appender
  untouched_log <- file.path(tmp_root, "never_created", "x.log")
  expect_error(
    prepare_spectral_library(
      "gnps",
      paths_file = "/nonexistent/paths.yaml",
      log_file = untouched_log
    ),
    "does not exist"
  )
  expect_false(dir.exists(dirname(untouched_log)))
  untouched_auto_dir <- file.path(tmp_root, "never_created_auto")
  expect_error(
    prepare_spectral_library(
      "gnps",
      paths_file = "/nonexistent/paths.yaml",
      log_file = "auto",
      logs_dir = untouched_auto_dir
    ),
    "does not exist"
  )
  expect_false(dir.exists(untouched_auto_dir))
  expect_identical(logger::log_appender(), before_app)
})

test_that("download_library_sources validates mode, archive, and patterns", {
  tmp_root <- tempfile("dl_val_")
  dir.create(tmp_root, recursive = TRUE)
  on.exit(unlink(tmp_root, recursive = TRUE), add = TRUE)

  dl_fn <- getFromNamespace("download_library_sources", "SpectRalLibRaRies")
  spec_fn <- getFromNamespace("get_library_spec", "SpectRalLibRaRies")
  gnps_spec <- spec_fn("gnps")
  mb_spec <- spec_fn("massbank")

  expect_error(
    dl_fn(gnps_spec, list(doi = "10.1/x", patterns = list(" ")), tmp_root),
    "Invalid file patterns"
  )
  expect_error(
    dl_fn(
      gnps_spec,
      list(doi = "10.1/x", patterns = list("a/same.mgf", "b/same.mgf")),
      tmp_root
    ),
    "Duplicate destination filename"
  )

  dl_called <- new.env(parent = emptyenv())
  dl_called$count <- 0L
  testthat::local_mocked_bindings(
    get_file = function(url, export) {
      dl_called$count <- dl_called$count + 1L
      writeLines("NAME: T", export)
      invisible(export)
    },
    get_last_version_from_zenodo = function(doi, pattern, path) {
      dl_called$count <- dl_called$count + 1L
      invisible(path)
    },
    .package = "tima"
  )

  bad_mode_spec <- gnps_spec
  bad_mode_spec$download_mode <- "ftp"
  expect_error(
    dl_fn(
      bad_mode_spec,
      list(doi = "10.1/x", patterns = list("a.mgf")),
      tmp_root
    ),
    "Unsupported download_mode"
  )
  expect_identical(dl_called$count, 0L)

  bad_arc_spec <- mb_spec
  bad_arc_spec$archive_type <- "tar"
  expect_error(
    dl_fn(
      bad_arc_spec,
      list(
        url = "https://example.org",
        version = "v1",
        patterns = list("a.tar")
      ),
      tmp_root
    ),
    "Unsupported archive_type"
  )
  expect_identical(dl_called$count, 0L)

  bad_zip_spec <- spec_fn("multims2")
  bad_zip_spec$zip_member_pattern <- NA_character_
  expect_error(
    dl_fn(
      bad_zip_spec,
      list(doi = "10.1/x", patterns = list("a.zip")),
      tmp_root
    ),
    "Missing zip_member_pattern"
  )
  expect_identical(dl_called$count, 0L)

  url_state <- new.env(parent = emptyenv())
  testthat::with_mocked_bindings(
    get_file = function(url, export) {
      url_state$url <- url
      writeLines("NAME: T", export)
      invisible(export)
    },
    .package = "tima",
    {
      dl_fn(
        mb_spec,
        list(
          url = "https://example.org///",
          version = "/2025.10/",
          patterns = list("/file.msp")
        ),
        tmp_root
      )
    }
  )
  expect_identical(url_state$url, "https://example.org/2025.10/file.msp")
})

test_that("library_provenance covers every registry prefix", {
  prov <- library_provenance()
  reg <- library_registry()
  expect_identical(class(prov), "data.frame")
  expect_identical(
    names(prov),
    c(
      "dataset_prefix",
      "upstream_source",
      "upstream_version",
      "interim_prefix",
      "verified_against",
      "note"
    )
  )
  expect_identical(anyDuplicated(prov$dataset_prefix), 0L)
  expect_setequal(prov$dataset_prefix, reg$dataset_prefix)
  expect_true(all(nzchar(prov$upstream_source)))
  expect_true(all(
    is.na(prov$verified_against) | prov$verified_against == "prepared_table"
  ))
  expect_true(all(is.na(prov$verified_against) | !is.na(prov$interim_prefix)))

  expect_error(
    library_provenance("/nonexistent/provenance.csv"),
    "does not exist"
  )

  tmp_prov <- tempfile("prov_bad_")
  dir.create(tmp_prov)
  on.exit(unlink(tmp_prov, recursive = TRUE), add = TRUE)
  missing_col_csv <- file.path(tmp_prov, "missing.csv")
  writeLines(c("dataset_prefix,upstream_source", "demo,src"), missing_col_csv)
  expect_error(library_provenance(missing_col_csv), "missing column")

  dup_csv <- file.path(tmp_prov, "dup.csv")
  hdr <- paste(
    "dataset_prefix,upstream_source,upstream_version",
    "interim_prefix,verified_against,note",
    sep = ","
  )
  writeLines(c(hdr, "a,s,v,,,", "a,s,v,,,"), dup_csv)
  expect_error(library_provenance(dup_csv), "non-empty and unique")

  no_src_csv <- file.path(tmp_prov, "no_src.csv")
  writeLines(c(hdr, "a,,v,,,"), no_src_csv)
  expect_error(
    library_provenance(no_src_csv),
    "'upstream_source' must be non-empty"
  )

  bad_ver_csv <- file.path(tmp_prov, "bad_ver.csv")
  writeLines(c(hdr, "a,s,v,pre,wrong,"), bad_ver_csv)
  expect_error(
    library_provenance(bad_ver_csv),
    "'verified_against' must be NA or 'prepared_table'"
  )

  no_pre_csv <- file.path(tmp_prov, "no_pre.csv")
  writeLines(c(hdr, "a,s,v,,prepared_table,"), no_pre_csv)
  expect_error(
    library_provenance(no_pre_csv),
    "require 'interim_prefix'"
  )
})

test_that("library_provenance interim prefixes point at committed files", {
  interim_dir <- testthat::test_path("..", "..", "data", "interim", "libraries")
  skip_if_not(dir.exists(interim_dir), "interim data not available")
  prov <- library_provenance()
  prefixes <- prov$interim_prefix[!is.na(prov$interim_prefix)]
  expect_gt(length(prefixes), 0L)
  for (pre in prefixes) {
    files <- c(
      file.path(interim_dir, "spectra", "exp", paste0(pre, "_pos.rds")),
      file.path(interim_dir, "spectra", "exp", paste0(pre, "_neg.rds")),
      file.path(interim_dir, "sop", paste0(pre, "_prepared.tsv.gz"))
    )
    expect_true(all(file.exists(files)), info = pre)
  }
})

test_that("data-raw scripts export from the recorded interim prefixes", {
  data_raw <- testthat::test_path("..", "..", "data-raw")
  skip_if_not(dir.exists(data_raw), "data-raw not available")
  prov <- library_provenance()
  reg <- library_registry()
  scripts <- list.files(data_raw, pattern = "\\.R$", full.names = TRUE)
  code <- vapply(
    scripts,
    function(f) paste(readLines(f, warn = FALSE), collapse = "\n"),
    character(1)
  )
  for (i in which(!is.na(prov$interim_prefix))) {
    id <- reg$id[match(prov$dataset_prefix[[i]], reg$dataset_prefix)]
    pattern <- paste0(
      "export_library_rda\\(\\s*\"",
      id,
      "\",\\s*interim_prefix = \"",
      prov$interim_prefix[[i]],
      "\""
    )
    expect_true(any(grepl(pattern, code, perl = TRUE)), info = id)
  }
})

test_that("library_provenance falls back to the source tree and custom files", {
  src_dir <- tempfile("provenance_fallback_")
  dir.create(file.path(src_dir, "inst", "extdata"), recursive = TRUE)
  on.exit(unlink(src_dir, recursive = TRUE), add = TRUE)
  writeLines(
    c(
      paste(
        "dataset_prefix,upstream_source,upstream_version",
        "interim_prefix,verified_against,note",
        sep = ","
      ),
      "demo,zenodo:999,v1,,,"
    ),
    file.path(src_dir, "inst", "extdata", "provenance.csv")
  )

  custom <- library_provenance(
    file.path(src_dir, "inst", "extdata", "provenance.csv")
  )
  expect_identical(custom$dataset_prefix, "demo")
  expect_true(is.na(custom$interim_prefix))

  expect_error(library_provenance(c("a", "b")), "provenance_file")

  old_wd <- getwd()
  on.exit(setwd(old_wd), add = TRUE)
  setwd(src_dir)
  testthat::local_mocked_bindings(
    system.file = function(...) "",
    .package = "base"
  )
  fallback <- library_provenance()
  expect_identical(fallback$upstream_version, "v1")
})

test_that("data-raw/generate_all.R matches dataset_prefix and skips NA", {
  script_path <- testthat::test_path("..", "..", "data-raw", "generate_all.R")
  skip_if_not(file.exists(script_path), "data-raw/generate_all.R not available")
  script_path <- normalizePath(script_path, mustWork = TRUE)

  work_dir <- tempfile("gen_all_test_")
  dir.create(work_dir)
  on.exit(unlink(work_dir, recursive = TRUE), add = TRUE)
  old_wd <- getwd()
  on.exit(setwd(old_wd), add = TRUE)
  setwd(work_dir)

  calls <- new.env(parent = emptyenv())
  calls$exported <- list()
  calls$msgs <- character()
  testthat::local_mocked_bindings(
    export_library_rda = function(library, interim_prefix = NULL, ...) {
      calls$exported[[library]] <- interim_prefix
      invisible(character(0))
    },
    .package = "SpectRalLibRaRies"
  )

  withCallingHandlers(
    source(script_path, local = new.env(parent = globalenv())),
    message = function(m) {
      calls$msgs <- c(calls$msgs, conditionMessage(m))
      invokeRestart("muffleMessage")
    }
  )

  prov <- library_provenance()
  reg <- library_registry()
  expected_ids <- reg$id[
    match(
      prov$dataset_prefix[!is.na(prov$interim_prefix)],
      reg$dataset_prefix
    )
  ]
  expect_setequal(names(calls$exported), expected_ids)
  expect_false("isdbwikidata" %in% names(calls$exported))
  expect_true(any(grepl("Skipping library.*isdbwikidata", calls$msgs)))
  expect_identical(calls$exported[["gnps"]], "gnps_11566051")
  expect_identical(calls$exported[["massbank"]], "massbank_202510")
})
