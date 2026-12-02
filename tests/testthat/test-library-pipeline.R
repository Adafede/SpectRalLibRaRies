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
})

test_that("read_library_paths validates path and YAML structure", {
  expect_error(read_library_paths("/nonexistent/paths.yaml"), "does not exist")

  bad_yaml <- tempfile(fileext = ".yaml")
  on.exit(unlink(bad_yaml), add = TRUE)
  writeLines("other_key:\n  foo: bar", bad_yaml)
  expect_error(read_library_paths(bad_yaml), "urls")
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

  out_path <- decompress_fn(gz_path)
  expect_true(file.exists(out_path))
  expect_identical(readLines(out_path), payload)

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

  exdir <- file.path(tmp_dir, "out")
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
  expect_error(
    read_tsv_fn(file.path(tmp_dir, "missing.tsv.gz")),
    "does not exist"
  )
})

test_that("export_library_rda validates inputs and writes RDA files", {
  tmp_root <- tempfile("export_test_")
  exp_dir <- file.path(tmp_root, "interim", "spectra", "exp")
  sop_dir <- file.path(tmp_root, "interim", "sop")
  out_dir <- file.path(tmp_root, "out")
  dir.create(exp_dir, recursive = TRUE)
  dir.create(sop_dir, recursive = TRUE)
  on.exit(unlink(tmp_root, recursive = TRUE), add = TRUE)

  make_pol_df <- function(pol_charge, adduct_str) {
    d <- data.frame(
      compound_id = "C1",
      name = "Test",
      precursor_mz = 150.05,
      adduct = adduct_str,
      inchikey = "RYYVLZVUVIJVGH-UHFFFAOYSA-N",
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
  expect_identical(env_check$multims2_pos$collision_energy, "20 V")
  expect_identical(env_check$multims2_neg$polarity, 0L)
  expect_identical(class(env_check$multims2_prepared), "data.frame")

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
    "compress"
  )
})

test_that("prepare_spectral_library validates arguments upfront", {
  expect_error(prepare_spectral_library("unknown_lib"), "Unknown library")
  expect_error(
    prepare_spectral_library("multims2", source_dir = ""),
    "source_dir"
  )
  expect_error(
    prepare_spectral_library(
      "multims2",
      paths_file = "/nonexistent/paths.yaml"
    ),
    "does not exist"
  )
})
