# Set SPECTRAL_LIBRARIES_REFRESH=true to re-download from upstream instead of
# rebuilding shipped .rda files from the recorded provenance prefixes.
refresh <- identical(
  tolower(Sys.getenv("SPECTRAL_LIBRARIES_REFRESH", "false")),
  "true"
)
start_time <- Sys.time()
reg <- SpectRalLibRaRies::library_registry()
prov <- SpectRalLibRaRies::library_provenance()
state <- new.env(parent = emptyenv())
state$generated <- character()
state$skipped <- character()
state$failed <- character()
state$errors <- character()

for (i in seq_len(nrow(reg))) {
  lib_id <- reg$id[[i]]
  ds_prefix <- reg$dataset_prefix[[i]]
  message("Generating library: ", lib_id)
  tryCatch(
    {
      if (refresh) {
        SpectRalLibRaRies::prepare_spectral_library(lib_id, log_file = "auto")
        SpectRalLibRaRies::export_library_rda(lib_id)
        state$generated <- c(state$generated, lib_id)
      } else {
        prefix <- prov$interim_prefix[match(ds_prefix, prov$dataset_prefix)]
        if (is.na(prefix)) {
          message("Skipping library without committed interim build: ", lib_id)
          state$skipped <- c(state$skipped, lib_id)
        } else {
          SpectRalLibRaRies::export_library_rda(lib_id, interim_prefix = prefix)
          state$generated <- c(state$generated, lib_id)
        }
      }
    },
    error = function(e) {
      msg <- conditionMessage(e)
      warning("Failed in ", lib_id, ": ", msg, call. = FALSE)
      state$failed <- c(state$failed, lib_id)
      state$errors <- c(state$errors, paste0(lib_id, ": ", msg))
    }
  )
}

elapsed <- format(difftime(Sys.time(), start_time))
message(
  "Finished in ",
  elapsed,
  " | succeeded: ",
  length(state$generated),
  " | skipped: ",
  length(state$skipped),
  " | failed: ",
  length(state$failed)
)

rda_files <- sort(list.files("data", pattern = "\\.rda$", full.names = TRUE))
if (length(rda_files) > 0L) {
  sizes <- vapply(
    rda_files,
    function(f) {
      format(structure(file.size(f), class = "object_size"), units = "auto")
    },
    character(1)
  )
  message(paste0(
    "  - ",
    basename(rda_files),
    " (",
    sizes,
    ")",
    collapse = "\n"
  ))
}

if (length(state$failed) > 0L) {
  stop(
    "Library generation failed for: ",
    paste(state$errors, collapse = "; "),
    call. = FALSE
  )
}

if (length(rda_files) > 0L) {
  writeLines(
    sort(sub("\\.rda$", "", basename(rda_files))),
    file.path("data", "datalist")
  )
  message("Updated data/datalist.")
}
