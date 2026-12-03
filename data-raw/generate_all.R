start_time <- Sys.time()
reg <- SpectRalLibRaRies::library_registry()
state <- new.env(parent = emptyenv())
state$generated <- character()
state$failed <- character()
state$errors <- character()

for (lib_id in reg$id) {
  message("Generating library: ", lib_id)
  tryCatch(
    {
      SpectRalLibRaRies::prepare_spectral_library(lib_id)
      SpectRalLibRaRies::export_library_rda(lib_id)
      state$generated <- c(state$generated, lib_id)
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
  tools::add_datalist(".", force = TRUE)
  message("Updated data/datalist.")
}
