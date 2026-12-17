# Rebuilds the shipped data/merlin_*.rda from the committed interim build
# recorded in inst/extdata/provenance.csv (see library_provenance()).
# To refresh from upstream instead, call prepare_spectral_library("merlin")
# first: it writes new unversioned interim files, which then need a new
# versioned prefix and a new provenance row.
SpectRalLibRaRies::export_library_rda(
  "merlin",
  interim_prefix = "merlin_16984129"
)
