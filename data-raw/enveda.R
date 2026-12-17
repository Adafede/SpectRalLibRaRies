# Rebuilds the shipped data/enveda180_*.rda from the committed interim build
# recorded in inst/extdata/provenance.csv (see library_provenance()).
# To refresh from upstream instead, call prepare_spectral_library("enveda180")
# first: it writes new unversioned interim files, which then need a new
# versioned prefix and a new provenance row.
SpectRalLibRaRies::export_library_rda(
  "enveda180",
  interim_prefix = "enveda180"
)
