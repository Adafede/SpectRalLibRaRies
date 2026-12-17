# Rebuilds the shipped data/isdbnormansusdat_*.rda from the committed interim
# build recorded in inst/extdata/provenance.csv (see library_provenance()).
# To refresh from upstream instead, call
# prepare_spectral_library("isdbnormansusdat") first: it writes new
# unversioned interim files, which then need a new versioned prefix and a
# new provenance row.
SpectRalLibRaRies::export_library_rda(
  "isdbnormansusdat",
  interim_prefix = "isdbnormansusdat_14854025"
)
