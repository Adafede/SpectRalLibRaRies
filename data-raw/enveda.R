# Rebuilds the shipped data/enveda180_*.rda from the committed interim build
# recorded in inst/extdata/provenance.csv (see library_provenance()).
# Because unversioned enveda180 interim files already exist locally,
# prepare_spectral_library("enveda180") skips regeneration with status "cached"
# until those files are moved aside or a new versioned prefix is configured.
SpectRalLibRaRies::export_library_rda(
  "enveda180",
  interim_prefix = "enveda180"
)
