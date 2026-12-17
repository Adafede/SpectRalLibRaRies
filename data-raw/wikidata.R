# No interim build is committed for ISDB-Wikidata and the upstream record used
# for the shipped data/isdbwikidata_*.rda is not recorded (see
# library_provenance()). Running this downloads and prepares the current
# upstream release.
SpectRalLibRaRies::prepare_spectral_library("isdbwikidata")
SpectRalLibRaRies::export_library_rda("isdbwikidata")
