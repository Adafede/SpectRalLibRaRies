#' GNPS Spectral Library - Positive Polarity
#'
#' MS/MS metadata and peak list columns from the Global Natural Products Social
#' Molecular Networking (GNPS) database (positive polarity). Shipped spectral
#' tables are stored as raw exported tables; pass `harmonize = TRUE` to
#' [load_spectral_library()] (or call [harmonize_spectra_df()]) to normalize
#' metadata, polarity, and charge.
#'
#' @name gnps_pos
#' @docType data
#' @usage data(gnps_pos)
#' @keywords datasets
#'
#' @format A `data.frame` with 38 columns (one row per spectrum):
#' \describe{
#'   \item{msLevel, rtime, acquisitionNum, scanIndex}{Integer/numeric `Spectra`
#'     scan metadata.}
#'   \item{dataStorage, dataOrigin, centroided, smoothed}{Storage and signal
#'     flags from `Spectra`.}
#'   \item{polarity, precScanNum, precursorMz, precursorIntensity}{Precursor
#'     and polarity fields from `Spectra`.}
#'   \item{precursorCharge, collisionEnergy}{Integer charge and numeric
#'     collision energy from `Spectra`.}
#'   \item{isolationWindowLowerMz, isolationWindowTargetMz,
#'     isolationWindowUpperMz}{Numeric isolation window bounds.}
#'   \item{adduct, collision_energy, compound_id}{Character adduct, collision
#'     energy label, and compound identifier.}
#'   \item{inchi, inchi_no_stereo, name}{Character InChI strings and compound
#'     name.}
#'   \item{precursor_mz}{Numeric precursor m/z.}
#'   \item{spectrum_id, splash, library}{Character spectrum identifier, SPLASH,
#'     and source library name.}
#'   \item{synonyms}{Character vector or list column of synonyms (some upstream
#'     libraries such as MassBank store list entries). Use
#'     `collapse_synonyms = TRUE` with `harmonize = TRUE` in
#'     [load_spectral_library()] or [harmonize_spectra_df()] to collapse list
#'     values to semicolon-delimited character strings (`"; "` separator).}
#'   \item{smiles, inchikey, molecular_formula, exact_mass}{Standardized
#'     structure metadata from `tima`.}
#'   \item{smiles_no_stereo, xlogp}{Flat SMILES and computed XLogP.}
#'   \item{inchikey_connectivity_layer, inchikey_no_stereo}{First 14
#'     characters and stereochemistry-stripped InChIKey.}
#'   \item{mz}{List of numeric m/z vectors.}
#'   \item{intensity}{List of numeric intensity vectors.}
#' }
#'
#' @source \doi{10.5281/zenodo.11566051}
#'
#' @examples
#' \donttest{
#' data(gnps_pos)
#' nrow(gnps_pos)
#' }
NULL

#' GNPS Spectral Library - Negative Polarity
#'
#' MS/MS metadata and peak list columns from the Global Natural
#' Products Social Molecular Networking (GNPS) database (negative polarity).
#'
#' @name gnps_neg
#' @docType data
#' @usage data(gnps_neg)
#' @keywords datasets
#'
#' @format Same 38-column `data.frame` schema as [gnps_pos].
#'
#' @source \doi{10.5281/zenodo.11566051}
#'
#' @examples
#' \donttest{
#' data(gnps_neg)
#' nrow(gnps_neg)
#' }
NULL

#' MassBank Spectral Library - Positive Polarity
#'
#' MS/MS metadata and peak list columns from MassBank (positive
#' polarity).
#'
#' @name massbank_pos
#' @docType data
#' @usage data(massbank_pos)
#' @keywords datasets
#'
#' @format Same 38-column `data.frame` schema as [gnps_pos].
#'
#' @source MassBank database (\doi{10.5281/zenodo.3378723}; GitHub release
#'   `2025.10`).
#'
#' @examples
#' \donttest{
#' data(massbank_pos)
#' nrow(massbank_pos)
#' }
NULL

#' MassBank Spectral Library - Negative Polarity
#'
#' MS/MS metadata and peak list columns from MassBank (negative
#' polarity).
#'
#' @name massbank_neg
#' @docType data
#' @usage data(massbank_neg)
#' @keywords datasets
#'
#' @format Same 38-column `data.frame` schema as [gnps_pos].
#'
#' @source MassBank database (\doi{10.5281/zenodo.3378723}; GitHub release
#'   `2025.10`).
#'
#' @examples
#' \donttest{
#' data(massbank_neg)
#' nrow(massbank_neg)
#' }
NULL

#' Merlin Spectral Library - Positive Polarity
#'
#' MS/MS metadata and peak list columns from the Merlin library
#' (positive polarity).
#'
#' @name merlin_pos
#' @docType data
#' @usage data(merlin_pos)
#' @keywords datasets
#'
#' @format Same 38-column `data.frame` schema as [gnps_pos].
#'
#' @source \doi{10.5281/zenodo.16984129}
#'
#' @examples
#' \donttest{
#' data(merlin_pos)
#' nrow(merlin_pos)
#' }
NULL

#' Merlin Spectral Library - Negative Polarity
#'
#' MS/MS metadata and peak list columns from the Merlin library
#' (negative polarity).
#'
#' @name merlin_neg
#' @docType data
#' @usage data(merlin_neg)
#' @keywords datasets
#'
#' @format Same 38-column `data.frame` schema as [gnps_pos].
#'
#' @source \doi{10.5281/zenodo.16984129}
#'
#' @examples
#' \donttest{
#' data(merlin_neg)
#' nrow(merlin_neg)
#' }
NULL

#' MultiMS2 Spectral Library - Positive Polarity
#'
#' MS/MS metadata and peak list columns from the MultiMS2 library
#' (positive polarity).
#'
#' @name multims2_pos
#' @docType data
#' @usage data(multims2_pos)
#' @keywords datasets
#'
#' @format Same 38-column `data.frame` schema as [gnps_pos].
#'
#' @source \doi{10.5281/zenodo.17417089}
#'
#' @examples
#' \donttest{
#' data(multims2_pos)
#' nrow(multims2_pos)
#' }
NULL

#' MultiMS2 Spectral Library - Negative Polarity
#'
#' MS/MS metadata and peak list columns from the MultiMS2 library
#' (negative polarity).
#'
#' @name multims2_neg
#' @docType data
#' @usage data(multims2_neg)
#' @keywords datasets
#'
#' @format Same 38-column `data.frame` schema as [gnps_pos].
#'
#' @source \doi{10.5281/zenodo.17417089}
#'
#' @examples
#' \donttest{
#' data(multims2_neg)
#' nrow(multims2_neg)
#' }
NULL

#' Enveda-180 Spectral Library - Positive Polarity
#'
#' MS/MS metadata and peak list columns from Enveda-180 (positive
#' polarity).
#'
#' @name enveda180_pos
#' @docType data
#' @usage data(enveda180_pos)
#' @keywords datasets
#'
#' @format Same 38-column `data.frame` schema as [gnps_pos].
#'
#' @source \doi{10.5281/zenodo.21346580}
#'
#' @examples
#' \donttest{
#' data(enveda180_pos)
#' nrow(enveda180_pos)
#' }
NULL

#' Enveda-180 Spectral Library - Negative Polarity
#'
#' MS/MS metadata and peak list columns from Enveda-180 (negative
#' polarity).
#'
#' @name enveda180_neg
#' @docType data
#' @usage data(enveda180_neg)
#' @keywords datasets
#'
#' @format Same 38-column `data.frame` schema as [gnps_pos].
#'
#' @source \doi{10.5281/zenodo.21346580}
#'
#' @examples
#' \donttest{
#' data(enveda180_neg)
#' nrow(enveda180_neg)
#' }
NULL

#' ISDB NormanSusDat Spectral Library - Positive Polarity
#'
#' MS/MS metadata and peak list columns from ISDB NormanSusDat
#' (positive polarity).
#'
#' @name isdbnormansusdat_pos
#' @docType data
#' @usage data(isdbnormansusdat_pos)
#' @keywords datasets
#'
#' @format Same 38-column `data.frame` schema as [gnps_pos].
#'
#' @source \doi{10.5281/zenodo.14854025}
#'
#' @examples
#' \donttest{
#' data(isdbnormansusdat_pos)
#' nrow(isdbnormansusdat_pos)
#' }
NULL

#' ISDB NormanSusDat Spectral Library - Negative Polarity
#'
#' MS/MS metadata and peak list columns from ISDB NormanSusDat
#' (negative polarity).
#'
#' @name isdbnormansusdat_neg
#' @docType data
#' @usage data(isdbnormansusdat_neg)
#' @keywords datasets
#'
#' @format Same 38-column `data.frame` schema as [gnps_pos].
#'
#' @source \doi{10.5281/zenodo.14854025}
#'
#' @examples
#' \donttest{
#' data(isdbnormansusdat_neg)
#' nrow(isdbnormansusdat_neg)
#' }
NULL

#' ISDB Wikidata Spectral Library - Positive Polarity
#'
#' MS/MS metadata and peak list columns from ISDB Wikidata (positive
#' polarity).
#'
#' @name isdbwikidata_pos
#' @docType data
#' @usage data(isdbwikidata_pos)
#' @keywords datasets
#'
#' @format Same 38-column `data.frame` schema as [gnps_pos].
#'
#' @source Concept DOI \doi{10.5281/zenodo.5607185} (resolves to the latest
#'   record; the specific record used for the shipped dataset is not recorded).
#'
#' @examples
#' \donttest{
#' data(isdbwikidata_pos)
#' nrow(isdbwikidata_pos)
#' }
NULL

#' ISDB Wikidata Spectral Library - Negative Polarity
#'
#' MS/MS metadata and peak list columns from ISDB Wikidata (negative
#' polarity).
#'
#' @name isdbwikidata_neg
#' @docType data
#' @usage data(isdbwikidata_neg)
#' @keywords datasets
#'
#' @format Same 38-column `data.frame` schema as [gnps_pos].
#'
#' @source Concept DOI \doi{10.5281/zenodo.5607185} (resolves to the latest
#'   record; the specific record used for the shipped dataset is not recorded).
#'
#' @examples
#' \donttest{
#' data(isdbwikidata_neg)
#' nrow(isdbwikidata_neg)
#' }
NULL

#' GNPS Prepared Structure Table
#'
#' Distinct chemical structure table extracted from GNPS during library
#' preparation for structure-organism pair (SOP) workflows.
#'
#' @name gnps_prepared
#' @docType data
#' @usage data(gnps_prepared)
#' @keywords datasets
#'
#' @format A `data.frame` with 3 columns:
#' \describe{
#'   \item{structure_smiles}{Character. Standardized SMILES.}
#'   \item{structure_smiles_no_stereo}{Character. Flat SMILES.}
#'   \item{organism_name}{Logical or character. Organism name (`NA` when
#'     unassigned).}
#' }
#'
#' @source \doi{10.5281/zenodo.11566051}
#'
#' @examples
#' \donttest{
#' data(gnps_prepared)
#' head(gnps_prepared)
#' }
NULL

#' MassBank Prepared Structure Table
#'
#' Distinct chemical structure table extracted from MassBank during library
#' preparation.
#'
#' @name massbank_prepared
#' @docType data
#' @usage data(massbank_prepared)
#' @keywords datasets
#'
#' @format Same 3-column `data.frame` schema as [gnps_prepared].
#'
#' @source MassBank database (\doi{10.5281/zenodo.3378723}; GitHub release
#'   `2025.10`).
#'
#' @examples
#' \donttest{
#' data(massbank_prepared)
#' head(massbank_prepared)
#' }
NULL

#' Merlin Prepared Structure Table
#'
#' Distinct chemical structure table extracted from Merlin during library
#' preparation.
#'
#' @name merlin_prepared
#' @docType data
#' @usage data(merlin_prepared)
#' @keywords datasets
#'
#' @format Same 3-column `data.frame` schema as [gnps_prepared].
#'
#' @source \doi{10.5281/zenodo.16984129}
#'
#' @examples
#' \donttest{
#' data(merlin_prepared)
#' head(merlin_prepared)
#' }
NULL

#' MultiMS2 Prepared Structure Table
#'
#' Distinct chemical structure table extracted from MultiMS2 during library
#' preparation.
#'
#' @name multims2_prepared
#' @docType data
#' @usage data(multims2_prepared)
#' @keywords datasets
#'
#' @format Same 3-column `data.frame` schema as [gnps_prepared].
#'
#' @source \doi{10.5281/zenodo.17417089}
#'
#' @examples
#' data(multims2_prepared)
#' head(multims2_prepared)
NULL

#' Enveda-180 Prepared Structure Table
#'
#' Distinct chemical structure table extracted from Enveda-180 during library
#' preparation.
#'
#' @name enveda180_prepared
#' @docType data
#' @usage data(enveda180_prepared)
#' @keywords datasets
#'
#' @format Same 3-column `data.frame` schema as [gnps_prepared].
#'
#' @source \doi{10.5281/zenodo.21346580}
#'
#' @examples
#' \donttest{
#' data(enveda180_prepared)
#' head(enveda180_prepared)
#' }
NULL

#' ISDB NormanSusDat Prepared Structure Table
#'
#' Distinct chemical structure table extracted from ISDB NormanSusDat during
#' library preparation.
#'
#' @name isdbnormansusdat_prepared
#' @docType data
#' @usage data(isdbnormansusdat_prepared)
#' @keywords datasets
#'
#' @format Same 3-column `data.frame` schema as [gnps_prepared].
#'
#' @source \doi{10.5281/zenodo.14854025}
#'
#' @examples
#' \donttest{
#' data(isdbnormansusdat_prepared)
#' head(isdbnormansusdat_prepared)
#' }
NULL

#' ISDB Wikidata Prepared Structure Table
#'
#' Distinct chemical structure table extracted from ISDB Wikidata during
#' library preparation.
#'
#' @name isdbwikidata_prepared
#' @docType data
#' @usage data(isdbwikidata_prepared)
#' @keywords datasets
#'
#' @format Same 3-column `data.frame` schema as [gnps_prepared].
#'
#' @source Concept DOI \doi{10.5281/zenodo.5607185} (resolves to the latest
#'   record; the specific record used for the shipped dataset is not recorded).
#'
#' @examples
#' \donttest{
#' data(isdbwikidata_prepared)
#' head(isdbwikidata_prepared)
#' }
NULL
