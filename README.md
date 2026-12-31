

<!-- README.md is generated from README.qmd. Please edit that file -->

# SpectRalLibRaRies

<!-- badges: start -->

[![Lifecycle:
experimental](https://img.shields.io/badge/lifecycle-experimental-orange.svg)](https://lifecycle.r-lib.org/articles/stages.html#experimental)
<!-- badges: end -->

`SpectRalLibRaRies` distributes harmonized MS/MS spectral libraries from
seven public databases as portable base `data.frame` objects compatible
with the *Spectra* package (`RforMassSpectrometry`).

Related repositories:
<https://github.com/taxonomicallyinformedannotation/tima-isdb-pos> and
<https://github.com/taxonomicallyinformedannotation/tima-isdb-neg>.

## Installation

Shipped `.rda` datasets (~2.8 GB compressed) are stored using Git LFS.
When cloning from source, install Git LFS and initialize it
(`git lfs install`) before fetching the repository, then install the R
package:

``` r
remotes::install_github("Adafede/SpectRalLibRaRies")
```

## Quick Start

``` r
library(SpectRalLibRaRies)

sp <- load_spectral_library(
  "multims2",
  polarity = "neg",
  as = "Spectra",
  harmonize = TRUE
)
prep <- load_prepared_structures("multims2")
```

## Shipped Datasets and Helpers

Each library listed in `library_registry()` is provided in three
datasets:

- `<prefix>_pos`: positive-polarity MS/MS spectra (38 columns, with `mz`
  and `intensity` list columns; `synonyms` may be a list column in raw
  datasets)
- `<prefix>_neg`: negative-polarity MS/MS spectra (38 columns, with `mz`
  and `intensity` list columns; `synonyms` may be a list column in raw
  datasets)
- `<prefix>_prepared`: distinct standardized structures (3 columns:
  `structure_smiles`, `structure_smiles_no_stereo`, `organism_name`)

Shipped spectral datasets are loaded without harmonization by default
(`load_spectral_library()` keeps `harmonize = FALSE`,
`validate = FALSE`, and `collapse_synonyms = FALSE`). Pass
`harmonize = TRUE` to normalize metadata, polarity, and charge, and
`collapse_synonyms = TRUE` to collapse list-column `synonyms` into
semicolon-delimited strings. Note that the ISDB-Wikidata DOI
(`10.5281/zenodo.5607185`) is a concept DOI; the specific record used
for the shipped dataset is not recorded.

Supported prefixes: `enveda180`, `gnps`, `massbank`, `merlin`,
`multims2`, `isdbnormansusdat`, and `isdbwikidata`.

## Downloadable `.tlib` Cache for `tima-rs`

Versioned binary library caches for
[`tima-rs`](https://github.com/zamboni-lab/tima-rs) (no R runtime
required) are published on the [`tlib-v1` GitHub
Release](https://github.com/Adafede/SpectRalLibRaRies/releases/tag/tlib-v1):

- Full cache (`~3.0 GB`, `TSPC0001` `zlib`): `sop.tlib` (1,783,286
  structures / 1,277,349 keys / 36,760 Open Tree of Life organisms),
  `spectra_pos.tlib` (2,826,908 spectra / 159,001,948 peaks),
  `spectra_neg.tlib` (1,478,744 spectra / 86,286,517 peaks),
  `xrefs.tsv.gz`, `ott_cache.tsv.gz`, and `manifest.json` (with SHA-256
  digests).
- Compact browser/CI preset (`44 MB`): `subset-5plants-tlib.tar.gz`
  (genus-scoped subset for the 5-plant TIMA example).

Core helper functions:

- `load_spectral_library()` / `load_prepared_structures()`: load shipped
  polarity libraries (as `data.frame` or `Spectra`, with optional
  harmonization and validation) and prepared structure tables
- `df_to_spectra()` / `spectra_to_df()`: convert between portable
  `data.frame` tables and `Spectra` objects (`MsBackendMemory`)
- `validate_spectra_df()` / `harmonize_spectra_df()`: validate
  peak/metadata invariants and normalize metadata fields
- `library_registry()` / `read_library_paths()`: inspect supported
  libraries and upstream source configuration (`inst/paths.yaml`)
- `library_provenance()`: upstream version and interim build behind each
  shipped dataset (`inst/extdata/provenance.csv`)
- `prepare_spectral_library()` / `export_library_rda()`: download,
  prepare via `tima`, and export `.rda` datasets

## Main Citations

- The *RforMassSpectrometry* packages suite:
  <https://doi.org/10.3390/metabo12020173>
- Enveda-180: <https://doi.org/10.5281/zenodo.21346580>,
  <https://doi.org/10.26434/chemrxiv.15004319/v1>
- GNPS: <https://doi.org/10.5281/zenodo.11566051>,
  <https://doi.org/10.1038/nbt.3597>
- MassBank: <https://doi.org/10.5281/zenodo.3378723>,
  <https://doi.org/10.1093/nar/gkaf1193>
- Merlin: <https://doi.org/10.5281/zenodo.16984129>,
  <https://doi.org/10.1038/s41592-025-02813-0>
- MultiMS2: <https://doi.org/10.5281/zenodo.17417089>,
  <https://doi.org/10.1093/gigascience/giag069>
- ISDB-NormanSusDat: <https://doi.org/10.5281/zenodo.14854025>,
  <https://doi.org/10.1007/s00216-025-06034-4>
- ISDB-Wikidata: <https://doi.org/10.5281/zenodo.5607185>,
  <https://doi.org/10.5281/zenodo.14887271>

## Additional software credits

| Package | Version | Citation |
|:---|:---|:---|
| base | 4.6.2 | R Core Team (2026) |
| BiocManager | 1.30.27 | Morgan and Ramos (2025) |
| BiocVersion | 3.23.1 | Morgan (2025) |
| knitr | 1.52 | Xie (2014); Xie (2015); Xie (2026) |
| logger | 0.4.3 | Daróczi and Wickham (2026) |
| rmarkdown | 2.32 | Xie et al. (2018); Xie et al. (2020); Allaire et al. (2026) |
| Spectra | 1.22.2 | Rainer et al. (2022) |
| testthat | 3.3.2 | Wickham (2011) |
| tima | 2.13.0.9000 | Rutz et al. (2019); Rutz and Allard (2026) |
| yaml | 2.3.12 | Stephens and Simonov (2025) |

<div id="refs" class="references csl-bib-body hanging-indent">

<div id="ref-rmarkdown2026" class="csl-entry">

Allaire, JJ, Yihui Xie, Christophe Dervieux, et al. 2026.
*<span class="nocase">rmarkdown</span>: Dynamic Documents for r*.
<https://github.com/rstudio/rmarkdown>.

</div>

<div id="ref-logger" class="csl-entry">

Daróczi, Gergely, and Hadley Wickham. 2026.
*<span class="nocase">logger</span>: A Lightweight, Modern and Flexible
Logging Utility*. <https://doi.org/10.32614/CRAN.package.logger>.

</div>

<div id="ref-BiocVersion" class="csl-entry">

Morgan, Martin. 2025. *BiocVersion: Set the Appropriate Version of
Bioconductor Packages*.

</div>

<div id="ref-BiocManager" class="csl-entry">

Morgan, Martin, and Marcel Ramos. 2025. *BiocManager: Access the
Bioconductor Project Package Repository*.
<https://doi.org/10.32614/CRAN.package.BiocManager>.

</div>

<div id="ref-base" class="csl-entry">

R Core Team. 2026. *R: A Language and Environment for Statistical
Computing*. R Foundation for Statistical Computing.
<https://doi.org/10.32614/R.manuals>.

</div>

<div id="ref-Spectra" class="csl-entry">

Rainer, Johannes, Andrea Vicini, Liesa Salzer, et al. 2022. “A Modular
and Expandable Ecosystem for Metabolomics Data Annotation in r.”
*Metabolites* 12: 173. <https://doi.org/10.3390/metabo12020173>.

</div>

<div id="ref-tima2026" class="csl-entry">

Rutz, Adriano, and Pierre-Marie Allard. 2026.
*<span class="nocase">tima</span>: Taxonomically Informed Metabolite
Annotation*. <https://doi.org/10.5281/zenodo.5797920>.

</div>

<div id="ref-tima2019" class="csl-entry">

Rutz, Adriano, Miwa Dounoue-Kubo, Simon Ollivier, et al. 2019.
“Taxonomically Informed Scoring Enhances Confidence in Natural Products
Annotation.” *Frontiers in Plant Science* 10.
<https://doi.org/10.3389/FPLS.2019.01329>.

</div>

<div id="ref-yaml" class="csl-entry">

Stephens, Jeremy, and Kirill Simonov. 2025.
*<span class="nocase">yaml</span>: Methods to Convert r Data to YAML and
Back*. <https://doi.org/10.32614/CRAN.package.yaml>.

</div>

<div id="ref-testthat" class="csl-entry">

Wickham, Hadley. 2011. “<span class="nocase">testthat</span>: Get
Started with Testing.” *The R Journal* 3: 5–10.
<https://journal.r-project.org/articles/RJ-2011-002/>.

</div>

<div id="ref-knitr2014" class="csl-entry">

Xie, Yihui. 2014. “<span class="nocase">knitr</span>: A Comprehensive
Tool for Reproducible Research in R.” In *Implementing Reproducible
Computational Research*, edited by Victoria Stodden, Friedrich Leisch,
and Roger D. Peng. Chapman; Hall/CRC.

</div>

<div id="ref-knitr2015" class="csl-entry">

Xie, Yihui. 2015. *Dynamic Documents with R and Knitr*. 2nd ed. Chapman;
Hall/CRC. <https://yihui.org/knitr/>.

</div>

<div id="ref-knitr2026" class="csl-entry">

Xie, Yihui. 2026. *<span class="nocase">knitr</span>: A General-Purpose
Package for Dynamic Report Generation in R*. <https://yihui.org/knitr/>.

</div>

<div id="ref-rmarkdown2018" class="csl-entry">

Xie, Yihui, J. J. Allaire, and Garrett Grolemund. 2018. *R Markdown: The
Definitive Guide*. Chapman; Hall/CRC.
<https://pkg.yihui.org/rmarkdown-book/>.

</div>

<div id="ref-rmarkdown2020" class="csl-entry">

Xie, Yihui, Christophe Dervieux, and Emily Riederer. 2020. *R Markdown
Cookbook*. Chapman; Hall/CRC.
<https://pkg.yihui.org/rmarkdown-cookbook/>.

</div>

</div>
