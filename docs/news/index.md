# Changelog

## gDRtestData 1.13.5 - 2026-12-08

- fix
  [`generate_response_data()`](https://gdrplatform.github.io/gDRtestData/reference/generate_response_data.md)
  to compute the effect of drug 2 and drug 3 at their own concentration
- add
  [`generate_drug_params()`](https://gdrplatform.github.io/gDRtestData/reference/generate_drug_params.md)
  and the `params` argument of
  [`generate_response_data()`](https://gdrplatform.github.io/gDRtestData/reference/generate_response_data.md)
  to share drug parameters
- update the eight combination reference datasets, in which drug 2 had
  no effect of its own

## gDRtestData 1.13.4 - 2026-12-01

- remove the unused Dockerfile, which wrote a GitHub token into an image
  layer

## gDRtestData 1.13.3 - 2026-11-25

- update seven reference datasets for the `fit_id` and `fit_message`
  columns of the fits in gDRutils 1.13.4
- update `combo_triple` too: it also changes for a reason unrelated to
  `fit_id` (an older file)

## gDRtestData 1.13.2 - 2026-11-25

- remove the drug annotations of the chemical genomics workshop dataset
  from `inst/annotation_data`

## gDRtestData 1.13.1 - 2026-11-24

- synchronize Bioconductor and GitHub versioning

## gDRtestData 1.11.14 - 2026-11-22

- update the single-agent reference datasets: a constant fit reports
  `x_0` as the mean response (gDRutils 1.11.27)

## gDRtestData 1.11.13 - 2026-11-17

- add the resistant NCI-H23 and NCI-H358 cell lines to the cell line
  annotations

## gDRtestData 1.11.12 - 2026-10-24

- update the reference datasets to the fit types and p-values of
  gDRutils 1.11.22

## gDRtestData 1.11.11 - 2026-10-20

- update the combination reference datasets to the current gDRcore,
  which restores CIScore and the single-agent arm fit

## gDRtestData 1.11.10 - 2026-10-08

- update authors data

## gDRtestData 1.11.9 - 2026-10-01

- add drug and cell line annotations for a workshop dataset
- use the Gnumber as the drug name for undisclosed compounds

## gDRtestData 1.11.8 - 2026-09-17

- update reference datasets so that constant fits carry the corrected
  xc50 sign

## gDRtestData 1.11.7 - 2026-07-07

- update documentation for PRISM dataset

## gDRtestData 1.11.6 - 2026-06-22

- add PRISM public dataset

## gDRtestData 1.11.5 - 2026-06-09

- add workshop drug and cell line annotations

## gDRtestData 1.11.4 - 2026-06-02

- add PRISM public dataset

## gDRtestData 1.11.3 - 2026-06-01

- add public data from DepMap Portal

## gDRtestData 1.11.2 - 2026-05-18

- apply updated gDRstyle rules

## gDRtestData 1.11.1 - 2026-04-29

- synchronize Bioconductor and GitHub versioning

## gDRtestData 1.9.2 - 2026-04-13

- migrate test data files from `.qs` to `.qs2` format

## gDRtestData 1.9.1 - 2025-10-30

- synchronize Bioconductor and GitHub versioning

## gDRtestData 1.7.3 - 2025-08-12

- fix usage of `ifelse`

## gDRtestData 1.7.2 - 2025-07-29

- update test data

## gDRtestData 1.7.1 - 2025-04-16

- synchronize Bioconductor and GitHub versioning

## gDRtestData 1.5.1 - 2024-11-05

- synchronize Bioconductor and GitHub versioning

## gDRtestData 1.3.3 - 2024-10-24

- update annotation cols

## gDRtestData 1.3.2 - 2024-07-09

- reprocess datasets as per new columns added into Metrics assay

## gDRtestData 1.3.1 - 2024-05-27

- synchronize Bioconductor and GitHub versioning

## gDRtestData 1.1.11 - 2024-05-08

- fix typo

## gDRtestData 1.1.10 - 2024-02-28

- remove redundant annotation files

## gDRtestData 1.1.9 - 2024-02-26

- improve pkgdown site
  - improved references
  - valid NEWS.md

## gDRtestData 1.1.8 - 2024-02-14

- make documentation compatible with pkdgdown

## gDRtestData 1.1.7 - 2024-02-07

- update test data as per new combo model

## gDRtestData 1.1.6 - 2024-02-01

- standardize full response data functions

## gDRtestData 1.1.5 - 2024-01-30

- update package vignette

## gDRtestData 1.1.4 - 2024-01-22

- update testdata

## gDRtestData 1.1.3 - 2024-01-22

- add new description fields

## gDRtestData 1.1.2 - 2024-01-04

- update duplicated functions

## gDRtestData 1.1.1 - 2023-11-22

- sync master with devel branch

## gDRtestData 1.1.0 - 2023-10-24

- release Bioc 3.18

## gDRtestData 1.0.0 - 2023-10-24

- prerelease Bioc 3.18

## gDRtestData 0.99.21 - 2023-09-18

- adjust NEWS to Bioc format

## gDRtestData 0.99.20 - 2023-09-04

- update testdata

## gDRtestData 0.99.19 - 2023-06-23

- add BiocStyle to dependency

## gDRtestData 0.99.18 - 2023-06-22

- replace rds files with qs

## gDRtestData 0.99.17 - 2023-06-15

- switch from merge to \[\[

## gDRtestData 0.99.16 - 2023-05-29

- update datasets

## gDRtestData 0.99.15 - 2023-05-24

- format the vignette with BiocStyle

## gDRtestData 0.99.14 - 2023-05-15

- fix related with data.table

## gDRtestData 0.99.13 - 2023-05-15

- update testdata as per changes in excess assays

## gDRtestData 0.99.12 - 2023-05-11

- update testdata as per new data model

## gDRtestData 0.99.11 - 2023-04-25

- change data.frame to data.table

## gDRtestData 0.99.10 - 2023-04-24

- remove redundant files

## gDRtestData 0.99.9 - 2023-04-20

- fix warning in Bioc check

## gDRtestData 0.99.8 - 2023-04-20

- switch to OSI license

## gDRtestData 0.99.7 - 2023-04-19

- update testdata

## gDRtestData 0.99.6 - 2023-04-18

- move wrappers to gDRcore

## gDRtestData 0.99.5 - 2023-04-17

- update packages version

## gDRtestData 0.99.4 - 2023-04-17

- add R 4.2 as a dependency

## gDRtestData 0.99.3 - 2023-04-14

- update testdata

## gDRtestData 0.99.2 - 2023-04-13

- improve documentation - Bioc compatibility

## gDRtestData 0.99.1 - 2023-04-07

- update maintainer

## gDRtestData 0.99.0 - 2023-03-31

- preparing package for Bioc submission
- fix examples
