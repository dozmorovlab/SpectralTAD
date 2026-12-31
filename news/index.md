# Changelog

## SpectralTAD 1.31.2 (2026-12-30)

- Update the package website, README and vignette, fix outdated links
  and examples
- Convert NEWS to NEWS.md

## SpectralTAD 1.31.1 (2026-12-30)

### Changes that affect results

- Default `window_size` is now “auto”, the number of bins in the maximum
  TAD size of 2Mb, as described in the paper and documentation. It was
  25 bins at any resolution. Use `window_size = 25` for the previous
  first-level behavior
- `qual_filter = TRUE` now also works when `z_clust = TRUE` and for
  sub-TADs, where it was silently ignored
- Sub-TAD detection uses the user’s `gap_threshold` and `eigenvalues`,
  and the whole TAD instead of a window
- GRanges output has 1-based start coordinates, so that adjacent TADs do
  not overlap

### Bug fixes

- Select the largest eigenvalues instead of the largest in magnitude, as
  before the removal of PRIMME
- Fix “‘x’ must be an array of at least two dimensions” when one TAD, or
  TADs of the same size, are separable
- Fix bins being skipped when the last TAD in a window has unmapped
  regions
- `SpectralTAD_Par` uses `gap_threshold` and `resolution`, which were
  ignored
- Fix `qual_filter = TRUE` for matrices with bin names in scientific
  notation
- Accept tibbles, n x n data frames and sparse matrices from the Matrix
  package
- Give informative errors for invalid `levels` and missing bin names
- Assign a color to TADs at any level in bedpe output
- Restore the user’s `scipen` option

### Maintenance

- Remove the HiCcompare dependency, now only suggested for the vignette
- Add tests, correct the documentation of `qual_filter` and `z_clust`

## SpectralTAD 1.29.2 (2026-07-19)

- Remove unavailable PRIMME dependency

## SpectralTAD 1.29.1 (2026-07-15)

- Soften PRIMME dependency

## SpectralTAD 1.16.1 (2023-07-04)

- Adjust installation url

## SpectralTAD 1.15.3 (2023-03-07)

- This version is 1.14.1 in RELEASE_3_16
- SpectralTAD fixed by Kellen: “There was something in the code designed
  to expand the window if no TADs were detected but it was not working
  properly. No idea why it just started now.”
- Change example for
  `SpectralTAD_Par(mat_list, chr= chr, labels = labels, cores = 2)`
- Update authors, make DESCRIPTION current

## SpectralTAD 1.11.0 (2022-04-21)

- Match NEWS and DESCRIPTION versioning

## SpectralTAD 1.7.1 (2020-11-22)

- Fix bedpe output for Juicebox

## SpectralTAD 1.5.1 (2020-09-29)

- Make
  [`dplyr::lag`](https://dplyr.tidyverse.org/reference/lead-lag.html)
  explicit in `SpectralTAD`
- Make `window_size` explicit in `SpectralTAD_Par`, `bplapply`
- Track NEWS
- Add CITATION
- Make the vignette to conform with new knitr requirements
- Add `@usage data(rao_chr20_25_rep)`
- Add `@importFrom utils write.table`
- Add URLs to DESCRIPTION

## SpectralTAD 1.2.1 (2019-09-12)

- Release version for Bioconductor
