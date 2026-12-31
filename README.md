# SpectralTAD

<!-- badges: start -->
[![BioC release](https://bioconductor.org/shields/build/release/bioc/SpectralTAD.svg)](https://bioconductor.org/checkResults/release/bioc-LATEST/SpectralTAD)
[![BioC devel](https://bioconductor.org/shields/build/devel/bioc/SpectralTAD.svg)](https://bioconductor.org/checkResults/devel/bioc-LATEST/SpectralTAD)
[![Lifecycle: stable](https://img.shields.io/badge/lifecycle-stable-brightgreen.svg)](https://lifecycle.r-lib.org/articles/stages.html#stable)
<!-- badges: end -->

`SpectralTAD` is a TAD caller that uses a modified form of spectral clustering 
to quickly identify hierarchical topologically associating domains (TADs). 
Users input a contact matrix and receive the coordinates of TADs and their levels
in a hierarchy, in [BED](https://genome.ucsc.edu/FAQ/FAQformat.html#format1) format.
The Level 1 TADs are generally large, well-defined, while the subsequent levels
are less well-pronounced yet sufficiently distinct to be recognized as TADs.

The two main functions are `SpectralTAD()` and `SpectralTAD_Par()`. 
`SpectralTAD()` is a function for calling TADs. `SpectralTAD_Par()` 
is the parallelized version for multiple contact matrices. See the
[vignette](https://dozmorovlab.github.io/SpectralTAD/articles/SpectralTAD.html)
for details, or run `browseVignettes("SpectralTAD")`.

## Installation

Install the release version from [Bioconductor](https://bioconductor.org/packages/SpectralTAD):

```r
if (!requireNamespace("BiocManager", quietly = TRUE))
    install.packages("BiocManager")
BiocManager::install("SpectralTAD")
```

Or the development version from GitHub:

```r
BiocManager::install("dozmorovlab/SpectralTAD")
```

See the [changelog](https://dozmorovlab.github.io/SpectralTAD/news/) for the
differences between versions.

## Input

There are three types of input accepted:

1. n x n contact matrices, with bin start coordinates as column names
2. n x (n+3) contact matrices, with chromosome, start and end in the first three columns
3. 3-column sparse contact matrices

These formats, and working with .hic, .cool and HiC-Pro files, are explained in the
[vignette](https://dozmorovlab.github.io/SpectralTAD/articles/SpectralTAD.html).

## Usage

```r
library(SpectralTAD)
# Load example contact matrix
data("rao_chr20_25_rep")
# Find TADs
tads <- SpectralTAD(rao_chr20_25_rep, chr = "chr20", levels = 2)
```

The output is a list where each entry corresponds to a level of the TAD hierarchy.

First level, `tads$Level_1`:

```
chr     start     end  Level
chr20   50000 1200000     1
chr20 1200000 2450000     1
chr20 2450000 3525000     1
chr20 3525000 4075000     1
```

Second level, `tads$Level_2`:

```
chr     start     end  Level
chr20   50000  550000     2
chr20  550000  675000     2
chr20  675000 1200000     2
chr20 1200000 1750000     2
```

## Citation

Cresswell, Kellen G., John C. Stansfield, and Mikhail G. Dozmorov. "[SpectralTAD: an R package for defining a hierarchy of Topologically Associated Domains using spectral clustering](https://doi.org/10.1186/s12859-020-03652-w)." BMC Bioinformatics 21, no. 1 (2020): 319.

```
@article{cresswell2020spectraltad,
  title={SpectralTAD: an R package for defining a hierarchy of Topologically Associated Domains using spectral clustering},
  author={Cresswell, Kellen G and Stansfield, John C and Dozmorov, Mikhail G},
  journal={BMC Bioinformatics},
  volume={21},
  number={1},
  pages={319},
  year={2020},
  publisher={Springer},
  doi={10.1186/s12859-020-03652-w}
}
```

## Contributions & Support

Suggestions for new features and bug reports are welcome. Please, create a new
[issue](https://github.com/dozmorovlab/SpectralTAD/issues) for any of these.

Authors: [Kellen Cresswell](https://github.com/cresswellkg), John Stansfield, and [Mikhail Dozmorov](https://github.com/mdozmorov) (maintainer).
