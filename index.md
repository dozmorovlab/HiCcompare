# HiCcompare

## Overview

`HiCcompare` is an R/Bioconductor package for the joint normalization
and comparison of two Hi-C datasets. It works with processed data, i.e.,
chromosome-specific chromatin interaction matrices, in the sparse upper
triangular, BEDPE, `.cool`, HiC-Pro, or `InteractionSet` formats.

The analysis is based on the MD plot, a modification of the MA
(Bland-Altman) plot, where the log2 difference between the interaction
frequencies (**M**inus) is plotted against the genomic **D**istance
between the interacting regions. The main functions are:

- [`create.hic.table()`](https://dozmorovlab.github.io/HiCcompare/reference/create.hic.table.md) -
  combines two matrices of one chromosome into a `hic.table` object,
  scaling them to a common sequencing depth
- [`hic_loess()`](https://dozmorovlab.github.io/HiCcompare/reference/hic_loess.md) -
  removes between-dataset biases using `loess` regression on the MD plot
- [`filter_params()`](https://dozmorovlab.github.io/HiCcompare/reference/filter_params.md) -
  helps to select the minimum average interaction frequency (`A.min`)
  for testing
- [`hic_compare()`](https://dozmorovlab.github.io/HiCcompare/reference/hic_compare.md) -
  detects differential interactions by converting the normalized
  differences to Z-scores, with multiple testing correction for each
  distance

See the [Get
started](https://dozmorovlab.github.io/HiCcompare/articles/HiCcompare-vignette.html)
vignette for the full workflow, and the
[Changelog](https://dozmorovlab.github.io/HiCcompare/news/index.html)
for the latest changes. To compare more than two Hi-C datasets, use
[multiHiCcompare](https://bioconductor.org/packages/multiHiCcompare/).

## Installation

Install the release version from
[Bioconductor](https://bioconductor.org/packages/HiCcompare/):

\
`if`` ``(``!`[`requireNamespace`](https://rdrr.io/r/base/ns-load.html)`(``"BiocManager"``, quietly ``=`` ``TRUE``)``)`\
`    `[`install.packages`](https://rdrr.io/r/utils/install.packages.html)`(``"BiocManager"``)`\
`BiocManager``::`[`install`](https://bioconductor.github.io/BiocManager/reference/install.html)`(``"HiCcompare"``)`

Or, install the development version from GitHub:

\
`BiocManager``::`[`install`](https://bioconductor.github.io/BiocManager/reference/install.html)`(``"dozmorovlab/HiCcompare"``)`

## Usage

The example below compares chromosome 22 of the HMEC and NHEK cell lines
at 500kb resolution, included in the package.

\
[`library`](https://rdrr.io/r/base/library.html)`(`[`HiCcompare`](https://dozmorovlab.github.io/HiCcompare/)`)`\
[`data`](https://rdrr.io/r/utils/data.html)`(``"HMEC.chr22"``)`\
[`data`](https://rdrr.io/r/utils/data.html)`(``"NHEK.chr22"``)`\
\
`` # Create the `hic.table` object ``\
`hic.table`` ``<-`` `[`create.hic.table`](https://dozmorovlab.github.io/HiCcompare/reference/create.hic.table.md)`(``HMEC.chr22``, ``NHEK.chr22``, chr ``=`` ``"chr22"``)`\
\
`# Jointly normalize the data`\
`hic.table`` ``<-`` `[`hic_loess`](https://dozmorovlab.github.io/HiCcompare/reference/hic_loess.md)`(``hic.table``, Plot ``=`` ``TRUE``)`\
\
`# Detect differential interactions`\
`hic.table`` ``<-`` `[`hic_compare`](https://dozmorovlab.github.io/HiCcompare/reference/hic_compare.md)`(``hic.table``, Plot ``=`` ``TRUE``)`\
[`head`](https://rdrr.io/r/utils/head.html)`(``hic.table``)`

For genome-wide data, create a list with one `hic.table` per chromosome;
[`hic_loess()`](https://dozmorovlab.github.io/HiCcompare/reference/hic_loess.md)
and
[`hic_compare()`](https://dozmorovlab.github.io/HiCcompare/reference/hic_compare.md)
accept lists and can process them in parallel. For more examples, see
`browseVignettes("HiCcompare")` and our
[tutorial](https://doi.org/10.1002/cpbi.76) on the detection of
differentially interacting chromatin regions in Current Protocols in
Bioinformatics.

## Supplementary vignettes

The `HiCcompare` paper included several supplemental files that showcase
some of the usage and reasoning behind the methods. Below are the titles
and brief descriptions of each of these vignettes along with links to
the compiled `.pdf` and the source `.Rmd` files.

**S1 File. Normalization method comparison.**

Comparison of several Hi-C normalization techniques to display the
persistence of bias in individually normalized chromatin interaction
matrices, and its effect on the detection of differential chromatin
interactions.

[Compiled](https://github.com/dozmorovlab/HiCcompare/raw/supplemental/supplemental_files/S1_File.pdf)
\|
[Source](https://github.com/dozmorovlab/HiCcompare/raw/supplemental/supplemental_files/S1_File.Rmd)

**S2 File. Estimation of the IF power-law dependence.**

Estimation of the power-law dependence between the $`log_{10}-log_{10}`$
interaction frequencies and distance between interacting regions. This
vignette displays the reasoning behind using a power-law function for
the simulation of the signal portion of Hi-C matrices.

[Compiled](https://github.com/dozmorovlab/HiCcompare/raw/supplemental/supplemental_files/S2_File.pdf)
\|
[Source](https://github.com/dozmorovlab/HiCcompare/raw/supplemental/supplemental_files/S2_File.Rmd)

**S3 File. Estimation of the SD power-law dependence.**

Estimation of the power-law dependence between the $`log_{10}-log_{10}`$
SD of interaction frequencies and distance between interacting regions.
This vignette displays the reasoning behind using a power-law function
for the simulation of the noise component of Hi-C matrices.

[Compiled](https://github.com/dozmorovlab/HiCcompare/raw/supplemental/supplemental_files/S3_File.pdf)
\|
[Source](https://github.com/dozmorovlab/HiCcompare/raw/supplemental/supplemental_files/S3_File.Rmd)

**S4 File. Estimation of proportion of zeros.**

Estimation of the dependence between the proportion of zeros and
distance between interacting regions. This vignette shows distribution
of zeros in real Hi-C data. The results were used for modeling the
proportion of zeros in simulated Hi-C matrices with a linear function.

[Compiled](https://github.com/dozmorovlab/HiCcompare/raw/supplemental/supplemental_files/S4_File.pdf)
\|
[Source](https://github.com/dozmorovlab/HiCcompare/raw/supplemental/supplemental_files/S4_File.Rmd)

**S5 File. Evaluation of difference detection in simulated data.**

Extended evaluation of differential chromatin interaction detection
analysis using simulated Hi-C data. Many different classifier
performance measures are presented. Note: if trying to compile the
source `.Rmd` this will take a long time to knit.

[Compiled](https://github.com/dozmorovlab/HiCcompare/raw/supplemental/supplemental_files/S5_File.pdf)
\|
[Source](https://github.com/dozmorovlab/HiCcompare/raw/supplemental/supplemental_files/S5_File.Rmd)

**S6 File. Evaluation of difference detection in real data.**

Extended evaluation of differential chromatin interaction detection
analysis using real Hi-C data. Many different classifier performance
measures are presented. Note: if trying to compile the source `.Rmd`
this will take a long time to knit.

[Compiled](https://github.com/dozmorovlab/HiCcompare/raw/supplemental/supplemental_files/S6_File.pdf)
\|
[Source](https://github.com/dozmorovlab/HiCcompare/raw/supplemental/supplemental_files/S6_File.Rmd)

**S7 File. `loess` at varying resolution.**

Visualization of the `loess` joint normalization over varying
resolutions. This vignette shows that increasing sparsity of Hi-C
matrices with increasing resolution causes loess to become less useful
for normalization at high resolutions.

[Compiled](https://github.com/dozmorovlab/HiCcompare/raw/supplemental/supplemental_files/S7_File.pdf)
\|
[Source](https://github.com/dozmorovlab/HiCcompare/raw/supplemental/supplemental_files/S7_File.Rmd)

## Citation

Please cite `HiCcompare` if you use it in your analysis:

Stansfield, John C., Kellen G. Cresswell, Vladimir I. Vladimirov, and
Mikhail G. Dozmorov. “[HiCcompare: An R-Package for Joint Normalization
and Comparison of HI-C
Datasets](https://doi.org/10.1186/s12859-018-2288-x).” BMC
Bioinformatics 19, no. 1 (December 2018): 279.

## Contributions & Support

Suggestions for new features and bug reports are welcome. Please create
a new [issue](https://github.com/dozmorovlab/HiCcompare/issues).

Authors: [@jstansfield0](https://github.com/jstansfield0), Kellen
Cresswell, and [@mdozmorov](https://github.com/mdozmorov) (maintainer).
