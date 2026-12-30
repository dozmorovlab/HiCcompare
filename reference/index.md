# Package index

## Overview

- [`HiCcompare`](https://dozmorovlab.github.io/HiCcompare/reference/HiCcompare-package.md)
  [`HiCcompare-package`](https://dozmorovlab.github.io/HiCcompare/reference/HiCcompare-package.md)
  : HiCcompare

## Importing data

Convert .cool, HiC-Pro and full matrices, and build a hic.table.

- [`create.hic.table()`](https://dozmorovlab.github.io/HiCcompare/reference/create.hic.table.md)
  : Create hic.table object from a sparse upper triangular Hi-C matrix
- [`cooler2bedpe()`](https://dozmorovlab.github.io/HiCcompare/reference/cooler2bedpe.md)
  : Read a .cool file into R and output the data in BEDPE format
- [`cooler2sparse()`](https://dozmorovlab.github.io/HiCcompare/reference/cooler2sparse.md)
  : Transform a .cool file to a sparse upper triangular matrix for input
  into hic_loess
- [`hicpro2bedpe()`](https://dozmorovlab.github.io/HiCcompare/reference/hicpro2bedpe.md)
  : Convert HiC-Pro results to BEDPE format
- [`full2sparse()`](https://dozmorovlab.github.io/HiCcompare/reference/full2sparse.md)
  : Transfrom a full Hi-C contact matrix to a sparse upper triangular
  matrix
- [`sparse2full()`](https://dozmorovlab.github.io/HiCcompare/reference/sparse2full.md)
  : Transform a sparse upper triangular matrix to a full Hi-C contact
  matrix

## Normalization

Joint normalization of two datasets.

- [`hic_loess()`](https://dozmorovlab.github.io/HiCcompare/reference/hic_loess.md)
  : Perform joint loess normalization on two Hi-C datasets
- [`total_sum()`](https://dozmorovlab.github.io/HiCcompare/reference/total_sum.md)
  : Total sum normalization for a list of hic.table objects
- [`MA_norm()`](https://dozmorovlab.github.io/HiCcompare/reference/MA_norm.md)
  : Perform MA normalization on a hic.table object

## Difference detection

- [`hic_compare()`](https://dozmorovlab.github.io/HiCcompare/reference/hic_compare.md)
  : Detect differences between two jointly normalized Hi-C datasets.
- [`filter_params()`](https://dozmorovlab.github.io/HiCcompare/reference/filter_params.md)
  : Determine the A quantile cutoff to be used

## Visualization and export

- [`MD.plot1()`](https://dozmorovlab.github.io/HiCcompare/reference/MD.plot1.md)
  : Visualize the MD plot before and after loess normalization
- [`MD.plot2()`](https://dozmorovlab.github.io/HiCcompare/reference/MD.plot2.md)
  : Visualize the MD plot.
- [`manhattan_plot()`](https://dozmorovlab.github.io/HiCcompare/reference/manhattan_plot.md)
  : Create a Manhattan plot for the results of HiCcompare
- [`visualize_pvals()`](https://dozmorovlab.github.io/HiCcompare/reference/visualize_pvals.md)
  : Function to visualize p-values from HiCcompare results
- [`make_InteractionSet()`](https://dozmorovlab.github.io/HiCcompare/reference/make_InteractionSet.md)
  : Convert HiCdiff results to InteractionSet object

## Single-matrix normalization and centromere utilities

- [`KRnorm()`](https://dozmorovlab.github.io/HiCcompare/reference/KRnorm.md)
  : Performs KR (Knight-Ruiz) normalization on a Hi-C matrix
- [`SCN()`](https://dozmorovlab.github.io/HiCcompare/reference/SCN.md) :
  SCN normalization from Cournac 2012
- [`remove_centromere()`](https://dozmorovlab.github.io/HiCcompare/reference/remove_centromere.md)
  : Function to remove centromere columns and rows from a full Hi-C
  contact matrix
- [`split_centromere()`](https://dozmorovlab.github.io/HiCcompare/reference/split_centromere.md)
  : Function to split hic.table into 2 subsets at the centromere

## Simulation

- [`hic_simulate()`](https://dozmorovlab.github.io/HiCcompare/reference/hic_simulate.md)
  : Simulate a Hi-C matrix and perform HiCcompare analysis on it
- [`sim_matrix()`](https://dozmorovlab.github.io/HiCcompare/reference/sim_matrix.md)
  : Simulate 2 Hi-C matrices with differences
- [`sim.other.methods()`](https://dozmorovlab.github.io/HiCcompare/reference/sim.other.methods.md)
  : Compare other normalization methods on simulated data

## Datasets

- [`HMEC.chr10`](https://dozmorovlab.github.io/HiCcompare/reference/HMEC.chr10.md)
  : Hi-C data from HMEC cell line - chromosome 10 at 500kb resolution
- [`HMEC.chr22`](https://dozmorovlab.github.io/HiCcompare/reference/HMEC.chr22.md)
  : Hi-C data from HMEC cell line - chromosome 22 at 500kb resolution
- [`NHEK.chr10`](https://dozmorovlab.github.io/HiCcompare/reference/NHEK.chr10.md)
  : Hi-C data from NHEK cell line - chromosome 10 at 500kb resolution
- [`NHEK.chr22`](https://dozmorovlab.github.io/HiCcompare/reference/NHEK.chr22.md)
  : Hi-C data from NHEK cell line - chromosome 22 at 500kb resolution
- [`hmec.IS`](https://dozmorovlab.github.io/HiCcompare/reference/hmec.IS.md)
  : Hi-C data from HMEC cell line - chromosome 22 at 500kb resolution
- [`nhek.IS`](https://dozmorovlab.github.io/HiCcompare/reference/nhek.IS.md)
  : Hi-C data from NHEK cell line - chromosome 22 at 500kb resolution
- [`cooler`](https://dozmorovlab.github.io/HiCcompare/reference/cooler.md)
  : Hi-C data in the cooler format
- [`brain_table`](https://dozmorovlab.github.io/HiCcompare/reference/brain_table.md)
  : Hi-C data from two regions of the brain at 100KB resolution
- [`centromere_locations`](https://dozmorovlab.github.io/HiCcompare/reference/centromere_locations.md)
  : Locations of the centromeres for hg19
- [`hg19_blacklist`](https://dozmorovlab.github.io/HiCcompare/reference/hg19_blacklist.md)
  : BED file for hg19 blacklisted regions
- [`hg38_blacklist`](https://dozmorovlab.github.io/HiCcompare/reference/hg38_blacklist.md)
  : BED file for hg38 blacklisted regions

## Superseded

Kept for older code; use hic_compare() instead.

- [`hic_diff()`](https://dozmorovlab.github.io/HiCcompare/reference/hic_diff.md)
  : Detect differences between two jointly normalized Hi-C datasets. OLD
  METHOD; USE hic_compare() instead
