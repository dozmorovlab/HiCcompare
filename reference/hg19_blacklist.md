# BED file for hg19 blacklisted regions

A BED file with regions which may be excluded from your Hi-C data
analysis.

## Usage

``` r
hg19_blacklist
```

## Format

A data.frame with 3 columns and 1649 rows:

- chr:

  chromosome for the region

- start:

  start location of the region

- end:

  end location of the region

## Source

Data from UCSC
<http://genome.ucsc.edu/cgi-bin/hgFileUi?db=hg19&g=wgEncodeMapability>

## Value

A data.frame
