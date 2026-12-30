# Function to split hic.table into 2 subsets at the centromere

Function to split hic.table into 2 subsets at the centromere

## Usage

``` r
split_centromere(hic.table)
```

## Arguments

- hic.table:

  A hic.table or list of hic.table objects

## Value

A list of hic.tables in which the matrices have been split at the
centromere

## Details

Centromere locations are for the hg19 genome assembly, see
`centromere_locations`.

## Examples

``` r
data('HMEC.chr22')
data('NHEK.chr22')
hic.table <- create.hic.table(HMEC.chr22, NHEK.chr22, chr = 'chr22')
split <- split_centromere(hic.table)
```
