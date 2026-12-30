# SCN normalization from Cournac 2012

SCN normalization from Cournac 2012

## Usage

``` r
SCN(a, max.iter = 10000, tol = 1e-04)
```

## Arguments

- a:

  The matrix to be normalized. Any cols/rows that sum to 0 will be
  removed before normalization.

- max.iter:

  maximum number of iterations to be performed

- tol:

  iterations stop when the Euclidean norms of all rows and columns are
  within `tol` of 1

## Value

An SCN normalized matrix

## Details

Performs Sequential Component Normalization as described by Cournac.
Coded using details in the manuscript. Cournac A, Marie-Nelly H,
Marbouty M, Koszul R, Mozziconacci J. Normalization of a chromosomal
contact map. BMC Genomics. 2012;13: 436. doi:10.1186/1471-2164-13-436

## Examples

``` r
m <- matrix(rpois(100, 5), 10, 10)
SCN(m)
#>            [,1]       [,2]      [,3]      [,4]       [,5]      [,6]      [,7]
#>  [1,] 0.3487632 0.25797119 0.3679082 0.1515914 0.09044749 0.3390346 0.3794813
#>  [2,] 0.3763661 0.37118446 0.2835902 0.3271783 0.58563578 0.1829337 0.2866608
#>  [3,] 0.2490106 0.05372114 0.1970098 0.4419536 0.28252817 0.4236129 0.3793199
#>  [4,] 0.1572649 0.36189933 0.4423940 0.4253253 0.14274654 0.1783577 0.1996357
#>  [5,] 0.1886793 0.48846428 0.3980733 0.2391966 0.34252171 0.2674819 0.2514896
#>  [6,] 0.3847201 0.27666298 0.2029195 0.3251505 0.05820062 0.2908799 0.5860474
#>  [7,] 0.2984487 0.20603786 0.2518654 0.3632216 0.27089663 0.3384775 0.2727776
#>  [8,] 0.4025388 0.40526758 0.4954084 0.2041261 0.18268868 0.2282642 0.1532977
#>  [9,] 0.3345988 0.28874315 0.1411865 0.1357391 0.48593506 0.3794761 0.2038788
#> [10,] 0.3214264 0.23775084 0.1453160 0.3725583 0.29175305 0.4166137 0.2098420
#>            [,8]      [,9]     [,10]
#>  [1,] 0.3672707 0.3482230 0.3608330
#>  [2,] 0.1698593 0.1252611 0.1730627
#>  [3,] 0.0000000 0.5076092 0.2003775
#>  [4,] 0.4968309 0.1221277 0.3374672
#>  [5,] 0.1986917 0.3846236 0.2657011
#>  [6,] 0.4051357 0.1493817 0.1031941
#>  [7,] 0.3771434 0.3476509 0.3842561
#>  [8,] 0.2826000 0.2344506 0.3779076
#>  [9,] 0.2818837 0.4677128 0.2153999
#> [10,] 0.2901285 0.1604643 0.5173001
```
