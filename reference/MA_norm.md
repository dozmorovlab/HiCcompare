# Perform MA normalization on a hic.table object

Perform MA normalization on a hic.table object

## Usage

``` r
MA_norm(
  hic.table,
  degree = 2,
  Plot = FALSE,
  span = NA,
  loess.criterion = "gcv"
)
```

## Arguments

- hic.table:

  A hic.table object

- degree:

  The degree for loess normalization

- Plot:

  logical, should the MA plot be output?

- span:

  The span for loess. If left as the default value of NA the span will
  be calculated automatically

- loess.criterion:

  The criterion for calculating the span for loess

## Value

An extended hic.table with adjusted IFs and M columns.

## Details

Performs loess normalization on the MA plot of the data.

## Examples

``` r
# create hic.table
data("HMEC.chr22")
data("NHEK.chr22")
hic.table <- create.hic.table(HMEC.chr22, NHEK.chr22, chr= 'chr22')
# Plug hic.table into MA_norm()
MA_norm(hic.table)
#>         chr1   start1     end1   chr2   start2     end2          IF1
#>       <char>    <int>    <int> <char>    <int>    <int>        <num>
#>    1:  chr22 16000000 16500000  chr22 16000000 16500000     5.369146
#>    2:  chr22 16000000 16500000  chr22 16500000 17000000     2.147658
#>    3:  chr22 16500000 17000000  chr22 16500000 17000000   318.927277
#>    4:  chr22 16000000 16500000  chr22 17000000 17500000     5.369146
#>    5:  chr22 16500000 17000000  chr22 17000000 17500000    98.792288
#>   ---                                                               
#> 2479:  chr22 49000000 49500000  chr22 51000000 51500000    22.550414
#> 2480:  chr22 49500000 50000000  chr22 51000000 51500000    37.584023
#> 2481:  chr22 50000000 50500000  chr22 51000000 51500000   423.088711
#> 2482:  chr22 50500000 51000000  chr22 51000000 51500000  4366.189593
#> 2483:  chr22 51000000 51500000  chr22 51000000 51500000 10648.090508
#>               IF2     D           M      adj.IF1     adj.IF2      adj.M
#>             <num> <num>       <num>        <num>       <num>      <num>
#>    1:    5.587481     0  0.05750528     7.176703    4.180192 -0.7797520
#>    2:    9.312468     1  2.11639897     2.813810    7.107801  1.3368783
#>    3:  515.910716     0  0.69389392   326.095093  504.570611  0.6297634
#>    4:   15.831195     2  1.56000562     7.347068   11.569241  0.6550536
#>    5:  297.998970     1  1.59283701    97.847018  300.877847  1.6205781
#>   ---                                                                  
#> 2479:   58.668547     4  1.37943338    27.265851   48.522234  0.8315508
#> 2480:   76.362236     3  1.02273986    43.909854   65.361183  0.5738893
#> 2481:  364.117491     2 -0.21655615   432.019166  356.590661 -0.2768264
#> 2482: 2943.671072     1 -0.56875831  4670.165659 2752.070684 -0.7629562
#> 2483: 7658.573520     0 -0.47544713 11115.375105 7336.611066 -0.5993709
#>                mc         A
#>             <num>     <num>
#>    1:  0.83725728  2.453445
#>    2:  0.77952068  2.160964
#>    3:  0.06413047  8.664031
#>    4:  0.90495202  3.204695
#>    5: -0.02774109  7.422745
#>   ---                      
#> 2479:  0.54788258  5.184799
#> 2480:  0.44885052  5.743418
#> 2481:  0.06027025  8.616538
#> 2482:  0.19419790 11.807780
#> 2483:  0.12392379 13.140584
```
