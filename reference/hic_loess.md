# Perform joint loess normalization on two Hi-C datasets

Perform joint loess normalization on two Hi-C datasets

## Usage

``` r
hic_loess(
  hic.table,
  degree = 1,
  span = NA,
  loess.criterion = "gcv",
  Plot = FALSE,
  Plot.smooth = TRUE,
  parallel = FALSE,
  BP_param = bpparam()
)
```

## Arguments

- hic.table:

  hic.table or a list of hic.tables generated from the create.hic.table
  function. list of hic.tables generated from the create.hic.table
  function. If you want to perform normalization over multiple
  chromosomes from each cell line at once utilizing parallel computing
  enter a list of hic.tables and set parallel = TRUE.

- degree:

  Degree of polynomial to be used for loess. Options are 0, 1, 2. The
  default setting is degree = 1.

- span:

  User set span for loess. If set to NA, the span will be selected
  automatically using the setting of loess.criterion. Defaults to NA so
  that automatic span selection is performed. If you know the span,
  setting it manually will significantly speed up computational time.

- loess.criterion:

  Automatic span selection criterion. Can use either 'gcv' for
  generalized cross-validation or 'aicc' for Akaike Information
  Criterion. Span selection uses a slightly modified version of the
  `loess.as()` function from the `fANCOVA` package. Defaults to 'gcv'.

- Plot:

  Logical, should the MD plot showing before/after loess normalization
  be output? Defaults to FALSE.

- Plot.smooth:

  Logical, defaults to TRUE indicating the MD plot will be a smooth
  scatter plot. Set to FALSE for a scatter plot with discrete points.

- parallel:

  Logical, set to TRUE to utilize the `parallel` package's parallelized
  computing. Only works on unix operating systems. Only useful if
  entering a list of hic.tables. Defauts to FALSE.

- BP_param:

  Parameters for BiocParallel. Defaults to bpparam(), see help for
  BiocParallel for more information
  <https://bioconductor.org/packages/BiocParallel/>

## Value

An updated hic.table is returned with the additional columns of adj.IF1,
adj.IF2 for the respective normalized IFs, an adj.M column for the
adjusted M, mc for the loess correction factor, and A for the average
expression value between adj.IF1 and adj.IF2.

## Details

The function takes in a hic.table or a list of hic.table objects created
with the `create.hic.loess` function. If you wish to perform joint
normalization on Hi-C data for multiple chromosomes use a list of
hic.tables. The process can be parallelized using the `parallel`
setting. The data is fist transformed into what is termed an MD plot
(similar to the MA plot/Bland-Altman plot). M is the log difference
log2(x/y) between the two datasets. D is the unit distance in the
contact matrix. The MD plot can be visualized with the `Plot` option.
Loess regression is then performed on the MD plot to model any biases
between the two Hi-C datasets. An adjusted IF is then calculated for
each dataset along with an adjusted M. See methods section of Stansfield
& Dozmorov 2017 for more details. Note: if you receive the warning "In
simpleLoess(y, x, w, span, degree = degree, parametric = parametric, ...
:pseudoinverse used..." it should not effect your results, however it
can be avoided by manually setting the span to a larger value using the
span option.

## Examples

``` r
# Create hic.table object using included Hi-C data in sparse upper
# triangular matrix format
data("HMEC.chr22")
data("NHEK.chr22")
hic.table <- create.hic.table(HMEC.chr22, NHEK.chr22, chr= 'chr22')
# Plug hic.table into hic_loess()
result <- hic_loess(hic.table, Plot = TRUE)
#> Span for loess: 0.219052588777294
#> GCV for loess: 0.000118686898199309
#> AIC for loess: -0.212037314500057

# View result
result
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
#>               IF2     D           M      adj.IF1     adj.IF2        adj.M
#>             <num> <num>       <num>        <num>       <num>        <num>
#>    1:    5.587481     0  0.05750528     5.480380    5.474073 -0.001661128
#>    2:    9.312468     1  2.11639897     2.232912    8.956912  2.004074812
#>    3:  515.910716     0  0.69389392   325.534556  505.439428  0.634727512
#>    4:   15.831195     2  1.56000562     5.685565   14.950142  1.394783581
#>    5:  297.998970     1  1.59283701   102.713970  286.621188  1.480512855
#>   ---                                                                    
#> 2479:   58.668547     4  1.37943338    24.707979   53.545456  1.115787132
#> 2480:   76.362236     3  1.02273986    40.534658   70.803608  0.804666919
#> 2481:  364.117491     2 -0.21655615   448.022508  343.853260 -0.381778188
#> 2482: 2943.671072     1 -0.56875831  4539.510872 2831.279925 -0.681082463
#> 2483: 7658.573520     0 -0.47544713 10868.689097 7503.129704 -0.534613540
#>               mc           A
#>            <num>       <num>
#>    1: 0.05916641    5.477226
#>    2: 0.11232416    5.594912
#>    3: 0.05916641  415.486992
#>    4: 0.16522204   10.317853
#>    5: 0.11232416  194.667579
#>   ---                       
#> 2479: 0.26364624   39.126717
#> 2480: 0.21807294   55.669133
#> 2481: 0.16522204  395.937884
#> 2482: 0.11232416 3685.395398
#> 2483: 0.05916641 9185.909400
```
