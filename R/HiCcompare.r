#' HiCcompare
#'
#' HiCcompare provides functions for joint normalization and difference detection in multiple Hi-C datasets.
#' HiCcompare operates on processed Hi-C data in the form of chromosome-specific chromatin interaction matrices.
#' It accepts three-column tab-separated text files storing chromatin interaction matrices in a sparse matrix format
#' which are available from several sources. HiCcompare is designed to give the user the ability to perform a comparative
#' analysis on the 3-Dimensional structure of the genomes of cells in different biological states.
#'
#' To learn more about HiCcompare, start with the vignettes:
#' `browseVignettes(package = "HiCcompare")`

#' @importFrom stats na.omit pnorm sd
#' @importFrom graphics axis
#' @importFrom utils data globalVariables head

"_PACKAGE"

# column names used in non-standard evaluation
globalVariables(c("A", "D", "IF", "IF1", "IF2", "M", "Z", "adj.IF1", "adj.IF2",
                  "adj.M", "bp", "centromere_locations", "chr1", "chr2", "count",
                  "fold.change", "i", "j", "mc", "p.adj", "p.value", "region1",
                  "region2", "start1", "start2"))
