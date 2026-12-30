#' SCN normalization from Cournac 2012
#'
#' @export
#' @param a The matrix to be normalized. Any cols/rows that sum to
#'    0 will be removed before normalization.
#' @param max.iter maximum number of iterations to be performed
#' @param tol iterations stop when the Euclidean norms of all rows and columns
#'     are within \code{tol} of 1
#' @details Performs Sequential Component Normalization as described by
#'     Cournac. Coded using details in the manuscript.
#'     Cournac A, Marie-Nelly H, Marbouty M, Koszul R, Mozziconacci J.
#'     Normalization of a chromosomal contact map.
#'     BMC Genomics. 2012;13: 436. doi:10.1186/1471-2164-13-436
#' @return An SCN normalized matrix
#'
#' @examples
#' m <- matrix(rpois(100, 5), 10, 10)
#' SCN(m)

SCN = function(a, max.iter = 10000, tol = 1e-4) {
  # remove 0 columns from matrix
  zeros = union(which(colSums(a) == 0), which(rowSums(a) == 0))
  if (length(zeros) > 0) {
    a = a[-zeros, -zeros]
    message(paste0('Cols/Rows removed: '))
    message(paste(" ", zeros, sep = ""))
  }
  # sequentially divide columns, then rows, by their Euclidean norms. Only the
  # scaling vectors are updated, and applied to the matrix at the end
  a2 <- a^2
  row.scale <- rep(1, nrow(a))
  iterations <- 0
  repeat {
    col.norms <- sqrt(as.vector(crossprod(a2, row.scale^2)))
    # rows are normalized in the previous iteration, check columns
    if (iterations > 0) {
      if (max(abs(col.norms * col.scale - 1)) < tol) break
      if (iterations >= max.iter) {
        message("SCN did not converge in ", max.iter, " iterations")
        break
      }
    }
    col.scale <- 1 / col.norms
    row.scale <- 1 / sqrt(as.vector(a2 %*% col.scale^2))
    iterations <- iterations + 1
  }
  a <- t(t(a * row.scale) * col.scale)
  return(a)
}
