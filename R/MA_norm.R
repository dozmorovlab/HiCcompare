#' Perform MA normalization on a hic.table object
#'
#' @export
#' @param hic.table A hic.table object
#' @param degree The degree for loess normalization
#' @param Plot logical, should the MA plot be output?
#' @param span The span for loess. If left as the default value of NA the span will be calculated automatically
#' @param loess.criterion The criterion for calculating the span for loess
#'
#' @details Performs loess normalization on the MA plot of the data.
#' @return An extended hic.table with adjusted IFs and M columns.
#'
#' @examples
#' # create hic.table
#' data("HMEC.chr22")
#' data("NHEK.chr22")
#' hic.table <- create.hic.table(HMEC.chr22, NHEK.chr22, chr= 'chr22')
#' # Plug hic.table into MA_norm()
#' MA_norm(hic.table)

MA_norm <- function(hic.table, degree = 2, Plot = FALSE, span = NA,
                    loess.criterion = "gcv") {
  # copy so that the input is not modified by reference
  hic.table <- copy(hic.table)
  # add a pseudocount if there are any zeros
  offset <- ifelse(any(hic.table$IF1 == 0) | any(hic.table$IF2 == 0), 1, 0)
  avg <- 0.5 * log2((hic.table$IF1 + offset) * (hic.table$IF2 + offset))
  # perform loess on data
  l <- .loess.as(x = avg, y = hic.table$M, degree = degree, criterion = loess.criterion,
                 user.span = if (is.na(span)) NULL else span,
                 control = loess.control(surface = "interpolate",
                                         statistics = "approximate", trace.hat = "approximate"))
  # get the correction factor
  correction <- predict(l, avg)
  if (Plot) {
    MDplot <- data.frame(D = avg, M = hic.table$M, mc = correction)
    plot1 <- ggplot(MDplot, aes(x = D, y = M)) + geom_point() +
      geom_abline(slope = 0, intercept = 0) + stat_smooth(geom = "smooth", linewidth = 1) +
      labs(title = "Before loess",  x = "A")
    plot2 <- ggplot(MDplot, aes(x = D, y = M - mc)) + geom_point() +
      geom_abline(slope = 0, intercept = 0) + labs(title = "After loess", x = "A") +
      stat_smooth(geom = "smooth", linewidth = 1) + ylab("")
    gridExtra::grid.arrange(plot1, plot2, ncol = 2)
  }
  # half of the correction factor is added to/subtracted from each of the
  # original matrices to produce the loess normalized matrices
  mhat <- correction/2
  hic.table[, `:=`(adj.IF1, 2^(log2(IF1 + offset) + mhat))]
  hic.table[, `:=`(adj.IF2, 2^(log2(IF2 + offset) - mhat))]
  hic.table[, `:=`(adj.M, log2((adj.IF2)/(adj.IF1)))]
  hic.table[, `:=`(mc, correction)]
  hic.table[, `:=`(A, avg)]
  return(hic.table)
}
