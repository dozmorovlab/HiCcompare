# compare results after swapping the input matrices
swap_columns <- c("start1", "start2", "IF1", "IF2", "M", "adj.IF1", "adj.IF2", "adj.M", "A", "Z", "p.value", "p.adj")

expect_mirrored <- function(res, rev) {
  setkey(res, start1, start2)
  setkey(rev, start1, start2)
  expect_equal(res$IF1, rev$IF2)
  expect_equal(res$adj.IF1, rev$adj.IF2)
  expect_equal(res$adj.M, -rev$adj.M)
  expect_equal(res$A, rev$A)
  expect_equal(res$Z, -rev$Z)
  expect_equal(res$p.adj, rev$p.adj)
}

run <- function(...) suppressMessages(hic_compare(hic_loess(..., span = 0.3), A.min = 15))

test_that('results do not depend on the order of matrices', {
  data("HMEC.chr22"); data("NHEK.chr22"); data("HMEC.chr10"); data("NHEK.chr10")
  # make sequencing depth different
  set.seed(1)
  shallow <- as.data.frame(HMEC.chr22)
  shallow[, 3] <- rbinom(nrow(shallow), as.integer(shallow[, 3]), 0.3)
  shallow <- shallow[shallow[, 3] > 0, ]

  for (zeros in c(FALSE, TRUE)) {
    tab <- create.hic.table(shallow, NHEK.chr22, chr = "chr22", include.zeros = zeros)
    rev <- create.hic.table(NHEK.chr22, shallow, chr = "chr22", include.zeros = zeros)
    expect_equal(sum(tab$IF1), sum(tab$IF2))
    expect_mirrored(run(tab), run(rev))
  }

  make_list <- function(x22, y22, x10, y10) {
    suppressMessages(total_sum(list(create.hic.table(x22, y22, chr = "chr22", scale = FALSE),
                                    create.hic.table(x10, y10, chr = "chr10", scale = FALSE))))
  }
  tab <- make_list(shallow, NHEK.chr22, HMEC.chr10, NHEK.chr10)
  rev <- make_list(NHEK.chr22, shallow, NHEK.chr10, HMEC.chr10)
  expect_equal(sum(tab[[1]]$IF1, tab[[2]]$IF1), sum(tab[[1]]$IF2, tab[[2]]$IF2))
  expect_mirrored(run(tab)[[1]], run(rev)[[1]])
})

test_that('scaling keeps M and the total signal', {
  data("HMEC.chr22"); data("NHEK.chr22")
  raw <- create.hic.table(HMEC.chr22, NHEK.chr22, chr = "chr22", scale = FALSE)
  tab <- create.hic.table(HMEC.chr22, NHEK.chr22, chr = "chr22")
  expect_equal(tab$M, log2((raw$IF2 / sum(raw$IF2)) / (raw$IF1 / sum(raw$IF1))))
  expect_equal(sum(tab$IF1), sqrt(sum(raw$IF1)) * sqrt(sum(raw$IF2)))
})
