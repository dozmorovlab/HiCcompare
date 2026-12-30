quiet <- suppressMessages

# symmetric matrix with a distance decay and region-specific biases
sim_symmetric <- function(n, depth, bias.sd = 0.6) {
  d <- abs(outer(1:n, 1:n, "-")) + 1
  bias <- rlnorm(n, 0, bias.sd)
  m <- matrix(rpois(n * n, depth * outer(bias, bias) / d), n)
  m[lower.tri(m)] <- t(m)[lower.tri(m)]
  colnames(m) <- rownames(m) <- 1:n
  m
}

test_that('KRnorm balances matrices', {
  data("NHEK.chr22")
  set.seed(1)
  mats <- list(quiet(sparse2full(NHEK.chr22)), sim_symmetric(60, 500), sim_symmetric(60, 500) / 1000,
               sim_symmetric(60, 5000, bias.sd = 2) / 1e5)
  for (m in mats) {
    kr <- quiet(KRnorm(m))
    expect_equal(unname(rowSums(kr)), rep(1, nrow(kr)), tolerance = 1e-3)
    expect_equal(kr, t(kr))
  }
})

test_that('SCN normalizes rows and columns', {
  data("NHEK.chr22")
  set.seed(1)
  for (m in list(quiet(sparse2full(NHEK.chr22)), sim_symmetric(60, 500))) {
    scn <- quiet(SCN(m))
    expect_no_message(SCN(m[rowSums(m) > 0, colSums(m) > 0]))
    expect_equal(unname(sqrt(rowSums(scn^2))), rep(1, nrow(scn)), tolerance = 1e-3)
    expect_equal(unname(sqrt(colSums(scn^2))), rep(1, nrow(scn)), tolerance = 1e-3)
    expect_equal(scn, t(scn), tolerance = 1e-2)
  }
})

test_that('MA_norm uses loess settings', {
  data("HMEC.chr22"); data("NHEK.chr22")
  tab <- create.hic.table(HMEC.chr22, NHEK.chr22, chr = "chr22")
  a <- MA_norm(tab, degree = 1, span = 0.2)
  b <- MA_norm(tab, degree = 2, span = 0.9)
  expect_false(isTRUE(all.equal(a$adj.M, b$adj.M)))
  expect_equal(a$adj.M, a$M - a$mc)
})

test_that('centromere is removed and tables are split', {
  m <- matrix(1, 10, 10)
  m[c(3, 4, 7, 8), ] <- 0
  m[, c(3, 4, 7, 8)] <- 0
  res <- remove_centromere(m)
  expect_equal(res$centromere_loc, c(3, 4))
  expect_equal(dim(res$mat), c(8, 8))

  data("HMEC.chr10"); data("NHEK.chr10")
  arms <- split_centromere(create.hic.table(HMEC.chr10, NHEK.chr10, chr = "chr10"))
  expect_equal(sapply(arms, function(x) x$chr1[1]), c("chr10.1", "chr10.2"))
  no_prefix <- split_centromere(create.hic.table(HMEC.chr10, NHEK.chr10, chr = "10"))
  expect_equal(sapply(no_prefix, nrow), sapply(arms, nrow))
  expect_error(split_centromere(create.hic.table(HMEC.chr10, NHEK.chr10, chr = "chrZ")), "No centromere location")
})
