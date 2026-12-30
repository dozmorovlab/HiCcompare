get_table <- function(...) {
  data("HMEC.chr22", envir = environment())
  data("NHEK.chr22", envir = environment())
  create.hic.table(HMEC.chr22, NHEK.chr22, chr = "chr22", ...)
}
quiet <- suppressMessages

test_that('all interactions are kept once for any number of distances', {
  for (dist in c(1, 3, 5, 6, 10)) {
    # loess warns about near singularities with few distances
    tab <- suppressWarnings(quiet(hic_loess(get_table(subset.dist = dist), span = 0.8)))
    set.seed(1)
    for (res in list(quiet(hic_compare(tab)), hic_diff(tab, iterations = 100))) {
      expect_equal(nrow(res), nrow(tab))
      expect_false(anyDuplicated(res[, c("start1", "start2")]) > 0)
    }
  }
})

test_that('p-values are adjusted per distance, pooling the top 15%', {
  res <- quiet(hic_compare(hic_loess(get_table(), span = 0.3)))
  dists <- sort(unique(res$D))
  pooled <- res$D > dists[ceiling(0.85 * length(dists))]
  tested <- !is.na(res$Z)
  one <- res$D == 3 & tested
  expect_equal(res$p.adj[one], p.adjust(res$p.value[one], "fdr"))
  expect_equal(res$p.adj[pooled & tested], p.adjust(res$p.value[pooled & tested], "fdr"))
  expect_true(all(res$p.adj[!tested] == 1))
})

test_that('no missing p-values without distance adjustment', {
  res <- quiet(hic_compare(hic_loess(get_table(), span = 0.3), adjust.dist = FALSE))
  expect_false(anyNA(res$p.value))
  expect_false(anyNA(res$p.adj))
  expect_false(anyNA(manhattan_plot(res)$data$count))
})

test_that('input tables are not modified', {
  tab <- get_table()
  original <- data.table::copy(tab)
  norm <- quiet(hic_loess(tab, span = 0.1))
  expect_equal(tab, original)
  quiet(MA_norm(tab))
  expect_equal(tab, original)
  # rerunning normalization updates the correction factor
  expect_equal(quiet(hic_loess(norm, span = 0.9))$mc, quiet(hic_loess(tab, span = 0.9))$mc)
  original <- data.table::copy(norm)
  quiet(hic_compare(norm))
  hic_diff(norm, iterations = 100)
  expect_equal(norm, original)
})

test_that('BP_param is used', {
  tabs <- list(get_table(), get_table())
  tabs <- quiet(hic_loess(tabs, span = 0.3))
  serial <- BiocParallel::SerialParam()
  expect_equal(quiet(hic_compare(tabs, parallel = TRUE, BP_param = serial)), quiet(hic_compare(tabs)))
  expect_error(quiet(hic_compare(tabs, parallel = TRUE, BP_param = "wrong")))
})

test_that('filter_params reports true and false positive rates', {
  pdf(NULL)
  on.exit(dev.off())
  tab <- quiet(hic_loess(get_table(), span = 0.3))
  set.seed(1)
  res <- quiet(filter_params(tab, numChanges = 300, FC = 3))
  expect_equal(res$A.min, 1:50)
  expect_false(anyNA(res))
  # few false positives among a large number of unchanged interactions
  expect_true(all(res$FPR < 0.05))
  # changes with low A cannot be detected after filtering them out
  expect_true(res$TPR[50] < max(res$TPR) & max(res$TPR) > 0.3)
  # a fractional fold change is not truncated to 1
  set.seed(1)
  expect_true(max(quiet(filter_params(tab, FC = 1.9))$TPR) > 0)
})

test_that('manhattan_plot counts each interaction once per region', {
  res <- data.table::data.table(chr1 = "chr1", start1 = c(0, 0, 100), start2 = c(0, 100, 200),
                                p.value = c(0.001, 0.001, 0.5), p.adj = c(0.01, 0.9, 0.9))
  expect_equal(manhattan_plot(res)$data$count, c(1, 0, 0))
  expect_equal(manhattan_plot(res, adj.p = FALSE)$data$count, c(2, 1, 0))
})
