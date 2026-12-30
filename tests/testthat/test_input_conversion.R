make_bedpe <- function(sparse, chr) {
  sparse <- as.data.frame(sparse)
  data.frame(chr1 = chr, start1 = sparse[, 1], end1 = sparse[, 1] + 5e5,
             chr2 = chr, start2 = sparse[, 2], end2 = sparse[, 2] + 5e5,
             IF = sparse[, 3])
}

test_that('cooler2bedpe uses zero-based bin ids', {
  path <- tempfile(fileext = ".cool")
  on.exit(unlink(path))
  rhdf5::h5createFile(path)
  rhdf5::h5createGroup(path, "bins")
  rhdf5::h5createGroup(path, "pixels")
  # two chromosomes with three bins each
  rhdf5::h5write(rep(c("chr1", "chr2"), each = 3), path, "bins/chrom")
  rhdf5::h5write(rep(c(0L, 100L, 200L), 2), path, "bins/start")
  rhdf5::h5write(rep(c(100L, 200L, 300L), 2), path, "bins/end")
  rhdf5::h5write(c(0L, 0L, 1L, 2L, 2L, 3L, 5L), path, "pixels/bin1_id")
  rhdf5::h5write(c(0L, 1L, 2L, 2L, 3L, 3L, 5L), path, "pixels/bin2_id")
  rhdf5::h5write(c(11L, 12L, 23L, 33L, 34L, 44L, 66L), path, "pixels/count")
  dat <- cooler2bedpe(path)

  expect_equal(as.vector(dat$cis$chr1$start1), c(0, 0, 100, 200))
  expect_equal(as.vector(dat$cis$chr1$start2), c(0, 100, 200, 200))
  expect_equal(as.vector(dat$cis$chr1$IF), c(11, 12, 23, 33))
  expect_equal(as.vector(dat$cis$chr2$start1), c(0, 200))
  expect_equal(as.vector(dat$cis$chr2$IF), c(44, 66))
  expect_equal(as.vector(dat$trans$IF), 34)
})

test_that('hicpro2bedpe maps bin ids to coordinates', {
  mat <- data.frame(i = c(1, 1, 3), j = c(1, 2, 4), IF = c(5, 6, 7))
  bed <- data.frame(chr = rep(c("chr1", "chr2"), each = 2), start = c(0, 100), end = c(100, 200), id = 1:4)
  dat <- hicpro2bedpe(mat, bed)
  expect_equal(dat$cis$chr1$start2, c(0, 100))
  expect_equal(dat$cis$chr2$start2, 100)
  expect_equal(nrow(dat$trans), 0)
})

test_that('create.hic.table accepts only one chromosome', {
  data("HMEC.chr22"); data("NHEK.chr22"); data("HMEC.chr10"); data("NHEK.chr10")
  data("hmec.IS")
  hmec22 <- make_bedpe(HMEC.chr22, "chr22")
  hmec <- rbind(make_bedpe(HMEC.chr10, "chr10"), hmec22)
  nhek <- rbind(make_bedpe(NHEK.chr10, "chr10"), make_bedpe(NHEK.chr22, "chr22"))
  expect_error(create.hic.table(hmec, nhek), "more than one chromosome")
  expect_error(create.hic.table(hmec22, make_bedpe(NHEK.chr10, "chr10")), "different chromosomes")
  # differences in the chromosome naming style are allowed
  expect_equal(nrow(create.hic.table(hmec22, make_bedpe(NHEK.chr22, "22"))),
               nrow(create.hic.table(HMEC.chr22, NHEK.chr22, chr = "chr22")))
  trans <- hmec22
  trans$chr2[1] <- "chr10"
  expect_error(create.hic.table(trans, hmec22), "intra-chromosomal")

  gr <- GenomicRanges::GRanges(rep(c("chr1", "chr2"), each = 2),
                               IRanges::IRanges(rep(c(1, 101), 2), width = 100))
  gi <- InteractionSet::GInteractions(gr, gr)
  gi$IF <- 1:4
  expect_error(create.hic.table(gi, gi), "more than one chromosome")
  expect_error(create.hic.table(hmec.IS, gi[1:2]), "different chromosomes")
})

test_that('exclude.regions removes overlapping bins only', {
  data("HMEC.chr22"); data("NHEK.chr22")
  full <- create.hic.table(HMEC.chr22, NHEK.chr22, chr = "chr22")
  # the second region overlaps less than 20% of its bin
  exclude <- data.frame(chr = "chr22", start = c(2e7, 3.01e7), end = c(2.05e7, 3.015e7))
  tab <- suppressMessages(create.hic.table(HMEC.chr22, NHEK.chr22, chr = "chr22", exclude.regions = exclude))
  expect_equal(tab, full[start1 != 2e7 & start2 != 2e7])
})
