quiet <- suppressMessages

test_that('CNV can be simulated without a centromere', {
  set.seed(1)
  expect_type(quiet(hic_simulate(nrow = 50, CNV.location = c(1, 10), Plot = FALSE)), "list")
  expect_s3_class(sim_matrix(nrow = 50, CNV.location = c(1, 10)), "data.table")
  expect_error(sim_matrix(nrow = 50, CNV.location = c(1, 60)), "outside the bounds")
})

test_that('hic_simulate and sim.other.methods are comparable', {
  set.seed(1)
  i.range <- sample(50, 50, replace = TRUE)
  j.range <- sample(50, 50, replace = TRUE)
  sim <- quiet(hic_simulate(nrow = 50, fold.change = 4, i.range = i.range, j.range = j.range, Plot = FALSE))
  expect_equal(sim$TPR, mean(sim$pvals[sim$truth == 1] < 0.05))
  original <- data.table::copy(sim$sim.table)
  other <- quiet(sim.other.methods(sim$sim.table, i.range = i.range, j.range = j.range, Plot = FALSE))
  # low average expression is filtered
  expect_true(anyNA(other$hic.table$Z))
  expect_equal(other$TPR, mean(other$pvals[other$truth == 1] < 0.05))
  expect_equal(sim$sim.table, original)
})
