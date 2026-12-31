data("rao_chr20_25_rep")

test_that("default window is the 2Mb maximum TAD size", {
  tads <- quietly(SpectralTAD(rao_chr20_25_rep, "chr20", levels = 2))
  # Same TADs as in the README
  expect_equal(tads$Level_1$end[1:4], c(1200000, 2450000, 3525000, 4075000))
  expect_equal(tads$Level_2$end[1:4], c(550000, 675000, 1200000, 1750000))
  explicit <- quietly(SpectralTAD(rao_chr20_25_rep, "chr20", levels = 2, window_size = 80))
  expect_identical(tads, explicit)
})

test_that("previous default window gives the previous number of TADs", {
  tads <- quietly(SpectralTAD(rao_chr20_25_rep, "chr20", window_size = 25))
  expect_equal(nrow(tads$Level_1), 170)
})

test_that("leading eigenvectors are the largest, not the largest in magnitude", {
  eig <- get_eigs(diag(c(-3, 2, 1)), NEig = 2)
  expect_equal(eig$values, c(2, 1))
  expect_equal(abs(eig$vectors), cbind(c(0, 1, 0), c(0, 0, 1)))
})

test_that("bins next to unmapped regions are not skipped", {
  sizes <- rep(c(14, 18, 12, 20), 5)
  set.seed(2)
  gaps <- sort(sample(sum(sizes), round(sum(sizes) * .2)))
  tads <- quietly(SpectralTAD(simulate_tads(sizes, gaps), "chr1", window_size = 25))
  expect_gt(sum(widths(tads$Level_1)) / sum(sizes), .9)
})
