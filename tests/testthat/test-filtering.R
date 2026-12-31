data("rao_chr20_25_rep")

test_that("quality filtering works together with z_clust", {
  all_tads <- quietly(SpectralTAD(rao_chr20_25_rep, "chr20", z_clust = TRUE))$Level_1
  filtered <- quietly(SpectralTAD(rao_chr20_25_rep, "chr20", z_clust = TRUE, qual_filter = TRUE))$Level_1
  expect_lt(nrow(filtered), nrow(all_tads))
  expect_true(all(filtered$Sil_Score > .15))
  expect_true(all(filtered$start %in% all_tads$start))
})

test_that("quality filtering accepts bin names in scientific notation", {
  mat <- simulate_tads(rep(20, 6))
  expected <- quietly(SpectralTAD(mat, "chr1", qual_filter = TRUE))
  colnames(mat) <- as.character(as.numeric(colnames(mat)))
  colnames(mat)[5] <- "1e+05"
  expect_equal(quietly(SpectralTAD(mat, "chr1", qual_filter = TRUE)), expected)
})

test_that("quality filtering applies to sub-TADs", {
  tads <- quietly(SpectralTAD(rao_chr20_25_rep, "chr20", levels = 2, qual_filter = TRUE))
  scores <- tads$Level_2$Sil_Score
  expect_true(all(is.na(scores) | scores > .15))
})

test_that("an empty result has the usual columns", {
  mat <- simulate_tads(rep(20, 5))
  mat[] <- 0
  tads <- quietly(SpectralTAD(mat, "chr1", levels = 2))
  expect_equal(nrow(tads$Level_2), 0)
  expect_named(tads$Level_1, c("chr", "start", "end", "Level"))
})
