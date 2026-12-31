mat <- simulate_tads(c(20, 30, 14, 26, 18))
expected <- quietly(SpectralTAD(mat, "chr1", levels = 2))

test_that("all input types give the same TADs", {
  start <- as.numeric(colnames(mat))
  bed <- data.frame(chr = "chr1", start = start, end = start + 25000)
  wide <- cbind(bed, mat)
  upper <- which(upper.tri(mat, diag = TRUE), arr.ind = TRUE)
  sparse <- data.frame(start[upper[, 1]], start[upper[, 2]], mat[upper])
  inputs <- list(data.frame(mat, check.names = FALSE), dplyr::as_tibble(as.data.frame(mat)),
                 Matrix::Matrix(mat, sparse = TRUE), wide, dplyr::as_tibble(wide), sparse,
                 dplyr::as_tibble(sparse, .name_repair = "unique"), as.matrix(sparse))
  for (input in inputs) {
    expect_equal(quietly(SpectralTAD(input, "chr1", levels = 2)), expected)
  }
})

test_that("missing or non-numeric bin names give a clear error", {
  bad <- unname(mat)
  expect_error(quietly(SpectralTAD(bad, "chr1")), "start coordinates of the bins")
  colnames(bad) <- paste0("X", colnames(mat))
  expect_error(quietly(SpectralTAD(bad, "chr1", resolution = 25000)), "start coordinates of the bins")
})

test_that("sparse matrices are converted as in HiCcompare", {
  sparse <- data.frame(c(50000, 50000, 1e5, 2e5), c(50000, 1e5, 2e5, 2e5), c(5, 3, NA, 7))
  full <- quietly(.sparse2full(sparse))
  # The bin at 150000 is absent from the data
  expect_equal(colnames(full), c("50000", "100000", "150000", "200000"))
  expect_true(isSymmetric(full))
  expect_equal(sum(full), 5 + 2 * 3 + 7)
  skip_if_not_installed("HiCcompare")
  expect_equal(unname(full), unname(quietly(HiCcompare::sparse2full(sparse))))
})

test_that("GRanges are 1-based and do not overlap", {
  gr <- quietly(SpectralTAD(mat, "chr1", grange = TRUE))$Level_1
  expect_equal(GenomicRanges::start(gr), expected$Level_1$start + 1)
  expect_equal(GenomicRanges::end(gr), expected$Level_1$end)
  expect_equal(gr$Level, expected$Level_1$Level)
})

test_that("bedpe output has a color and plain coordinates at every level", {
  path <- tempfile(fileext = ".bedpe")
  on.exit(unlink(path))
  quietly(SpectralTAD(mat, "chr1", levels = 9, out_format = "bedpe", out_path = path))
  bedpe <- read.table(path, sep = "\t", colClasses = "character")
  expect_equal(ncol(bedpe), 11)
  expect_true(all(grepl("^[0-9]+,[0-9]+,[0-9]+$", bedpe$V11)))
  expect_true(all(grepl("^[0-9]+$", unlist(bedpe[, c(2, 3, 5, 6)]))))
})

test_that("user options are restored", {
  old <- options(scipen = 3)
  on.exit(options(old))
  quietly(SpectralTAD(mat, "chr1"))
  expect_equal(getOption("scipen"), 3)
})
