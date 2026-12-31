test_that("sub-TADs are called when all TADs are of the same size", {
  tads <- quietly(SpectralTAD(simulate_tads(rep(20, 6)), "chr1", levels = 2, window_size = 25))
  expect_equal(widths(tads$Level_1), rep(20, 6))
  expect_named(tads, c("Level_1", "Level_2"))
})

test_that("sub-TADs are called when only one TAD is separable", {
  tads <- quietly(SpectralTAD(simulate_tads(c(rep(9, 8), 40)), "chr1", levels = 2))
  # TADs are separable when they span more than twice the minimum size of 5 bins
  separable <- widths(tads$Level_1) > 10
  expect_equal(sum(separable), 1)
  # TADs that cannot be separated are kept
  expect_true(all(tads$Level_1$start[!separable] %in% tads$Level_2$start))
})

test_that("levels are kept when no TAD is separable", {
  tads <- quietly(SpectralTAD(simulate_tads(rep(9, 12)), "chr1", levels = 3))
  expect_equal(tads$Level_3$start, tads$Level_1$start)
})

test_that("invalid levels are rejected", {
  mat <- simulate_tads(rep(20, 5))
  for (levels in list(0, -1, 1.5, NA, "2", 1:2)) {
    expect_error(quietly(SpectralTAD(mat, "chr1", levels = levels)), "levels must be")
  }
})

test_that("sub-TADs use gap_threshold and eigenvalues", {
  seen <- list()
  original <- .windowedSpec
  local_mocked_bindings(.windowedSpec = function(...) {
    seen[[length(seen) + 1]] <<- list(...)
    original(...)
  })
  quietly(SpectralTAD(simulate_tads(rep(20, 6)), "chr1", levels = 2,
                      gap_threshold = .8, eigenvalues = 3))
  expect_gt(length(seen), 1)
  expect_true(all(vapply(seen, function(x) x$gap_threshold == .8, logical(1))))
  expect_true(all(vapply(seen, function(x) x$eigenvalues == 3, logical(1))))
})
