mat <- simulate_tads(c(20, 30, 14, 26, 18), gaps = c(7, 25, 60, 61, 90))

test_that("SpectralTAD_Par passes all settings on to SpectralTAD", {
  settings <- list(levels = 2, qual_filter = TRUE, z_clust = TRUE, eigenvalues = 3,
                   min_size = 4, window_size = 40, resolution = 25000,
                   gap_threshold = .7, grange = TRUE)
  # Every shared argument is covered here
  shared <- intersect(names(formals(SpectralTAD)), names(formals(SpectralTAD_Par)))
  expect_setequal(names(settings), setdiff(shared, "chr"))

  seen <- NULL
  local_mocked_bindings(SpectralTAD = function(cont_mat, chr, ...) seen <<- list(...))
  do.call(SpectralTAD_Par, c(list(list(mat), "chr1", cores = 2), settings))
  expect_equal(seen[names(settings)], settings)
})

test_that("SpectralTAD_Par gives the same results as SpectralTAD", {
  par <- quietly(SpectralTAD_Par(list(mat, mat), c("chr1", "chr2"), levels = 2,
                                 labels = c("a", "b"), cores = 2))
  expect_named(par, c("a", "b"))
  expect_equal(par$b, quietly(SpectralTAD(mat, "chr2", levels = 2)))
  gr <- quietly(SpectralTAD_Par(list(mat), "chr1", grange = TRUE, cores = 2))[[1]]
  expect_s4_class(gr, "GRangesList")
})

test_that("SpectralTAD_Par checks resolution", {
  expect_error(quietly(SpectralTAD_Par(list(mat), "chr1", resolution = 300000, cores = 2)),
               "200kb")
})
