# Contact matrix with known TADs: block sizes in bins, bins in 'gaps' are unmapped
simulate_tads <- function(sizes, gaps = integer(0), resolution = 25000,
                          inside = 60, outside = 2) {
  set.seed(1)
  n <- sum(sizes)
  tad <- rep(seq_along(sizes), sizes)
  distance <- abs(outer(seq_len(n), seq_len(n), "-"))
  means <- (outer(tad, tad, "==") * inside + outside) / (1 + distance * .05)
  mat <- matrix(rpois(n * n, means), n)
  mat[lower.tri(mat)] <- t(mat)[lower.tri(mat)]
  mat[gaps, ] <- 0
  mat[, gaps] <- 0
  colnames(mat) <- format((seq_len(n) - 1) * resolution, scientific = FALSE, trim = TRUE)
  mat
}

# Run without the progress messages
quietly <- function(expr) suppressMessages(expr)

# TAD widths in bins
widths <- function(tads, resolution = 25000) (tads$end - tads$start) / resolution
