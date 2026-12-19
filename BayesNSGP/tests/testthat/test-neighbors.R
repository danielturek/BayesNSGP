test_that("computeNeighbors returns a well-formed Vecchia-type ordering", {
  set.seed(3)
  M <- 30
  k <- 5
  coords <- matrix(runif(2 * M), ncol = 2)

  nb <- computeNeighbors(coords, k = k, proj = 4326)

  expect_equal(dim(nb$neighbor_idx),  c(M, k))
  expect_equal(dim(nb$coords_sorted), c(M, 2))
  expect_equal(dim(nb$edist_sorted),  c(M, M))

  # Locations are ordered by x-coordinate.
  expect_equal(nb$coords_sorted[, 1], sort(nb$coords_sorted[, 1]))

  # The first location precedes everything else, so it has no neighbors.
  expect_true(all(nb$neighbor_idx[1, ] == 0))

  # From the (k+2)-th location on, every neighbor slot should be filled, and
  # every neighbor index must refer to an earlier location in the sorted
  # order -- the defining property of a Vecchia-type ordering that makes the
  # NNGP a valid, triangular factorisation.
  for (i in (k + 2):M) {
    idx <- nb$neighbor_idx[i, ]
    expect_true(all(idx > 0))
    expect_true(all(idx < i))
    expect_length(unique(idx), k)
  }
})

test_that("computeNeighbors returns the permutation that sorts the input", {
  set.seed(4)
  M <- 25; k <- 4
  coords <- matrix(runif(2 * M), ncol = 2)
  y <- rnorm(M)
  nb <- computeNeighbors(coords, k = k, proj = 4326)

  # `order` is a permutation of 1:M and reproduces the sorted coordinates
  expect_equal(sort(nb$order), 1:M)
  expect_equal(unname(coords[nb$order, ]), unname(as.matrix(nb$coords_sorted)))

  # the sorted data can be mapped back to the input order
  y_sorted <- y[nb$order]
  expect_equal(y_sorted[order(nb$order)], y)
  back <- numeric(M); back[nb$order] <- y_sorted
  expect_equal(back, y)

  # distances in the sorted order agree with distances computed on reordered input
  d_in <- as.matrix(sf::st_distance(sf::st_as_sf(data.frame(x = coords[, 1], y = coords[, 2]),
                                                 coords = c("x", "y"), crs = 4326)))
  expect_equal(unname(nb$edist_sorted), unname(d_in[nb$order, nb$order]), tolerance = 1e-8)
})

test_that("order agrees with an id column carried through the sorting (vignette approach)", {
  set.seed(5)
  M <- 20; k <- 3
  df <- data.frame(x = runif(M), y = runif(M), id = 1:M)
  y <- rnorm(M)
  nb <- computeNeighbors(df, k = k, proj = 4326)
  expect_equal(nb$order, nb$coords_sorted$id)
  expect_equal(y[nb$order], y[match(nb$coords_sorted$id, df$id)])
})

test_that("order is stable for ties in the x-coordinate", {
  coords <- cbind(x = c(2, 1, 1, 3, 1), y = c(0.1, 0.2, 0.3, 0.4, 0.5))
  nb <- computeNeighbors(coords, k = 2, proj = 4326)
  expect_equal(nb$order, c(2, 3, 5, 1, 4))   # ties keep their input order
})
