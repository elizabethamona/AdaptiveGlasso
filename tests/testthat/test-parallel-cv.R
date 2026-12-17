test_that("Serial and parallel cross-validation agree", {

  set.seed(123)
  x <- scale(matrix(rnorm(19 * 41), nrow = 19))

  serial <- adaptive_glasso(
    x, lambda = NULL, seed = 123L,
    standardize = FALSE,
    penalize_diagonal = FALSE,
    cores = 1L
  )

  parallel <- adaptive_glasso(
    x, lambda = NULL, seed = 123L,
    standardize = FALSE,
    penalize_diagonal = FALSE,
    cores = 2L
  )

  # Verify correct fold sizes
  expect_equal(lengths(serial$cv$folds), c(3, 4, 4, 4, 4))

  # Verify every observation is validated exactly once
  expect_identical(
    sort(unlist(serial$cv$folds)),
    seq_len(nrow(x))
  )

  # Verify reproducible fold allocation
  expect_identical(serial$cv$folds, parallel$cv$folds)

  # Verify cross-validation errors
  expect_equal(serial$cv$CV.error, parallel$cv$CV.error)

  # Verify selected lambda
  expect_equal(serial$lambda, parallel$lambda)

  # Verify final precision matrices
  expect_equal(serial$precision, parallel$precision)

  # Verify network adjacency matrices
  expect_equal(serial$adjacency, parallel$adjacency)
})
