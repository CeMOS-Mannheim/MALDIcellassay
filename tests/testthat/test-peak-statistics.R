test_that("a single index keeps the m/z of its feature", {
  data(Blank2022intmat)

  one <- calculateCurveFit(Blank2022intmat, idx = 5, verbose = FALSE)
  expect_length(one, 1L)
  expect_equal(names(one), colnames(Blank2022intmat)[5])

  two <- calculateCurveFit(Blank2022intmat, idx = c(3, 5), verbose = FALSE)
  expect_equal(names(two), colnames(Blank2022intmat)[c(3, 5)])
})

test_that("the statistics of a single feature are not empty", {
  data(Blank2022intmat)
  data(Blank2022peaks)
  data(Blank2022spec)

  one <- calculateCurveFit(Blank2022intmat, idx = 5, verbose = FALSE)
  stats <- calculatePeakStatistics(one, Blank2022peaks, Blank2022spec)

  expect_gt(nrow(stats), 0L)
  expect_equal(length(unique(stats$mz)), 1L)
})

test_that("fits whose names do not match the matrix are reported", {
  data(Blank2022intmat)
  data(Blank2022peaks)
  data(Blank2022spec)

  fits <- calculateCurveFit(Blank2022intmat, idx = 5, verbose = FALSE)
  names(fits) <- "409"

  expect_error(
    calculatePeakStatistics(fits, Blank2022peaks, Blank2022spec),
    "does not contain"
  )
})
