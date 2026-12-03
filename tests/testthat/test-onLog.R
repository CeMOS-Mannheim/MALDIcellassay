# The fitting reports through onLog when the caller keeps a log file, and on the
# console as before when it does not.

test_that("the fitting reports every feature through onLog", {
  seen <- new.env(parent = emptyenv())
  seen$lines <- list()

  fits <- calculateCurveFit(
    Blank2022intmat, idx = 1:2, verbose = TRUE,
    onLog = function(level, message) {
      seen$lines <- c(seen$lines, list(list(level = level, message = message)))
    }
  )

  expect_length(fits, 2)
  levels <- vapply(seen$lines, function(x) x$level, character(1))
  expect_true(all(levels == "DEBUG"))
  expect_match(seen$lines[[1L]]$message, "^fitting [0-9.]+ \\(1/2\\)$")
  expect_match(seen$lines[[2L]]$message, "^fitting [0-9.]+ \\(2/2\\)$")
})

test_that("a feature without a curve is a warning in the log, not on the console", {
  # a flat feature cannot be fitted: the flat line the package falls back to is
  # reported as a warning line
  intmat <- matrix(1, nrow = 8, ncol = 2,
                   dimnames = list(as.character(c(0, 1, 2, 5, 10, 20, 50, 100)),
                                   c("100.1", "200.2")))

  seen <- new.env(parent = emptyenv())
  seen$lines <- list()

  expect_silent(
    fits <- calculateCurveFit(
      intmat, idx = 1:2, verbose = TRUE,
      onLog = function(level, message) {
        seen$lines <- c(seen$lines, list(list(level = level, message = message)))
      }
    )
  )

  expect_length(fits, 2)
  warnings <- vapply(seen$lines, function(x) identical(x$level, "WARN"), logical(1))
  expect_gte(sum(warnings), 1L)
  expect_match(seen$lines[[which(warnings)[1L]]]$message, "forcing a flat line")
})
