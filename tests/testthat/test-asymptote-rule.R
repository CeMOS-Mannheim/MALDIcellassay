# Eine Asymptote, die ausserhalb der gemessenen Konzentrationen liegt, ist eine
# Extrapolation. Sie wird als NA gemeldet, und damit sind log2FC, V' und CRS NA.

makeIntmat <- function() {
  x <- 10^seq(-9, -3, length.out = 12)
  logx <- log10(x)

  # eine richtige Kurve: beide Plateaus liegen im Messbereich
  proper <- 0.1 + 0.9 / (1 + 10^(2 * (logx + 6)))
  # eine flache Rampe: linear im log, die Asymptoten liegen weit ausserhalb
  ramp <- 0.1 + 0.9 * (logx + 9) / 6
  # eine fallende Kurve, die beide Plateaus erreicht
  falling <- 1 - 0.9 / (1 + 10^(2 * (logx + 6)))

  intmat <- cbind(proper, ramp, falling)
  colnames(intmat) <- c("500.1", "600.2", "700.3")
  rownames(intmat) <- as.character(x)
  intmat
}

test_that("a curve that reaches both asymptotes is accepted", {
  fits <- calculateCurveFit(makeIntmat(), idx = 1, verbose = FALSE)
  reached <- MALDIcellassay:::.asymptoteReached(fits[[1]]$model)

  expect_true(all(reached))
  expect_false(is.na(calculateFC(fits[[1]]$model)))
})

test_that("a curve that does not reach its asymptotes has no fold change", {
  fits <- calculateCurveFit(makeIntmat(), idx = 2, verbose = FALSE)
  reached <- MALDIcellassay:::.asymptoteReached(fits[[1]]$model)

  expect_false(all(reached))
  expect_true(is.na(calculateFC(fits[[1]]$model)))
})

test_that("a falling curve counts as reached", {
  # its lowest fitted value belongs to the upper asymptote, so the comparison
  # must not depend on the direction of the curve
  fits <- calculateCurveFit(makeIntmat(), idx = 3, verbose = FALSE)
  reached <- MALDIcellassay:::.asymptoteReached(fits[[1]]$model)

  expect_true(all(reached))
  expect_false(is.na(calculateFC(fits[[1]]$model)))
})
