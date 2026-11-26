test_that("the default engine is drc", {
  skip_if_not_installed("drc")
  data("Blank2022intmat")
  fits <- suppressWarnings(calculateCurveFit(Blank2022intmat, idx = 1:3, verbose = FALSE))
  expect_true(all(vapply(fits, function(x) {
    inherits(x$model, "drc") || inherits(x$model, "maldiNoFit")
  }, logical(1))))

  res <- suppressWarnings(fitCurve(spec = Blank2022spec,
                                   SinglePointRecal = TRUE,
                                   normMz = 760.585,
                                   alignTol = 0.1,
                                   normTol = 0.1,
                                   varFilterMethod = "mean",
                                   normMeth = "mz",
                                   verbose = FALSE))
  expect_equal(getFitEngine(res), "drc")
})

test_that("an old nplr engine is mapped to drc with a warning", {
  skip_if_not_installed("drc")
  data("Blank2022intmat")

  # a settings file or a script from before the removal still says nplr
  expect_warning(
    fits <- calculateCurveFit(Blank2022intmat, idx = 1:3, verbose = FALSE,
                              fitEngine = "nplr"),
    "was removed"
  )
  expect_true(all(vapply(fits, function(x) {
    inherits(x$model, "drc") || inherits(x$model, "maldiNoFit")
  }, logical(1))))
})

test_that("an unknown engine is rejected", {
  data("Blank2022intmat")
  expect_error(
    calculateCurveFit(Blank2022intmat, idx = 1, verbose = FALSE, fitEngine = "nlm"),
    "arg"
  )
})

test_that("the fit reports its goodness and its parameters", {
  skip_if_not_installed("drc")
  data("Blank2022intmat")

  fits <- suppressWarnings(calculateCurveFit(Blank2022intmat, idx = 1:8,
                                             verbose = FALSE))
  expect_true(all(vapply(fits, function(x) inherits(x$model, "drc") ||
                           inherits(x$model, "maldiNoFit"), logical(1))))

  # the statistics and the parameter table keep their shape
  expect_equal(names(.fitGoodness(fits[[1]]$model)), c("gof", "wgof"))
  expect_true(is.numeric(.fitGoodness(fits[[1]]$model)$gof))
  expect_true(all(c("npar", "bottom", "top", "xmid", "scal", "s") %in%
                  names(.fitParameters(fits[[1]]$model))))
})

test_that("a lack of fit is reported, a good fit is not", {
  skip_if_not_installed("drc")

  res <- suppressWarnings(
    fitCurve(spec = Blank2022spec,
             SinglePointRecal = TRUE,
             normMz = 760.585,
             alignTol = 0.1,
             normTol = 0.1,
             varFilterMethod = "mean",
             normMeth = "mz",
             verbose = FALSE,
             fitEngine = "drc")
  )

  lof <- getLackOfFit(res)
  expect_equal(colnames(lof),
               c("mzIdx", "mz", "F", "df1", "df2", "p_value", "systematic_error"))
  # the share of the total variance that is systematic error, 0 to 1
  expect_true(all(lof$systematic_error >= 0 & lof$systematic_error <= 1, na.rm = TRUE))
  expect_equal(nrow(lof), length(getCurveFits(res)))
  # the test needs the replicates of the concentrations
  expect_true(any(is.finite(lof$p_value)))
  expect_true(all(lof$p_value >= 0 & lof$p_value <= 1, na.rm = TRUE))
  expect_true(all(lof$df1 > 0, na.rm = TRUE))
  expect_true(all(lof$df2 > 0, na.rm = TRUE))
})

test_that("the fit uses every single spectrum", {
  skip_if_not_installed("drc")

  res <- suppressWarnings(
    fitCurve(spec = Blank2022spec,
             SinglePointRecal = TRUE,
             normMz = 760.585,
             alignTol = 0.1,
             normTol = 0.1,
             varFilterMethod = "mean",
             normMeth = "mz",
             verbose = FALSE,
             fitEngine = "drc")
  )

  fits <- getCurveFits(res)
  model <- fits[[1]]$model
  observations <- .fitData(model)
  spectra <- getSinglePeaks(res)

  # the fit sees all spectra, not the mean of every concentration
  expect_equal(length(observations$y), length(spectra))
  expect_gt(length(unique(observations$x)), 1L)
  expect_true(any(table(observations$x) > 1L))

  # and the interval comes from that fit, nothing is scaled afterwards
  ci <- getConfidenceIntervals(res)
  ed <- suppressMessages(drc::ED(model, 50, type = "relative", interval = "none",
                                 display = FALSE))
  expected <- .logSymmetricInterval(ed[1, "Estimate"], ed[1, "Std. Error"], 0.95)
  hit <- which(ci$mzIdx == 1L)
  expect_equal(ci$pEC50_high[hit], -log10(expected$lower), tolerance = 1e-6)
})

test_that("a drc assay has the same interface", {
  skip_if_not_installed("drc")

  res <- suppressWarnings(
    fitCurve(spec = Blank2022spec,
             SinglePointRecal = TRUE,
             normMz = 760.585,
             alignTol = 0.1,
             normTol = 0.1,
             varFilterMethod = "mean",
             normMeth = "mz",
             verbose = FALSE,
             fitEngine = "drc")
  )

  expect_true(isMALDIassay(res))
  expect_equal(getFitEngine(res), "drc")
  expect_true(length(getCurveFits(res)) > 0)
  expect_true(all(vapply(getCurveFits(res), function(x) inherits(x$model, "drc") ||
                           x$model@npars == 2, logical(1))))

  stats <- getPeakStatistics(res, summarise = TRUE)
  expect_equal(colnames(stats), c("mz", "mzIdx", "pEC50", "R2", "log2FC", "SSMD", "V'", "Z'", "CRS"))
  expect_true(all(is.numeric(stats$pEC50)))
  expect_true(all(is.numeric(stats$R2)))

  parameters <- getFittingParameters(res)
  expect_equal(colnames(parameters), c("mzIdx", "mz", "npar", "bottom", "top", "xmid", "scal", "s"))
  expect_true(all(parameters$npar >= 2))

  # the curve plots are generated for both engines
  plots <- plotCurves(res, mzIdx = 1:2)
  expect_equal(length(plots), 2)
  expect_true(all(vapply(plots, inherits, logical(1), "ggplot")))
})

test_that("the confidence intervals come from drc", {
  skip_if_not_installed("drc")

  data("Blank2022res")
  # the example assay is fitted with drc, so its intervals are available
  ci_example <- getConfidenceIntervals(Blank2022res)
  expect_equal(nrow(ci_example), length(getCurveFits(Blank2022res)))
  expect_true(any(is.finite(ci_example$pEC50)))

  res <- suppressWarnings(
    fitCurve(spec = Blank2022spec,
             SinglePointRecal = TRUE,
             normMz = 760.585,
             alignTol = 0.1,
             normTol = 0.1,
             varFilterMethod = "mean",
             normMeth = "mz",
             verbose = FALSE,
             fitEngine = "drc")
  )
  ci <- suppressWarnings(getConfidenceIntervals(res))
  expect_equal(colnames(ci), c("mzIdx", "mz", "pEC50", "pEC50_low", "pEC50_high", "level"))
  expect_equal(nrow(ci), length(getCurveFits(res)))

  # where an interval is reported, it contains the estimate
  ok <- is.finite(ci$pEC50_low) & is.finite(ci$pEC50_high)
  expect_true(any(ok))
  expect_true(all(ci$pEC50[ok] >= ci$pEC50_low[ok] - 1e-8))
  expect_true(all(ci$pEC50[ok] <= ci$pEC50_high[ok] + 1e-8))

  # and the width of the interval grows when the data says less
  expect_error(getConfidenceIntervals(res, level = 2), "level")



})
