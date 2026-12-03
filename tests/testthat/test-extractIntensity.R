# extractIntensity() builds pseudo peaks for the single spectra from the m/z of
# the average spectrum. A spectrum without peaks - or an empty m/z vector - used
# to make it fail with "replacement has length zero", which named neither the
# function nor the data.

makePeaks <- function(mass, intensity = rep(100, length(mass))) {
  MALDIquant::createMassPeaks(mass = mass, intensity = intensity,
                              snr = rep(5, length(mass)))
}

makeSpec <- function(mass, intensity = rep(10, length(mass))) {
  MALDIquant::createMassSpectrum(mass = mass, intensity = intensity)
}

test_that("an empty m/z vector gives an empty result instead of an error", {
  peaks <- list(makePeaks(c(100, 200)), makePeaks(c(100, 200)))
  spec <- list(makeSpec(c(100, 200)), makeSpec(c(100, 200)))

  out <- expect_silent(extractIntensity(mz = numeric(0), peaks = peaks, spec = spec,
                                        tol = 0.1))
  expect_length(out, 2L)
  expect_equal(MALDIquant::mass(out[[1]]), numeric(0))
})

test_that("a spectrum without peaks takes the intensity from the spectrum", {
  peaks <- list(makePeaks(numeric(0)), makePeaks(c(100, 200)))
  spec <- list(makeSpec(c(100, 200), c(7, 8)), makeSpec(c(100, 200), c(1, 2)))

  out <- extractIntensity(mz = c(100, 200), peaks = peaks, spec = spec, tol = 0.1)

  # no peak close by -> the intensity of the spectrum is used
  expect_equal(MALDIquant::intensity(out[[1]]), c(7, 8))
  # a peak close by wins
  expect_equal(MALDIquant::intensity(out[[2]]), c(100, 100))
})

test_that("a peak without an SNR gives NA instead of an error", {
  peaks <- list(MALDIquant::createMassPeaks(mass = c(100, 200),
                                            intensity = c(5, 6)))
  spec <- list(makeSpec(c(100, 200)))

  out <- extractIntensity(mz = c(100, 200), peaks = peaks, spec = spec, tol = 0.1)

  expect_equal(MALDIquant::intensity(out[[1]]), c(5, 6))
  expect_true(all(is.na(MALDIquant::snr(out[[1]]))))
})

test_that("the extracted intensities are unchanged for a normal spectrum", {
  data(Blank2022peaks)
  data(Blank2022spec)

  out <- extractIntensity(mz = c(409, 423, 440), peaks = Blank2022peaks,
                          spec = Blank2022spec, tol = 0.2)

  expect_length(out, length(Blank2022peaks))
  expect_equal(MALDIquant::mass(out[[1]]), c(409, 423, 440))
  expect_length(MALDIquant::intensity(out[[1]]), 3L)
})
