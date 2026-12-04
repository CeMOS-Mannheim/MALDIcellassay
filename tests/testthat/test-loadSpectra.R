test_that("Spectra loading works bruker format", {
  dataDir <- system.file("extdata", package="MALDIcellassay")
  unzip(file.path(dataDir, "example-raw-spectra.zip"))
  s <- loadSpectra("example-raw-spectra/", verbose = TRUE)
  unlink("example-raw-spectra/", recursive = TRUE)
  
  nm <- as.numeric(names(s))
  
  expect_true(length(nm) == 1)
  expect_true(all(is.numeric(nm)))
  expect_true(MALDIquant::isMassSpectrumList(s))
  expect_true(length(MALDIquant::intensity(s[[1]])) > 1)
})

test_that("Spectra loading works mzML format", {
  dataDir <- system.file("extdata", package="MALDIcellassay")
  s <- loadSpectraMzML(file.path(dataDir, "Koch2024mzML"), verbose = TRUE)
  
  nm <- as.numeric(names(s))
  
  expect_true(length(nm) == 1)
  expect_true(all(is.numeric(nm)))
  expect_true(MALDIquant::isMassSpectrumList(s))
  expect_true(length(MALDIquant::intensity(s[[1]])) > 1)
})

test_that("a spectrum file that cannot be read is named", {
  dataDir <- system.file("extdata", "Koch2024mzML", package = "MALDIcellassay")
  skip_if(!dir.exists(dataDir), "no mzML example data")

  source_file <- list.files(dataDir, pattern = "\\.mzML$", full.names = TRUE)[1L]
  raw <- readBin(source_file, "raw", n = file.size(source_file))

  dir <- file.path(tempdir(), "m2ara-broken-mzml")
  unlink(dir, recursive = TRUE)
  dir.create(dir, recursive = TRUE)
  on.exit(unlink(dir, recursive = TRUE), add = TRUE)
  # a truncated file: the parser stops in the middle of the binary data
  writeBin(raw[1:(length(raw) %/% 3)], file.path(dir, "broken.mzML"))

  expect_error(loadSpectraMzML(dir, verbose = FALSE), "cannot read broken\\.mzML")
})