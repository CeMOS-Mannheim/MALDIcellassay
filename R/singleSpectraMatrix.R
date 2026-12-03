#' Intensity matrix of the single spectra
#'
#' @param peaks A `MassPeaksList` with one entry per spectrum, its peaks at the
#'              m/z values that are fitted (see \code{\link{fitCurve}}), and the
#'              concentration of the spectrum as its name.
#'
#' @details
#' The intensities of every single spectrum, one row per spectrum, so the matrix
#' can be fitted with `calculateCurveFit(conc = )`: every spectrum then enters
#' the fit with weight one instead of its concentration mean.
#'
#' `fitCurve()` and the processing of M2ara fit on this matrix. The mean of a
#' concentration scatters less than the spectra it came from, so a covariance
#' computed from the means is too narrow by about the number of replicates - the
#' interval of the effect concentration would be, too.
#'
#' @return
#' A matrix with one row per spectrum and one column per m/z value, the
#' concentrations as the attribute `conc`.
#' @export
#'
#' @importFrom MALDIquant intensityMatrix metaData
#' @examples
#' data(Blank2022res)
#' head(singleSpectraMatrix(MALDIcellassay::getSinglePeaks(Blank2022res)))
singleSpectraMatrix <- function(peaks) {
  if (length(peaks) == 0L) {
    stop("peaks must not be empty.\n")
  }

  matrix <- MALDIquant::intensityMatrix(peaks)

  # the concentration of a spectrum is the name of the peak list, the same source
  # the peak statistics use; metaData is the fallback
  conc <- suppressWarnings(as.numeric(names(peaks)))
  if (length(conc) != length(peaks)) {
    conc <- rep(NA_real_, length(peaks))
  }
  missing <- is.na(conc)
  if (any(missing)) {
    conc[missing] <- vapply(peaks[missing], function(spectrum) {
      value <- MALDIquant::metaData(spectrum)$sample
      if (is.null(value) || length(value) == 0L) NA_real_ else as.numeric(as.character(value))
    }, numeric(1))
  }
  attr(matrix, "conc") <- conc

  matrix
}
