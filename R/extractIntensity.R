# one index per m/z, NA where nothing is close enough - also for a spectrum
# or a peak list that is empty
.closestIndex <- function(mz, table, tolerance) {
  if (length(mz) == 0L || length(table) == 0L) {
    return(rep(NA_integer_, length(mz)))
  }
  idx <- match.closest(x = mz, table = table, tolerance = tolerance)
  if (length(idx) != length(mz)) {
    return(rep(NA_integer_, length(mz)))
  }
  idx
}

#' Extract intensity using peaks as template
#'
#' @param mz    numeric, mz values to be extracted from the peaks/spectra
#' @param peaks MALDIquant::MassPeaks list
#' @param spec  MALDIquant::MassSpectrum list
#' @param tol   numeric, tolerance in Da
#'
#' @return MALDIquant::MassPeaks list with extracted intensities from spec at m/z of peaks = pseudo peaks.
#' Useful in combination with sdMassSpectrum to get standard deviation of peaks as intensity matrix.
#' @export
#' 
#' @importFrom MALDIquant snr
#' @examples
#' data(Blank2022peaks)
#' data(Blank2022spec)
#' 
#' int <- extractIntensity(mz = c(409, 423, 440), 
#'                         peaks = Blank2022peaks, 
#'                         spec = Blank2022spec, 
#'                         tol = 0.2)
#' head(int)
extractIntensity <- function(mz, peaks, spec, tol) {
  if(!(length(peaks) == length(spec))) {
    stop("length of peaks and spec must match.\n")
  }

  res_peaks <- purrr::map(seq_along(peaks),
                         function(i) {
                           mz_peaks <- mass(peaks[[i]])
                           mz_spec <- mass(spec[[i]])

                           # a spectrum without peaks gives no index at all,
                           # and match.closest() answers with a shorter
                           # vector then - ask only when both sides carry
                           # something and keep one index per mz
                           peak_mz_idx <- .closestIndex(mz, mz_peaks, tol)
                           spec_mz_idx <- .closestIndex(mz, mz_spec, Inf)

                           # extract intensity from peaks if possible
                           # otherwise use noise from spectra
                           # resulting in a dense intensity matrix
                           hit <- !is.na(peak_mz_idx)
                           new_int <- rep(NA_real_, length(mz))
                           if (any(hit)) {
                             new_int[hit] <- intensity(peaks[[i]])[peak_mz_idx[hit]]
                           }
                           fromSpec <- !hit & !is.na(spec_mz_idx)
                           if (any(fromSpec)) {
                             new_int[fromSpec] <- intensity(spec[[i]])[spec_mz_idx[fromSpec]]
                           }

                           new_snr <- rep(NA_real_, length(mz))
                           if (any(hit)) {
                             peak_snr <- snr(peaks[[i]])
                             if (!is.null(peak_snr)) {
                               new_snr[hit] <- peak_snr[peak_mz_idx[hit]]
                             }
                           }

                           createMassPeaks(mass = mz,
                                           intensity = new_int,
                                           snr = new_snr,
                                           metaData = metaData(peaks[[i]]))
                         })
  names(res_peaks) <- names(peaks)
  return(res_peaks)
}
