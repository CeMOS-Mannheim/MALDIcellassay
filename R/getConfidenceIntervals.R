#' Confidence intervals of the dose-response curve fits
#'
#' @param object Object of class `MALDIassay`
#' @param level  Numeric, the confidence level, between 0 and 1.
#' @param statistics Tibble, the result of
#'                   `getPeakStatistics(object, summarise = FALSE)`, when the
#'                   caller already has it - building it is the expensive part
#'                   and it is needed for the scatter of the replicates.
#'
#' @details
#' The intervals are the ones `drc` provides for the effect concentration: the
#' concentration at the level of the fitted curve `pEC50` refers to (see
#' \code{\link{getPeakStatistics}}), computed with the delta method on the
#' covariance of the fit.
#'
#' The covariance of the fit describes the averaged concentrations, so its
#' interval is as narrow as if every concentration had been measured once. The
#' scatter of the single spectra is used to widen it to the precision of one
#' measurement (see `.intervalScaleFactor()`); an interval is never narrowed by
#' that. It describes the measurement precision inside this experiment, not the
#' reproducibility across experiments.
#'
#' Only the engine `drc` reports a covariance of the fit, so for an assay fitted
#' with `nplr` the function returns `NA` and says so instead of inventing an
#' interval.
#'
#' A wide interval means the fit is not well determined by the data - which is
#' not visible in `pEC50` and `R2` alone.
#'
#' @return
#' A tibble with the columns `mzIdx`, `mz`, `pEC50`, `pEC50_low`, `pEC50_high`
#' and `level`. Empty (zero rows) when the assay has no fits.
#' @export
#'
#' @importFrom tibble tibble
#' @importFrom dplyr bind_rows
#' @examples
#' data(Blank2022res)
#' \dontrun{
#' # needs an assay fitted with fitCurve(fitEngine = "drc")
#' getConfidenceIntervals(Blank2022res)
#' }
getConfidenceIntervals <- function(object, level = 0.95, statistics = NULL) {
  stopIfNotIsMALDIassay(object)
  if (!is.numeric(level) || length(level) != 1L || is.na(level) ||
      level <= 0 || level >= 1) {
    stop("level must be a single number between 0 and 1.\n")
  }

  fits <- getCurveFits(object)
  if (length(fits) == 0L) {
    return(tibble(mzIdx = numeric(0), mz = numeric(0), pEC50 = numeric(0),
                  pEC50_low = numeric(0), pEC50_high = numeric(0),
                  level = numeric(0)))
  }

  engine <- getFitEngine(object)
  if (engine != "drc") {
    message("The engine \"", engine, "\" does not report a covariance of the fits, ",
            "so there are no confidence intervals.\n",
            "Fit the assay with fitCurve(fitEngine = \"drc\") for them.\n")
    return(tibble(
      mzIdx = seq_along(fits),
      mz = as.numeric(names(fits)),
      pEC50 = NA_real_,
      pEC50_low = NA_real_,
      pEC50_high = NA_real_,
      level = level
    ))
  }

  # the precision of one concentration comes from the single spectra, not from
  # the scatter of the averaged values the fit saw
  replicate <- .replicateVariance(object, seq_along(fits), statistics)
  maxFactor <- if (all(is.na(replicate$df))) 10 else sqrt(max(replicate$df + 1))

  rows <- lapply(seq_along(fits), function(i) {
    model <- fits[[i]]$model
    row <- data.frame(mzIdx = i, mz = as.numeric(names(fits)[i]),
                      pEC50 = NA_real_, pEC50_low = NA_real_,
                      pEC50_high = NA_real_, level = level)

    if (!inherits(model, "drc")) {
      # nplr reports no covariance of its fit, and a flat line has no EC50
      return(row)
    }

    ed <- tryCatch(
      suppressMessages(suppressWarnings(
        drc::ED(model, 50, type = "relative", interval = "none", display = FALSE)
      )),
      error = function(e) NULL
    )
    if (is.null(ed) || nrow(ed) < 1L) {
      return(row)
    }

    estimate <- unname(ed[1L, "Estimate"])
    stderr <- unname(ed[1L, "Std. Error"])
    if (!is.finite(estimate) || estimate <= 0) {
      return(row)
    }

    # same rule as pEC50: a concentration outside the measured range is an
    # extrapolation, so there is no estimate and no interval to report
    observed <- .fitData(model)$x
    if (length(observed) == 0L ||
        log10(estimate) < min(observed, na.rm = TRUE) ||
        log10(estimate) > max(observed, na.rm = TRUE)) {
      return(row)
    }

    stderr <- stderr * .intervalScaleFactor(model, replicate$variance[i], maxFactor)
    bounds <- .logSymmetricInterval(estimate, stderr, level)
    row$pEC50 <- -log10(estimate)
    row$pEC50_low <- -log10(bounds$upper)
    row$pEC50_high <- -log10(bounds$lower)
    return(row)
  })

  res <- bind_rows(rows)
  return(as_tibble(res))
}
