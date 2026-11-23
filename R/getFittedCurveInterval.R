#' Confidence band of the fitted curves
#'
#' @param object Object of class `MALDIassay`
#' @param mzIdx  Numeric, indices of the features (see
#'               \code{getPeakStatistics()}). All features by default.
#' @param level  Numeric, the confidence level, between 0 and 1.
#'
#' @details
#' The band describes how well the fitted curve itself is determined: for every
#' concentration of the curve grid the response plus/minus the standard error of
#' the prediction. It comes from the covariance of the fit, so only the engine
#' `drc` reports one; `nplr` returns `NA` and says so.
#'
#' It is the band of the curve, not of a single measurement: it says where the
#' fitted line could be, not where the next spectrum would land.
#'
#' @return
#' A tibble with the columns `mzIdx`, `mz`, `conc` (log10 of the concentration),
#' `lower` and `upper`.
#' @export
#'
#' @importFrom tibble tibble
#' @importFrom dplyr bind_rows
#' @importFrom stats qnorm predict
#' @examples
#' data(Blank2022res)
#' \dontrun{
#' # needs an assay fitted with fitCurve(fitEngine = "drc")
#' getFittedCurveInterval(Blank2022res, mzIdx = 1)
#' }
getFittedCurveInterval <- function(object, mzIdx = NULL, level = 0.95) {
  stopIfNotIsMALDIassay(object)
  if (!is.numeric(level) || length(level) != 1L || is.na(level) ||
      level <= 0 || level >= 1) {
    stop("level must be a single number between 0 and 1.\n")
  }

  fits <- getCurveFits(object)
  if (length(fits) == 0L) {
    return(tibble(mzIdx = numeric(0), mz = numeric(0), conc = numeric(0),
                  lower = numeric(0), upper = numeric(0)))
  }
  if (is.null(mzIdx)) {
    mzIdx <- seq_along(fits)
  }
  if (!all(mzIdx %in% seq_along(fits))) {
    stop("Could not find all mzIdx in the assay.\n")
  }

  z <- stats::qnorm(1 - (1 - level) / 2)
  rows <- lapply(mzIdx, function(i) {
    model <- fits[[i]]$model
    curve <- .fitCurve(model)
    row <- data.frame(mzIdx = i, mz = as.numeric(names(fits)[i]),
                      conc = curve$x, lower = NA_real_, upper = NA_real_)
    if (!inherits(model, "drc")) {
      return(row)
    }

    prediction <- tryCatch(
      suppressMessages(suppressWarnings(
        stats::predict(model, newdata = data.frame(x = 10^curve$x), se.fit = TRUE)
      )),
      error = function(e) NULL
    )
    if (is.null(prediction)) {
      return(row)
    }
    # drc returns a matrix with the prediction and its standard error, a plain
    # model a list - accept both
    if (is.matrix(prediction) && all(c("Prediction", "SE") %in% colnames(prediction))) {
      fit <- prediction[, "Prediction"]
      se <- prediction[, "SE"]
    } else if (is.list(prediction) && !is.null(prediction$se.fit)) {
      fit <- prediction$fit
      se <- prediction$se.fit
    } else {
      return(row)
    }
    if (length(fit) != nrow(row) || length(se) != nrow(row)) {
      return(row)
    }
    row$lower <- as.numeric(fit) - z * as.numeric(se)
    row$upper <- as.numeric(fit) + z * as.numeric(se)
    return(row)
  })

  res <- bind_rows(rows)
  return(tibble::as_tibble(res))
}
