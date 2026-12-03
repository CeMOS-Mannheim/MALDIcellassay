#' Observed data of the fitted curves
#'
#' @param object Object of class `MALDIassay`
#' @param mzIdx  Numeric, indices of the features (see
#'               \code{getPeakStatistics()}). All features by default.
#'
#' @details
#' The concentration is returned as its log10, which is the scale the curves are
#' fitted on; `10^conc` is the concentration in the unit of the assay.
#'
#' @return
#' A tibble with the columns `mzIdx`, `mz`, `conc` and `intensity`, one row per
#' concentration and feature.
#' @export
#' @importFrom dplyr bind_rows
#' @examples
#' data(Blank2022res)
#' head(getCurveData(Blank2022res, mzIdx = 1))
getCurveData <- function(object, mzIdx = NULL) {
  stopIfNotIsMALDIassay(object)
  table <- .fitTable(object, mzIdx, .fitData, "intensity")

  # the fit may have seen several spectra per concentration; the plot shows one
  # point per concentration
  if (nrow(table) == 0L) {
    return(table)
  }
  table %>%
    dplyr::group_by(.data$mzIdx, .data$mz, .data$conc) %>%
    dplyr::summarise(intensity = mean(.data$intensity), .groups = "drop") %>%
    dplyr::arrange(.data$mzIdx, .data$conc)
}

#' The fitted curves
#'
#' @inheritParams getCurveData
#'
#' @details
#' The curve of a feature in the same shape as `getCurveData()`: `conc` is the
#' log10 of the concentration, `intensity` the response of the fit at that
#' concentration. A feature without a curve (a flat line) is returned as well.
#'
#' @return
#' A tibble with the columns `mzIdx`, `mz`, `conc` and `intensity`.
#' @export
#' @examples
#' data(Blank2022res)
#' head(getFittedCurve(Blank2022res, mzIdx = 1))
getFittedCurve <- function(object, mzIdx = NULL) {
  stopIfNotIsMALDIassay(object)
  .fitTable(object, mzIdx, .fitCurve, "intensity")
}

#' Goodness of fit of the curves
#'
#' @inheritParams getCurveData
#'
#' @details
#' `gof` is 1 - SSE/SST of the fit, the value the peak statistics report as `R2`.
#' `wgof` is the same with the residuals weighted, the value the cluster filter
#' uses.
#'
#' @return
#' A tibble with the columns `mzIdx`, `mz`, `gof` and `wgof`.
#' @export
#' @examples
#' data(Blank2022res)
#' head(getFitGoodness(Blank2022res))
getFitGoodness <- function(object, mzIdx = NULL) {
  stopIfNotIsMALDIassay(object)
  .fitTable(object, mzIdx, .fitGoodness, c("gof", "wgof"))
}

#' One table over the fits of an assay
#'
#' @param object Object of class `MALDIassay`
#' @param mzIdx  Numeric, indices of the features or NULL for all of them.
#' @param fun    Function that turns a model into a list of values.
#' @param value  Names of the values of `fun` that go into the table.
#'
#' @return
#' A tibble with `mzIdx`, `mz` and the values.
#' @noRd
.fitTable <- function(object, mzIdx, fun, value) {
  fits <- getCurveFits(object)
  if (length(fits) == 0L) {
    return(tibble::tibble(mzIdx = numeric(0), mz = numeric(0)))
  }
  if (is.null(mzIdx)) {
    mzIdx <- seq_along(fits)
  }
  if (!all(mzIdx %in% seq_along(fits))) {
    stop("Could not find all mzIdx in the assay.\n")
  }

  rows <- lapply(mzIdx, function(i) {
    model <- fits[[i]]$model
    values <- fun(model)
    row <- list(mzIdx = as.numeric(i), mz = as.numeric(names(fits)[i]))
    # a curve has x and y, a goodness list has gof and wgof
    if (!is.null(values$x)) {
      row$conc <- values$x
      row[[value[[1L]]]] <- values$y
      return(as.data.frame(row))
    }
    for (name in value) {
      row[[name]] <- unname(values[[name]])
    }
    as.data.frame(row)
  })

  res <- bind_rows(rows)
  return(tibble::as_tibble(res))
}
