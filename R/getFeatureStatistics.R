# The statistics of one feature -------------------------------------------------
#
# The statistics table is built for the whole result, which takes seconds. When the
# model of a single feature is changed, only its row is new: the fits, the interval
# of the effect concentration, the lack of fit and the AIC of that one feature are
# what the other model changes - and computing them for one feature takes
# milliseconds, because everything they need is already in the result.

#' Statistics of a single feature
#'
#' @details
#' The same numbers the whole table has for a feature: the effect concentration
#' with its interval, the goodness of fit, the fold change, how much of the missed
#' variance is systematic, the AIC and the model. Everything that comes from the
#' intensities (SSMD, V', Z') is not part of it - those do not depend on the curve.
#'
#' @param object A `MALDIassay`.
#' @param idx Numeric, the index of the feature in the result.
#'
#' @return
#' A one row tibble with `mzIdx`, `mz`, `pEC50`, `pEC50_low`, `pEC50_high`, `R2`,
#' `systematic_error`, `log2FC`, `AIC` and `model`.
#'
#' @export
#'
#' @examples
#' data(Blank2022res)
#' getFeatureStatistics(Blank2022res, 1)
getFeatureStatistics <- function(object, idx) {
  stopIfNotIsMALDIassay(object)

  fits <- getCurveFits(object)
  idx <- as.integer(idx)
  if (is.na(idx) || idx < 1L || idx > length(fits)) {
    stop("idx must be between 1 and ", length(fits), ".\n", call. = FALSE)
  }

  model <- fits[[idx]]$model
  one <- data.frame(mzIdx = idx, mz = as.numeric(names(fits)[idx]),
                    pEC50 = NA_real_, pEC50_low = NA_real_,
                    pEC50_high = NA_real_, R2 = NA_real_,
                    systematic_error = NA_real_, log2FC = NA_real_,
                    AIC = NA_real_, model = NA_character_,
                    stringsAsFactors = FALSE)

  one$model <- if (inherits(model, "drc")) {
    npar <- .fitParameters(model)$npar
    if (is.finite(npar) && npar >= 5) "5PL" else "4PL"
  } else if (inherits(model, "nplr")) {
    "nplr"
  } else {
    "none"
  }

  if (!inherits(model, "drc")) {
    # a flat line has no curve to report
    return(tibble::as_tibble(one))
  }

  one$pEC50 <- .getEstimates(model, 0.5)
  one$R2 <- .fitGoodness(model)$gof
  one$log2FC <- log2(calculateFC(model))
  one$AIC <- attr(model, "aic")

  ci <- getConfidenceIntervals(object, idx = idx)
  if (nrow(ci) == 1L) {
    one$pEC50_low <- ci$pEC50_low
    one$pEC50_high <- ci$pEC50_high
  }

  lof <- getLackOfFit(object, idx = idx)
  if (nrow(lof) == 1L && "systematic_error" %in% names(lof)) {
    one$systematic_error <- lof$systematic_error
  }

  tibble::as_tibble(one)
}
