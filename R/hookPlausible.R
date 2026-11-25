#' Is a hormetic curve a real one or an artefact?
#'
#' @details
#' A Brain-Cousens fit can bend a noisy monotone curve into a hook: the extra
#' shape usually costs more than it explains, but with 16 replicates per
#' concentration a small systematic deviation can pay for it. What the model
#' cannot fake is a maximum in the middle of the measured range - a hook at the
#' edge is the curve turning away, not a biphasic response. And without a positive
#' hormesis parameter there is no hook at all, only a re-parameterised monotone
#' curve.
#'
#' @param fit A fitted `drc` model with a Brain-Cousens family.
#' @param concLog Numeric vector, log10 concentrations of the feature.
#'
#' @return
#' `TRUE` when the fit has a maximum inside the measured range and the hormesis
#' parameter is positive.
#' @noRd
.hookPlausible <- function(fit, concLog) {
  cf <- tryCatch(stats::coef(fit), error = function(cond) NULL)
  if (is.null(cf) || !all(is.finite(cf))) {
    return(FALSE)
  }
  hormesis <- cf[[grep("^f", names(cf))[1L]]]
  if (!is.finite(hormesis) || hormesis <= 0) {
    return(FALSE)
  }

  range <- range(concLog[is.finite(concLog)], na.rm = TRUE)
  if (!all(is.finite(range)) || diff(range) <= 0) {
    return(FALSE)
  }

  # a hook needs a maximum away from both ends of the measured range
  grid <- seq(range[1L], range[2L], length.out = 400)
  values <- .drcCurve(fit, 10^grid)
  if (!any(is.finite(values))) {
    return(FALSE)
  }
  peak <- which.max(values)
  inner <- peak > 2L && peak < length(grid) - 2L
  # and the maximum has to be above the response at the lowest concentration
  inner && values[peak] > values[1L]
}
