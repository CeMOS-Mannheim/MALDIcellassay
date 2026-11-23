#' Convert numeric vector into proportions
#'
#' @param x Numeric vector
#'
#' @return
#' Numeric vector in proportions (0 - 1)
#' @noRd
.absToProp <- function(x) {
  prop <- (x - min(x)) / (max(x) - min(x))

  return(prop)
}

#' Get value of curve for a give target effect size (e.g. 50%)
#'
#' @param model   model object of a fit, see \code{calculateCurveFit()}
#' @param target  Numeric, typically 0.5 for the EC50 or IC50
#'
#' @return
#' Numeric, value on the fit curve, that is the response at the given effect
#' size. Used to provide the correct target for the inverse of the curve.
#' @noRd
.getFitValue <- function(model, target) {
  .fitTargetValue(model, target)
}

#' Get concentration leading to effect size
#'
#' @param model   model object of a fit, see \code{calculateCurveFit()}
#' @param target  Numeric, typically 0.5 for the EC50 or IC50
#'
#' @return
#' Numeric, pICtarget/pECtraget value
#' @noRd
.getEstimates <- function(model, target) {
  .fitEstimate(model, target)
}
