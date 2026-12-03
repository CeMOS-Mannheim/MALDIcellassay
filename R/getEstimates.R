#' Get concentration leading to effect size
#'
#' @details
#' `target` refers to the level between the two asymptotes of the fitted curve,
#' so `target = 0.5` is the EC50. See `.fitEstimate()`.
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
