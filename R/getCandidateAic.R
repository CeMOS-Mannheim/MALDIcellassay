# The AIC of every fitted family ------------------------------------------------
#
# A feature is fitted with more than one family when the result is computed - the
# log-logistic with four and five parameters, and the Brain-Cousens family for a
# biphasic curve. The one that is shown is a choice, so the table needs the weight
# of all of them: that is what this returns, one column per family.

#' The family of a fitted curve
#'
#' @param model A model of the result.
#'
#' @return
#' Character: `"4PL"`, `"5PL"`, `"BC"` (Brain-Cousens, a biphasic curve),
#' `"none"`.
#' @noRd
.fitKind <- function(model) {
  if (inherits(model, "maldiNoFit")) {
    return("none")
  }
  if (!inherits(model, "drc")) {
    return("none")
  }
  family <- .drcFamilyName(model)
  if (!is.na(family)) {
    if (startsWith(family, "BC")) {
      return("BC")
    }
    return(if (family == "LL.5") "5PL" else "4PL")
  }
  npar <- .fitParameters(model)$npar
  if (is.finite(npar) && npar >= 5) "5PL" else "4PL"
}

#' The AIC of every fitted family of a feature
#'
#' @details
#' The families that were fitted with the result are kept with each feature, so the
#' table can offer them and show what each of them weighs. A family that was not
#' fitted (or did not converge) is `NA`.
#'
#' @param object A `MALDIassay`.
#'
#' @param idx Numeric, the features to report (all of them by default).
#' @return
#' A tibble with `mzIdx`, `mz` and one column per family: `AIC_4PL`, `AIC_5PL`,
#' `AIC_BC`.
#'
#' @export
#'
#' @examples
#' data(Blank2022res)
#' head(getCandidateAic(Blank2022res))
getCandidateAic <- function(object, idx = NULL) {
  stopIfNotIsMALDIassay(object)

  fits <- getCurveFits(object)
  which <- if (is.null(idx)) seq_along(fits) else as.integer(idx)
  families <- c("4PL", "5PL", "BC")
  aic <- matrix(NA_real_, nrow = length(which), ncol = length(families),
                dimnames = list(NULL, paste0("AIC_", families)))

  aicOf <- function(fit) {
    value <- attr(fit, "aic", exact = TRUE)
    if (is.null(value) || length(value) == 0L) NA_real_ else as.numeric(value)
  }

  row <- 0L
  for (i in which) {
    row <- row + 1L
    model <- fits[[i]]$model
    kind <- .fitKind(model)
    if (kind %in% families) {
      aic[row, paste0("AIC_", kind)] <- aicOf(model)
    }
    alternatives <- attr(model, "alternatives", exact = TRUE)
    if (is.list(alternatives)) {
      for (alternative in alternatives) {
        kind <- .fitKind(alternative)
        if (kind %in% families) {
          aic[row, paste0("AIC_", kind)] <- aicOf(alternative)
        }
      }
    }
  }

  tibble::as_tibble(cbind(
    data.frame(mzIdx = which,
               mz = as.numeric(names(fits))[which], stringsAsFactors = FALSE),
    round(aic, 1)
  ))
}
