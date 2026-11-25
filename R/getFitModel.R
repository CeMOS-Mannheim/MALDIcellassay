#' The model behind every fitted curve
#'
#' @param object Object of class `MALDIassay`
#'
#' @details
#' A feature gets four parameters if a dose-response curve describes it. If that
#' fit fails, five parameters are tried, and if there is no curve at all the
#' feature gets a flat line - the placeholder both engines use.
#'
#' The differences matter: a `5PL` curve can describe a feature that a four
#' parameter curve cannot, and `none` says that the feature has no dose-response
#' behaviour. Without this column all three look like a fitted curve in the
#' statistics.
#'
#' @return
#' A tibble with the columns `mzIdx`, `mz`, `model` (`4PL`, `5PL`, `nplr` or
#' `none`) and `npar`.
#' @export
#'
#' @importFrom tibble tibble
#' @importFrom dplyr bind_rows
#' @examples
#' data(Blank2022res)
#' head(getFitModel(Blank2022res))
getFitModel <- function(object) {
  stopIfNotIsMALDIassay(object)

  fits <- getCurveFits(object)
  if (length(fits) == 0L) {
    return(tibble(mzIdx = numeric(0), mz = numeric(0), model = character(0),
                  npar = numeric(0)))
  }

  rows <- lapply(seq_along(fits), function(i) {
    model <- fits[[i]]$model
    if (inherits(model, "maldiNoFit")) {
      kind <- "none"
      npar <- NA_real_
    } else if (inherits(model, "drc")) {
      npar <- .fitParameters(model)$npar
      family <- .drcFamilyName(model)
      kind <- if (is.na(family)) {
        if (is.finite(npar) && npar >= 5) "5PL" else "4PL"
      } else if (startsWith(family, "BC")) {
        "BC"
      } else if (is.finite(npar) && npar >= 5) {
        "5PL"
      } else {
        "4PL"
      }
    } else if (inherits(model, "nplr")) {
      npar <- .fitParameters(model)$npar
      kind <- "nplr"
    } else {
      npar <- NA_real_
      kind <- "none"
    }
    data.frame(mzIdx = i, mz = as.numeric(names(fits)[i]), model = kind,
               npar = npar, stringsAsFactors = FALSE)
  })

  tibble::as_tibble(bind_rows(rows))
}
