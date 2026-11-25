# The hook of a biphasic curve --------------------------------------------------
#
# A Brain-Cousens curve rises, turns and falls: the maximum is what makes it
# different from the monotone families, so it is reported next to the potency -
# where it is and how far it rises above the baseline. Both come from the fitted
# curve itself, no new fit.

#' The maximum of a biphasic curve
#'
#' @details
#' Only a feature that is fitted with the Brain-Cousens family has a hook. The
#' values describe the fitted curve: the concentration where it turns (`hook_dose`)
#' and how far the turn rises above the baseline, as a share of the response window
#' (`hook_max`, in percent). Everything is taken from the curve between the lowest
#' and the highest measured concentration, because only there it is supported by
#' data.
#'
#' @param object A `MALDIassay`.
#' @param idx   Numeric, one or more feature indices; all features by default.
#'
#' @return
#' A tibble with `mzIdx`, `mz`, `hooked` (logical), `hook_dose` and `hook_max`.
#'
#' @export
#'
#' @examples
#' data(Blank2022res)
#' head(getHook(Blank2022res))
getHook <- function(object, idx = NULL) {
  stopIfNotIsMALDIassay(object)

  fits <- getCurveFits(object)
  which <- if (is.null(idx)) seq_along(fits) else as.integer(idx)

  rows <- lapply(which, function(i) {
    model <- fits[[i]]$model
    row <- data.frame(mzIdx = i, mz = as.numeric(names(fits)[i]),
                      hooked = FALSE, hook_dose = NA_real_, hook_max = NA_real_,
                      stringsAsFactors = FALSE)

    if (identical(.fitKind(model), "BC") && inherits(model, "drc")) {
      x <- tryCatch(.fitData(model)$x, error = function(cond) NULL)
      x <- x[is.finite(x) & x > 0]
      if (length(x) < 3L) {
        return(row)
      }
      grid <- exp(seq(log(min(x)), log(max(x)), length.out = 400))
      values <- .drcCurve(model, grid)
      if (!any(is.finite(values))) {
        return(row)
      }
      peak <- which.max(values)
      coefficients <- tryCatch(stats::coef(model), error = function(cond) NULL)
      window <- if (is.null(coefficients) || length(coefficients) < 2L) NA_real_ else {
        abs(max(coefficients[c("d:(Intercept)")]) - min(coefficients[c("c:(Intercept)")]))
      }
      row$hooked <- TRUE
      row$hook_dose <- grid[peak]
      if (is.finite(window) && window > 0) {
        row$hook_max <- round(100 * (values[peak] - min(values, na.rm = TRUE)) / window, 1)
      }
    }
    row
  })

  tibble::as_tibble(do.call(rbind, rows))
}
