#' Lack-of-fit test of the fitted curves
#'
#' @param object Object of class `MALDIassay`
#' @param statistics Tibble, the result of
#'                   `getPeakStatistics(object, summarise = FALSE)`, when the
#'                   caller already has it - building it is the expensive part
#'                   and it is needed for the replicates.
#'
#' @details
#' The test asks whether the dose-response model describes the data worse than
#' the replicates of the same concentration do, that is whether there is
#' structure left in the residuals that the model cannot explain.
#'
#' For every feature the residual sum of squares of the fit is compared with the
#' pure error of the replicates (their scatter around the mean of their
#' concentration) in an F test:
#'
#' \deqn{F = ((SSE - SSPE) / (k - p)) / (SSPE / (N - k))}
#'
#' with `k` concentrations, `p` parameters and `N` spectra, `k - p` and `N - k`
#' degrees of freedom.
#'
#' **A small p value is evidence that the model does not fit.** A large one is
#' *not* evidence that it does: with 8 to 12 concentrations the test has little
#' power, so a feature can pass it without being described well. Use it to mark
#' the features that are demonstrably not a dose-response curve, not to certify
#' the others.
#'
#' The test needs replicates per concentration. Without them there is no pure
#' error and the function returns `NA`.
#'
#' @return
#' A tibble with the columns `mzIdx`, `mz`, `F`, `df1`, `df2` and `p_value`,
#' `NA` where the test cannot be computed.
#' @export
#'
#' @importFrom tibble tibble
#' @importFrom dplyr bind_rows
#' @importFrom stats pf
#' @examples
#' data(Blank2022res)
#' head(getLackOfFit(Blank2022res))
getLackOfFit <- function(object, statistics = NULL) {
  stopIfNotIsMALDIassay(object)

  fits <- getCurveFits(object)
  if (length(fits) == 0L) {
    return(tibble(mzIdx = numeric(0), mz = numeric(0), F = numeric(0),
                  df1 = numeric(0), df2 = numeric(0), p_value = numeric(0)))
  }

  statistics <- .replicateStats(object, statistics)

  rows <- lapply(seq_along(fits), function(i) {
    model <- fits[[i]]$model
    row <- data.frame(mzIdx = i, mz = as.numeric(names(fits)[i]),
                      F = NA_real_, df1 = NA_real_, df2 = NA_real_,
                      p_value = NA_real_)

    # the replicates of this feature: mean, scatter and count per concentration
    part <- if (is.null(statistics)) NULL else statistics[statistics$mzIdx == i, , drop = FALSE]
    if (is.null(part) || nrow(part) == 0L) {
      return(row)
    }
    weights <- part$n - 1
    keep <- is.finite(weights) & weights > 0 & is.finite(part$stdev)
    if (!any(keep)) {
      return(row)
    }
    part <- part[keep, , drop = FALSE]
    weights <- weights[keep]

    sspe <- sum(weights * part$stdev^2)
    df2 <- sum(weights)
    if (!is.finite(sspe) || sspe <= 0 || df2 <= 0) {
      return(row)
    }

    # residual sum of squares of the model over the individual spectra: the
    # squared deviation of a concentration mean counts for each of its spectra
    observed <- .fitData(model)
    fittedAt <- .fitFittedValues(model)
    j <- match(round(part$concLog, 6), round(observed$x, 6))
    if (anyNA(j)) {
      return(row)
    }
    sse <- sum(part$n[keep] * (part$mean - fittedAt[j])^2, na.rm = TRUE)

    df1 <- length(fittedAt) - .fitParameters(model)$npar
    if (!is.finite(df1) || df1 <= 0) {
      return(row)
    }

    # the model cannot be worse than the replicates; a negative difference is
    # rounding, not evidence of a good fit
    lackOfFit <- max(0, sse - sspe)
    statistic <- (lackOfFit / df1) / (sspe / df2)

    row$F <- statistic
    row$df1 <- df1
    row$df2 <- df2
    row$p_value <- stats::pf(statistic, df1, df2, lower.tail = FALSE)
    return(row)
  })

  res <- bind_rows(rows)
  return(tibble::as_tibble(res))
}
