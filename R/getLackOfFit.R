#' Lack-of-fit test of the fitted curves
#'
#' @param object Object of class `MALDIassay`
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
#' degrees of freedom. The fit uses the single spectra (see
#' \code{\link{singleSpectraMatrix}}), so the test compares like with like.
#'
#' **A small p value is evidence that the model does not fit.** A large one is
#' *not* evidence that it does: with 8 to 12 concentrations the test has little
#' power, and with 16 spectra per concentration it has a lot - a curve that is
#' good in practice can still be rejected because the replicates are precise
#' enough to resolve a deviation that does not matter. Use it to mark the
#' features that are demonstrably not a dose-response curve, not to certify the
#' others.
#'
#' The size of the deviation is the column `systematic_error`: the share of the
#' total variance that the model cannot explain and that is not noise. Together
#' with `R2` (the share explained) and the pure error it adds up to one, so a
#' feature can have a tiny p value and still be described well - 93.0 % explained
#' and 1.6 % systematic error is the published target of Unger2020, with
#' p = 5.6e-07.
#'
#' The test needs replicates per concentration. Without them there is no pure
#' error and the function returns `NA`.
#'
#' @param idx Numeric, the features to test (all of them by default).
#' @return
#' A tibble with the columns `mzIdx`, `mz`, `F`, `df1`, `df2`, `p_value` and
#' `systematic_error` (the share of the total variance that is systematic error
#' instead of noise, 0 to 1), `NA` where the test cannot be computed.
#' @export
#'
#' @importFrom tibble tibble
#' @importFrom dplyr bind_rows
#' @importFrom stats pf
#' @examples
#' data(Blank2022res)
#' head(getLackOfFit(Blank2022res))
getLackOfFit <- function(object, idx = NULL) {
  stopIfNotIsMALDIassay(object)

  fits <- getCurveFits(object)
  if (length(fits) == 0L) {
    return(tibble(mzIdx = numeric(0), mz = numeric(0), F = numeric(0),
                  df1 = numeric(0), df2 = numeric(0), p_value = numeric(0),
                  systematic_error = numeric(0)))
  }

  # one feature is enough when only its curve changed
  which <- if (is.null(idx)) seq_along(fits) else as.integer(idx)

  rows <- lapply(which, function(i) {
    model <- fits[[i]]$model
    row <- data.frame(mzIdx = i, mz = as.numeric(names(fits)[i]),
                      F = NA_real_, df1 = NA_real_, df2 = NA_real_,
                      p_value = NA_real_, systematic_error = NA_real_)

    observed <- tryCatch(.fitData(model), error = function(e) NULL)
    if (is.null(observed) || length(observed$x) == 0L) {
      return(row)
    }
    y <- observed$y
    fittedAt <- .fitFittedValues(model)

    # pure error: the scatter of the replicates around the mean of their
    # concentration
    groups <- split(y, observed$x)
    sspe <- sum(vapply(groups, function(values) {
      sum((values - mean(values))^2)
    }, numeric(1)))
    k <- length(groups)
    df2 <- length(y) - k
    df1 <- k - .fitParameters(model)$npar
    if (!is.finite(sspe) || sspe <= 0 || df2 <= 0 || df1 <= 0) {
      return(row)
    }

    sse <- sum((y - fittedAt)^2, na.rm = TRUE)
    if (!is.finite(sse) || sse <= 0) {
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
    # of the total variance, so it can be read next to R2: the share the curve
    # explains, the share that is noise and the share of the systematic error
    # add up
    total <- sum((y - mean(y))^2)
    row$systematic_error <- if (is.finite(total) && total > 0) lackOfFit / total else NA_real_
    return(row)
  })

  res <- bind_rows(rows)
  return(tibble::as_tibble(res))
}



