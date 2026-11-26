# One feature with the other model ----------------------------------------------
#
# The model is chosen per feature when the curves are fitted: four parameters
# first, five when AIC says they describe more (or the four parameter fit fails).
# Which one it was is a property of each curve, and the user may disagree with it
# for a single feature - the curve of the other model can be fitted from the data
# that are already in the result, so it costs one fit, not a new run.
#
# What changes with the model: the coefficients, the curve, the interval of the
# effect concentration, the goodness of fit and the AIC. What does not: everything
# that comes from the intensities (SSMD, V', Z', CRS).

#' Fit one feature with a given model
#'
#' @details
#' Takes the single spectrum intensities of one feature from the result and fits
#' the requested model to them. One feature takes a few ten milliseconds, because
#' the data are already there.
#'
#' @param object A `MALDIassay`.
#' @param mzIdx Numeric, the index of the feature in the result.
#' @param model Character, `"4PL"` or `"5PL"`.
#'
#' @return
#' For `fitFeatureModel()` a list with the fitted model (`model`), its `aic`,
#' `R2`, `pIC50` and `npar`; for `setFeatureModel()` the assay with that fit
#' replaced.
#'
#' @name fitFeatureModel
NULL

#' @rdname fitFeatureModel
#' @export
fitFeatureModel <- function(object, mzIdx, model = c("4PL", "5PL", "BC")) {
  model <- match.arg(model)
  stopIfNotIsMALDIassay(object)

  fits <- getCurveFits(object)
  mzIdx <- as.integer(mzIdx)
  if (is.na(mzIdx) || mzIdx < 1L || mzIdx > length(fits)) {
    stop("mzIdx must be between 1 and ", length(fits), ".\n", call. = FALSE)
  }

  mat <- singleSpectraMatrix(getSinglePeaks(object))
  conc <- attr(mat, "conc")
  if (is.null(conc) || length(conc) != nrow(mat)) {
    stop("The concentrations of the result do not match its intensities.\n",
         call. = FALSE)
  }

  fitted <- calculateCurveFit(
    intmat = mat[, mzIdx, drop = FALSE],
    idx = 1L,
    verbose = FALSE,
    fitEngine = "drc",
    fitModel = model,
    conc = conc
  )[[1L]]$model

  # a flat line has no coefficients, no AIC and no effect concentration; the
  # caller still gets the model, so the table can show what came out
  if (!inherits(fitted, "drc")) {
    return(list(model = fitted, aic = NA_real_, R2 = NA_real_,
                pIC50 = NA_real_, npar = NA_real_))
  }

  list(
    model = fitted,
    aic = attr(fitted, "aic"),
    R2 = tryCatch(.fitGoodness(fitted)$gof, error = function(cond) NA_real_),
    pIC50 = tryCatch(.getEstimates(fitted, 0.5), error = function(cond) NA_real_),
    npar = tryCatch(.fitParameters(fitted)$npar, error = function(cond) NA_real_)
  )
}

#' @rdname fitFeatureModel
#' @export
setFeatureModel <- function(object, mzIdx, model = c("4PL", "5PL", "BC")) {
  model <- match.arg(model)
  mzIdx <- as.integer(mzIdx)

  fits <- getCurveFits(object)
  if (is.na(mzIdx) || mzIdx < 1L || mzIdx > length(fits)) {
    stop("mzIdx must be between 1 and ", length(fits), ".\n", call. = FALSE)
  }

  current <- fits[[mzIdx]]$model
  kindOf <- function(fit) {
    if (inherits(fit, "maldiNoFit") || !inherits(fit, "drc")) {
      return(NA_character_)
    }
    family <- .drcFamilyName(fit)
    if (is.na(family)) {
      npar <- .fitParameters(fit)$npar
      return(if (is.finite(npar) && npar >= 5) "5PL" else "4PL")
    }
    if (startsWith(family, "BC")) "BC" else if (family == "LL.5") "5PL" else "4PL"
  }

  if (identical(kindOf(current), model)) {
    return(object)
  }

  # the other families were fitted with this feature, so switching only swaps them
  # around - no curve is computed again
  alternatives <- attr(current, "alternatives", exact = TRUE)
  if (is.list(alternatives) && model %in% names(alternatives)) {
    wanted <- alternatives[[model]]
    remaining <- alternatives[setdiff(names(alternatives), model)]
    remaining[[kindOf(current)]] <- {
      previous <- current
      attr(previous, "alternatives") <- NULL
      previous
    }
    attr(wanted, "alternatives") <- NULL
    if (length(remaining) > 0L) {
      attr(wanted, "alternatives") <- remaining
    }
    fits[[mzIdx]]$model <- wanted
    methods::slot(object, "fits") <- fits
    return(object)
  }

  # not there (an older result, or the fit of that family failed): fit it now
  fitted <- fitFeatureModel(object, mzIdx, model)
  attr(current, "alternatives") <- NULL
  fits[[mzIdx]]$model <- fitted$model
  methods::slot(object, "fits") <- fits
  object
}
