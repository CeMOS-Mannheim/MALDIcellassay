# The fit engine --------------------------------------------------------------
#
# Dose-response curves are fitted with one of two engines. `drc` is the default;
# `nplr` is the engine the package used before, and the one the published
# results of the package were produced with. Both describe the same family of
# curves, so the rest of the package talks to the model through the accessors in
# this file instead of calling `nplr` directly.
#
# The two parameterisations, with x as the concentration, u = log10(x / EC50)
# and the asymptotes bottom < top:
#
#   nplr:  bottom + (top - bottom) / (1 + 10^( scal * u))^s   (s = 1 for 4 params)
#   drc:   c + (d - c) / (1 + exp(b * log(x / e)))^f          (f = 1 for LL.4)
#
# exp(b * log(x / e)) equals (x / e)^b, and (x / e)^b = 10^(b * u), so the two
# are the same curve with
#
#   b = -scal,  c = bottom,  d = top,  e = EC50 = 10^xmid,  f = s
#
# Neither engine needs the other: `drc` works on the concentrations themselves
# and brings its own method for the start values (the `ssfct` of the curve
# family, used by `drm()` when no start is given), `nplr` works on their log10.
# `drc` rescales the dose internally, so the concentrations are passed as they
# are.
#
# The reported EC50 is the concentration at the middle between the two
# asymptotes, which is what both engines express with their parameters and what
# `drc::ED(50, type = "relative")` computes; see `.fitEstimate()`.

.fitEngines <- c("drc", "nplr")

#' Normalise the name of a fit engine
#'
#' @param fitEngine Character, name of the engine.
#'
#' @return
#' Character, one of `nplr` or `drc`.
#' @noRd
.matchFitEngine <- function(fitEngine) {
  if (is.null(fitEngine) || length(fitEngine) == 0L || is.na(fitEngine[[1L]])) {
    return(.fitEngines[[1L]])
  }
  match.arg(tolower(as.character(fitEngine[[1L]])), .fitEngines)
}

#' Check that the package of a fit engine is available
#'
#' @param fitEngine Character, name of the engine.
#'
#' @return
#' Character, the engine, invisibly.
#' @noRd
.requireFitEngine <- function(fitEngine) {
  fitEngine <- .matchFitEngine(fitEngine)
  if (fitEngine == "drc" && !requireNamespace("drc", quietly = TRUE)) {
    stop("The fit engine \"drc\" needs the package drc. ",
         "Install it with install.packages(\"drc\") or use fitEngine = \"nplr\".\n",
         call. = FALSE)
  }
  return(fitEngine)
}

#' The engine a model was fitted with
#'
#' @param model A model as returned by `.fitNplr()` or `.fitDrc()`.
#'
#' @return
#' Character, `nplr` or `drc`.
#' @noRd
.fitEngineOf <- function(model) {
  engine <- attr(model, "fitEngine", exact = TRUE)
  if (!is.null(engine)) {
    return(engine)
  }
  if (inherits(model, "drc")) {
    return("drc")
  }
  return("nplr")
}

# the fits themselves ----------------------------------------------------------

#' Fit one curve with nplr
#'
#' @param concLog Numeric vector, log10 concentrations.
#' @param resp    Numeric vector, responses.
#' @param npars   Numeric, number of parameters.
#' @param ...     Passed to `nplr::nplr()`.
#'
#' @return
#' An `nplr` object.
#' @noRd
.fitNplr <- function(concLog, resp, npars = 4, ...) {
  suppressWarnings(
    nplr::nplr(x = concLog, y = resp, useLog = FALSE, npars = npars, silent = TRUE, ...)
  )
}

#' Fit one curve with drc
#'
#' @details
#' The concentrations are passed as they are: `drm()` rescales the dose itself
#' and reports the coefficients in the original units. The start values are
#' `drc`'s own - the `ssfct` of the curve family, which `drm()` uses when no
#' `start` is given - so the fit does not depend on another engine.
#'
#' @param concLog Numeric vector, log10 concentrations.
#' @param resp    Numeric vector, responses.
#' @param npars   Numeric, 4 for `LL.4` or 5 for `LL.5`.
#' @param start   Named numeric, start values in the drc parameterisation. Left
#'                to `drm()` by default.
#' @param weights Numeric vector of weights or NULL.
#' @param ...     Passed to `drc::drm()`.
#'
#' @return
#' A `drc` object. The engine is kept as the attribute `fitEngine`, the number
#' of parameters as `npar`.
#' @noRd
.fitDrc <- function(concLog, resp, npars = 4, start = NULL, weights = NULL, ...) {
  data <- data.frame(x = 10^concLog, y = resp)
  fct <- if (npars >= 5) drc::LL.5() else drc::LL.4()
  # noMessage: drm() reports a failed optimisation as a message, which would end
  # up on the console of the app for every feature that has no curve
  args <- list(formula = y ~ x, fct = fct, data = data,
               control = drc::drmc(noMessage = TRUE))
  if (!is.null(start)) {
    args$start <- start
  }
  if (!is.null(weights)) {
    args$weights <- weights
  }
  args <- utils::modifyList(args, list(...))

  # drm() reports a failed optimisation through try(), which writes the raw
  # condition to stderr. The fallbacks in .fitCurveDrc() report such a feature
  # once, in a message that belongs to the package, so the text of drm is
  # dropped here instead of being repeated for every feature without a curve.
  fit <- NULL
  utils::capture.output(
    fit <- tryCatch(do.call(drc::drm, args), error = function(cond) NULL),
    type = "message"
  )
  if (is.null(fit)) {
    stop("drm() could not fit this curve.\n", call. = FALSE)
  }

  # the call of drm() carries the data and the environment it was evaluated in -
  # several megabytes per fit. It is only used for printing, so it goes; the
  # result is cached and sent between processes, where that size is the cost.
  fit$call <- NULL

  attr(fit, "fitEngine") <- "drc"
  attr(fit, "npar") <- as.numeric(npars)
  attr(fit, "weights") <- if (is.null(weights)) NULL else weights
  return(fit)
}

#' The start values drc proposes
#'
#' @details
#' `drm()` uses the `ssfct` of the curve family when no start values are given;
#' this is the same computation, made visible for a look at what drc does with
#' the data.
#'
#' @param concLog Numeric vector, log10 concentrations.
#' @param resp    Numeric vector, responses.
#' @param npars   Numeric, 4 for `LL.4` or 5 for `LL.5`.
#'
#' @return
#' Named numeric vector of start values.
#' @noRd
.drcInitial <- function(concLog, resp, npars = 4) {
  fct <- if (npars >= 5) drc::LL.5() else drc::LL.4()
  tryCatch(
    drc::getInitial(resp ~ x, data = data.frame(x = 10^concLog, y = resp), fct = fct),
    error = function(cond) NULL
  )
}

#' Has the fit converged?
#'
#' @param model A model.
#'
#' @return
#' Logical.
#' @noRd
.fitConverged <- function(model) {
  if (inherits(model, "drc")) {
    return(isTRUE(model$fit$convergence))
  }
  return(TRUE)
}

# accessors --------------------------------------------------------------------

#' Parameters of a fit
#'
#' @param model A model.
#'
#' @return
#' List with `npar`, `bottom`, `top`, `xmid`, `scal` and `s`. `xmid` is the
#' log10 of the EC50 and `scal` the slope in log10 units, as in `nplr`.
#' @noRd
.fitParameters <- function(model) {
  if (inherits(model, "maldiNoFit")) {
    return(model[c("npar", "bottom", "top", "xmid", "scal", "s")])
  }
  if (inherits(model, "nplr")) {
    par <- nplr::getPar(model)
    return(list(
      npar = as.numeric(par$npar[[1]]),
      bottom = unname(par$params[["bottom"]]),
      top = unname(par$params[["top"]]),
      xmid = unname(par$params[["xmid"]]),
      scal = unname(par$params[["scal"]]),
      s = if (is.null(par$params[["s"]])) NA_real_ else unname(par$params[["s"]])
    ))
  }

  cf <- .drcCoefs(model)
  list(
    npar = if (is.null(attr(model, "npar"))) 4 else as.numeric(attr(model, "npar")),
    bottom = cf$c,
    top = cf$d,
    xmid = log10(cf$e),
    scal = -cf$b,
    s = if (is.na(cf$f)) 1 else cf$f
  )
}

#' The curve of a drc fit
#'
#' @details
#' Evaluated from the coefficients instead of `stats::predict()`, which runs a
#' full `summary()` of the fit for every call - too slow for a few hundred
#' features, and it warns about parameters it cannot estimate.
#'
#' @param model A `drc` model.
#' @param x     Numeric vector, concentrations in the units of the data.
#'
#' @return
#' Numeric vector, the responses of the curve.
#' @noRd
.drcCurve <- function(model, x) {
  cf <- .drcCoefs(model)
  if (!is.finite(cf$b) || !is.finite(cf$e) || cf$e <= 0) {
    return(rep(NA_real_, length(x)))
  }
  shape <- if (is.na(cf$f)) 1 else cf$f
  denominator <- (1 + exp(cf$b * (log(x) - log(cf$e))))^shape
  cf$c + (cf$d - cf$c) / denominator
}

#' Coefficients of a drc fit, by parameter name
#'
#' @param model A `drc` model.
#'
#' @return
#' List with `b`, `c`, `d`, `e` and `f`. Parameters that are not in the model
#' are `NA`.
#' @noRd
.drcCoefs <- function(model) {
  cf <- stats::coef(model)
  pick <- function(name) {
    hit <- grep(paste0("^", name, ":"), names(cf), value = TRUE)
    if (length(hit) == 0L) {
      return(NA_real_)
    }
    unname(cf[[hit[[1L]]]])
  }
  list(b = pick("b"), c = pick("c"), d = pick("d"), e = pick("e"), f = pick("f"))
}

#' Residual variance of a fit
#'
#' @details
#' The variance `drc` (and any least squares fit) assumes for its covariance is
#' the residual variance of the points it was given. Those points are the
#' averaged concentrations, whose scatter is smaller than the scatter of the
#' single spectra by about the number of replicates - so the interval that comes
#' out of the fit is too narrow by that factor.
#'
#' @param model A model.
#'
#' @return
#' List with `variance` and `df` (the residual degrees of freedom), both `NA`
#' when they cannot be determined.
#' @noRd
.fitResidualVariance <- function(model) {
  y <- .fitData(model)$y
  yHat <- .fitFittedValues(model)
  df <- length(y) - .fitParameters(model)$npar
  if (!is.finite(df) || df <= 0) {
    return(list(variance = NA_real_, df = df))
  }
  list(variance = sum((y - yHat)^2, na.rm = TRUE) / df, df = df)
}

#' Peak statistics with the replicates of every concentration
#'
#' @details
#' The peak statistics of an assay, one row per concentration and feature, with
#' the log10 concentration the fits are expressed in and the number of spectra
#' behind that concentration. Both are needed to weigh a concentration mean
#' against the scatter of the spectra it came from.
#'
#' @param object     Object of class `MALDIassay`.
#' @param statistics Tibble, the result of
#'                   `getPeakStatistics(object, summarise = FALSE)`, when the
#'                   caller already has it. Building it is the expensive part,
#'                   so it is passed along instead of computed again.
#'
#' @return
#' A tibble as `getPeakStatistics(object, summarise = FALSE)` with the columns
#' `concLog` and `n`, `NULL` when the assay has no statistics.
#' @noRd
.replicateStats <- function(object, statistics = NULL) {
  if (is.null(statistics)) {
    statistics <- suppressWarnings(getPeakStatistics(object, summarise = FALSE))
  }
  if (is.null(statistics) || nrow(statistics) == 0L) {
    return(NULL)
  }

  # zero concentrations are moved to a finite value before fitting, so the
  # statistics have to be matched in the same space
  statistics$concLog <- transformConc2Log(as.numeric(as.character(statistics$sample)))
  counts <- table(transformConc2Log(getConc(object)))
  statistics$n <- as.numeric(counts[as.character(statistics$concLog)])
  statistics
}

#' Variance of the single spectra at one feature
#'
#' @details
#' The pooled variance within the concentrations, from the standard deviations
#' the peak statistics keep for every concentration:
#' `sum((n_j - 1) * sd_j^2) / sum(n_j - 1)`. That is the variance of one
#' measurement, while the fit sees the mean of `n_j` of them.
#'
#' @param object     Object of class `MALDIassay`.
#' @param mzIdx      Numeric, indices of the features.
#' @param statistics Tibble, the peak statistics, when the caller already has
#'                   them.
#'
#' @return
#' List with `variance` and `df`, one entry per feature of `mzIdx`.
#' @noRd
.replicateVariance <- function(object, mzIdx, statistics = NULL) {
  statistics <- .replicateStats(object, statistics)
  if (is.null(statistics)) {
    return(list(variance = rep(NA_real_, length(mzIdx)),
                df = rep(NA_real_, length(mzIdx))))
  }

  variance <- vapply(mzIdx, function(i) {
    part <- statistics[statistics$mzIdx == i, , drop = FALSE]
    weights <- part$n - 1
    keep <- is.finite(weights) & weights > 0 & is.finite(part$stdev)
    if (!any(keep)) {
      return(c(variance = NA_real_, df = 0))
    }
    c(variance = sum(weights[keep] * part$stdev[keep]^2) / sum(weights[keep]),
      df = sum(weights[keep]))
  }, numeric(2))

  list(variance = variance["variance", ], df = variance["df", ])
}

#' How much wider the interval of a mean has to be
#'
#' @details
#' The factor the covariance of the mean fit has to be scaled with so that it
#' describes one measurement instead of the mean of `n_j` of them:
#' `sqrt(variance of one measurement / residual variance of the fit)`. It is
#' never below 1 - the fit knows about a lack of fit of its own, and an interval
#' is not narrowed by this correction.
#'
#' @param model    A model.
#' @param variance Numeric, the variance of one measurement, `NA` when unknown.
#' @param maximum  Numeric, the largest factor allowed, the one the number of
#'                 replicates can explain.
#'
#' @return
#' Numeric, the factor, `1` when it cannot be determined.
#' @noRd
.intervalScaleFactor <- function(model, variance, maximum = 10) {
  if (!is.finite(variance) || variance <= 0) {
    return(1)
  }
  residual <- .fitResidualVariance(model)
  if (!is.finite(residual$variance) || residual$variance <= 0) {
    return(maximum)
  }
  min(maximum, max(1, sqrt(variance / residual$variance)))
}

#' A flat line for a feature without a usable signal
#'
#' @details
#' Not every feature contains a dose-response. When no curve can be fitted, the
#' data is described by a horizontal line instead - no asymptotes, no slope, a
#' goodness of fit of zero. The model carries no engine, so a result fitted with
#' `drc` stays independent of `nplr`.
#'
#' The concentration is reported as the middle of the measured range, which is
#' where a curve would have to run to look the same on both sides of it.
#'
#' @param concLog   Numeric vector, log10 concentrations.
#' @param resp      Numeric vector, responses.
#' @param fitEngine Character, the engine of the run this line belongs to.
#'
#' @return
#' An object of class `maldiNoFit`.
#' @noRd
.fitNoFit <- function(concLog, resp, fitEngine = "drc") {
  level <- mean(resp, na.rm = TRUE)
  structure(
    list(
      npar = 0,
      bottom = level,
      top = level,
      xmid = stats::median(concLog, na.rm = TRUE),
      scal = 0,
      s = 1,
      x = concLog,
      y = resp,
      yFit = rep(level, length(resp))
    ),
    class = "maldiNoFit",
    fitEngine = fitEngine
  )
}

#' Goodness of fit of a model
#'
#' @param model A model.
#'
#' @return
#' List with `gof` (1 - SSE/SST) and `wgof` (weighted numerator, plain
#' denominator, the definition `nplr` uses).
#' @noRd
.fitGoodness <- function(model) {
  if (inherits(model, "maldiNoFit")) {
    return(list(gof = 0, wgof = 0))
  }
  if (inherits(model, "nplr")) {
    goodness <- nplr::getGoodness(model)
    return(list(gof = unname(goodness$gof), wgof = unname(goodness$wgof)))
  }

  y <- .fitData(model)$y
  yHat <- .fitFittedValues(model)
  sst <- sum((y - mean(y))^2)
  if (!is.finite(sst) || sst == 0) {
    return(list(gof = NA_real_, wgof = NA_real_))
  }
  weights <- attr(model, "weights", exact = TRUE)
  if (is.null(weights)) {
    weights <- rep(1, length(y))
  }
  list(
    gof = 1 - sum((y - yHat)^2) / sst,
    wgof = 1 - sum(weights * (y - yHat)^2) / sst
  )
}

#' Observed data of a fit
#'
#' @param model A model.
#'
#' @return
#' List with `x` (log10 concentrations) and `y` (responses).
#' @noRd
.fitData <- function(model) {
  if (inherits(model, "maldiNoFit")) {
    return(list(x = model$x, y = model$y))
  }
  if (inherits(model, "nplr")) {
    return(list(x = nplr::getX(model), y = nplr::getY(model)))
  }
  data <- model$data
  list(x = log10(data$x), y = data$y)
}

#' Fitted responses at the observed concentrations
#'
#' @param model A model.
#'
#' @return
#' Numeric vector.
#' @noRd
.fitFittedValues <- function(model) {
  if (inherits(model, "maldiNoFit")) {
    return(model$yFit)
  }
  if (inherits(model, "nplr")) {
    return(nplr::getFitValues(model))
  }
  # on the data of the model, so that values and responses are aligned even
  # when drm worked on a sorted copy of the data
  .drcCurve(model, model$data$x)
}

#' The fitted curve as a line
#'
#' @param model A model.
#'
#' @return
#' List with `x` (log10 concentrations) and `y` (responses on the curve).
#' @noRd
.fitCurve <- function(model) {
  if (inherits(model, "maldiNoFit")) {
    grid <- seq(min(model$x), max(model$x), length.out = 100)
    return(list(x = grid, y = rep(model$bottom, length(grid))))
  }
  if (inherits(model, "nplr")) {
    return(list(x = nplr::getXcurve(model), y = nplr::getYcurve(model)))
  }

  data <- .fitData(model)
  grid <- 10^seq(min(data$x), max(data$x), length.out = 100)
  list(x = log10(grid), y = .drcCurve(model, grid))
}

#' Concentration with a given effect size
#'
#' @details
#' The effect size refers to the two asymptotes of the curve: `target = 0.5` is
#' the concentration at the middle between them, the EC50. Both engines express
#' that point in their parameters, and for a four parameter curve it is the
#' inflection point - `xmid` for `nplr` and `e` for `drc`. For a five parameter
#' curve the inflection point is not the middle between the asymptotes, so the
#' concentration is solved from the parameters (`nplr`) or asked of `drc::ED()`
#' with `type = "relative"`, which is the same definition.
#'
#' A concentration outside the measured range is **not** reported: a fit whose
#' asymptotes sit far outside the data can place its middle anywhere, and a
#' number from there would be an extrapolation without data behind it.
#'
#' @param model  A model.
#' @param target Numeric, typically 0.5 for the EC50.
#'
#' @return
#' Numeric, pEC50 (that is `-log10(EC50)`), `NA` when the concentration cannot be
#' determined or lies outside the measured range.
#' @noRd
.fitEffectConcentration <- function(model, target = 0.5) {
  if (inherits(model, "maldiNoFit")) {
    return(model$xmid)
  }
  if (inherits(model, "nplr")) {
    return(.nplrEffectConcentration(.fitParameters(model), target = target))
  }

  ed <- tryCatch(
    suppressMessages(suppressWarnings(
      drc::ED(model, 100 * target, type = "relative", interval = "none",
              display = FALSE)
    )),
    error = function(cond) NULL
  )
  if (is.null(ed) || nrow(ed) < 1L) {
    return(NA_real_)
  }
  concentration <- unname(ed[1L, "Estimate"])
  if (!is.finite(concentration) || concentration <= 0) {
    return(NA_real_)
  }
  return(log10(concentration))
}

#' pEC50 of a fit
#'
#' @inheritParams .fitEffectConcentration
#'
#' @return
#' Numeric, `-log10(EC50)`, `NA` outside the measured concentrations.
#' @noRd
.fitEstimate <- function(model, target = 0.5) {
  log10Conc <- .fitEffectConcentration(model, target = target)
  if (!is.finite(log10Conc)) {
    return(NA_real_)
  }
  observed <- .fitData(model)$x
  if (length(observed) == 0L ||
      log10Conc < min(observed, na.rm = TRUE) ||
      log10Conc > max(observed, na.rm = TRUE)) {
    return(NA_real_)
  }
  return(-log10Conc)
}

#' The concentration at a given level between the asymptotes of an nplr fit
#'
#' @details
#' Inverts `y = bottom + (top - bottom) / (1 + 10^(scal * (xmid - x)))^s` for
#' `x` at `y = bottom + target * (top - bottom)`. For `s = 1` (four parameters)
#' that is exactly `xmid`.
#'
#' @param par    List of parameters as returned by `.fitParameters()`.
#' @param target Numeric between 0 and 1.
#'
#' @return
#' Numeric, log10 of the concentration.
#' @noRd
.nplrEffectConcentration <- function(par, target = 0.5) {
  if (!is.finite(par$scal) || abs(par$scal) < 1e-8) {
    return(NA_real_)
  }
  s <- if (is.na(par$s)) 1 else par$s
  if (!is.finite(s) || s <= 0) {
    return(NA_real_)
  }
  # x = xmid - log10((1 / target)^(1 / s) - 1) / scal
  step <- (1 / target)^(1 / s) - 1
  if (!is.finite(step) || step <= 0) {
    return(NA_real_)
  }
  par$xmid - log10(step) / par$scal
}

#' Confidence interval of a positive estimate on the log scale
#'
#' @details
#' The interval of `drc` is computed on the scale of the estimate, so a single
#' wide interval already reaches zero and becomes useless for a concentration.
#' The same standard error is used here, but on the log scale, which keeps the
#' bounds positive and asymmetric - the shape an interval of a concentration
#' has.
#'
#' @param estimate Numeric, the estimate, positive.
#' @param stderr   Numeric, its standard error.
#' @param level    Numeric, the confidence level.
#'
#' @return
#' List with `lower` and `upper`, both `NA` when the estimate is not finite.
#' @noRd
#' @importFrom stats qnorm
.logSymmetricInterval <- function(estimate, stderr, level = 0.95) {
  if (!is.finite(estimate) || estimate <= 0) {
    return(list(lower = NA_real_, upper = NA_real_))
  }
  if (!is.finite(stderr) || stderr < 0) {
    return(list(lower = NA_real_, upper = NA_real_))
  }
  z <- stats::qnorm(1 - (1 - level) / 2)
  factor <- exp(z * stderr / estimate)
  list(lower = estimate / factor, upper = estimate * factor)
}
