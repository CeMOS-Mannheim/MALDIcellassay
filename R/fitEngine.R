# The fit engine --------------------------------------------------------------
#
# Dose-response curves are fitted with one of two engines. `nplr` is the default
# and the engine the package has always used; `drc` is an alternative. Both
# describe the same family of curves, so the rest of the package talks to the
# model through the accessors in this file instead of calling `nplr` directly.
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
# `drc` works on the concentrations themselves while `nplr` works on their
# log10. To keep the optimiser out of the 1e-6 range the concentrations are
# multiplied by a constant before fitting with drc; it is stored as the
# attribute `doseScale` and undone again by the accessors below.

.fitEngines <- c("nplr", "drc")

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

# quantisation of the concentrations for the drc optimiser ---------------------

#' Factor that brings the concentrations into a range the optimiser likes
#'
#' @param concLog Numeric vector, log10 concentrations.
#'
#' @return
#' Numeric, the factor.
#' @noRd
.doseScale <- function(concLog) {
  finite <- concLog[is.finite(concLog)]
  if (length(finite) == 0L) {
    return(1)
  }
  # a power of ten near the middle of the range, so the scaled doses are O(1)
  centre <- stats::median(finite)
  scale <- 10^(-round(centre))
  if (!is.finite(scale) || scale <= 0) {
    return(1)
  }
  return(scale)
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
#' @param concLog Numeric vector, log10 concentrations.
#' @param resp    Numeric vector, responses.
#' @param npars     Numeric, 4 for `LL.4` or 5 for `LL.5`.
#' @param startFrom An `nplr` model to take the start values from, see
#'                  `.drcStart()`.
#' @param start     Named numeric, start values in the drc parameterisation.
#' @param weights   Numeric vector of weights or NULL.
#' @param ...       Passed to `drc::drm()`.
#'
#' @return
#' A `drc` object. The factor applied to the concentrations is kept as the
#' attribute `doseScale`, the engine as `fitEngine`, and the number of
#' parameters as `npar`.
#' @noRd
.fitDrc <- function(concLog, resp, npars = 4, startFrom = NULL, start = NULL,
                    weights = NULL, ...) {
  scale <- .doseScale(concLog)
  if (is.null(start) && !is.null(startFrom)) {
    start <- .drcStart(startFrom, scale = scale)
  }
  data <- data.frame(x = 10^concLog * scale, y = resp)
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

  attr(fit, "fitEngine") <- "drc"
  attr(fit, "npar") <- as.numeric(npars)
  attr(fit, "doseScale") <- scale
  attr(fit, "weights") <- if (is.null(weights)) NULL else weights
  return(fit)
}

#' Start values for drc, taken from an nplr fit
#'
#' @param model An `nplr` model.
#' @param scale Numeric, the factor the concentrations were multiplied with.
#'
#' @return
#' Named numeric vector for `drc::drm()`.
#' @noRd
.drcStart <- function(model, scale = 1) {
  par <- .fitParameters(model)
  start <- c(b = -par$scal, c = par$bottom, d = par$top, e = 10^par$xmid * scale)
  if (par$npar >= 5) {
    start <- c(start, f = if (is.na(par$s)) 1 else par$s)
  }
  return(start)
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
    xmid = log10(cf$e / .doseScaleOf(model)),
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
#' @param x     Numeric vector, concentrations on the scale the model was fitted
#'              on (that is, multiplied with the dose scale).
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

#' Dose scale of a drc fit
#'
#' @param model A `drc` model.
#'
#' @return
#' Numeric, the factor the concentrations were multiplied with before fitting.
#' @noRd
.doseScaleOf <- function(model) {
  scale <- attr(model, "doseScale", exact = TRUE)
  if (is.null(scale) || !is.finite(scale) || scale <= 0) {
    return(1)
  }
  return(scale)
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
  if (inherits(model, "nplr")) {
    return(list(x = nplr::getX(model), y = nplr::getY(model)))
  }
  data <- model$data
  list(x = log10(data$x / .doseScaleOf(model)), y = data$y)
}

#' Fitted responses at the observed concentrations
#'
#' @param model A model.
#'
#' @return
#' Numeric vector.
#' @noRd
.fitFittedValues <- function(model) {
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
  if (inherits(model, "nplr")) {
    return(list(x = nplr::getXcurve(model), y = nplr::getYcurve(model)))
  }

  data <- .fitData(model)
  scale <- .doseScaleOf(model)
  grid <- 10^seq(min(data$x), max(data$x), length.out = 100)
  list(x = log10(grid), y = .drcCurve(model, grid * scale))
}

#' Response at a target level of the fitted curve
#'
#' @param model  A model.
#' @param target Numeric between 0 and 1, the level as a proportion of the range
#'               of the fitted curve.
#'
#' @return
#' Numeric, the response.
#' @noRd
.fitTargetValue <- function(model, target = 0.5) {
  y <- .fitCurve(model)$y
  prop <- .absToProp(y)
  y[which.min(abs(prop - target))][[1L]]
}

#' Concentration with a given response on the fitted curve
#'
#' @param model A model.
#' @param y     Numeric, response on the fitted curve.
#'
#' @return
#' Numeric, log10 of the concentration. `NA` when the curve does not reach the
#' response.
#' @noRd
.fitInverse <- function(model, y) {
  if (inherits(model, "nplr")) {
    est <- tryCatch(
      suppressWarnings(suppressMessages(nplr::getEstimates(model, targets = y))),
      error = function(e) NULL
    )
    if (is.null(est) || nrow(est) < 1L) {
      return(NA_real_)
    }
    return(unname(est[1L, 3L]))
  }

  scale <- .doseScaleOf(model)
  ed <- tryCatch(
    suppressMessages(suppressWarnings(
      drc::ED(model, y, type = "absolute", interval = "none", display = FALSE)
    )),
    error = function(e) NULL
  )
  if (!is.null(ed) && nrow(ed) >= 1L && is.finite(ed[1L, "Estimate"])) {
    return(log10(unname(ed[1L, "Estimate"]) / scale))
  }

  # fallback: search the curve where drc has no closed form for the level
  grid <- .fitCurve(model)
  rng <- range(grid$y, na.rm = TRUE)
  if (!is.finite(y) || y < min(rng) || y > max(rng)) {
    return(NA_real_)
  }
  root <- tryCatch(
    stats::uniroot(function(v) .drcCurve(model, 10^v * scale) - y,
                   interval = range(grid$x), extendInt = "yes")$root,
    error = function(e) NA_real_
  )
  return(root)
}

#' Concentration with a given effect size
#'
#' @param model  A model.
#' @param target Numeric, typically 0.5 for the EC50.
#'
#' @return
#' Numeric, pEC50 (that is `-log10(EC50)`) for that effect size. The effect size
#' refers to the range of the fitted curve, as in `.getFitValue()`.
#' @noRd
.fitEstimate <- function(model, target = 0.5) {
  y <- .fitTargetValue(model, target)
  -1 * .fitInverse(model, y)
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
