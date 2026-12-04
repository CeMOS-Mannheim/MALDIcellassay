# Changelog

## MALDIcellassay 0.6.1

- [`calculateCurveFit()`](https://cemos-mannheim.github.io/MALDIcellassay/reference/calculateCurveFit.md)
  and
  [`fitCurve()`](https://cemos-mannheim.github.io/MALDIcellassay/reference/fitCurve.md)
  take an `onLog` function that receives `(level, message)` for every
  line the fit reports, so a caller with its own log file can keep the
  lines instead of reading them on the console. Without `onLog` nothing
  changes: the fitting prints to the console as before.
- [`loadSpectra()`](https://cemos-mannheim.github.io/MALDIcellassay/reference/loadSpectra.md)
  and
  [`loadSpectraMzML()`](https://cemos-mannheim.github.io/MALDIcellassay/reference/loadSpectraMzML.md)
  name the spectrum file that cannot be read. A truncated mzML used to
  stop with the parser message alone and no hint at the file.

## MALDIcellassay 0.6.0

- getFittingParameters() reports `bottom` and `top` as `NA` when the
  curve does not reach that asymptote within the measured
  concentrations. A fold change, `V'` and a curve response score are
  only reported for a curve whose two asymptotes the data support - the
  score of an extrapolated curve said more about the fit than about the
  measurement.

## MALDIcellassay 0.5.0

- **the `nplr` engine is gone.** `drc` is the only engine now: it is
  maintained, reports the covariance of its fits and reaches a smaller
  residual sum of squares on almost every feature.
  `fitCurve(fitEngine = "nplr")` still runs but warns and uses `drc`;
  the dependency `nplr` is no longer imported.
- **`Blank2022res` is refitted with `drc`** (the script that builds it
  is unchanged and always used the default engine). The confidence
  intervals of the effect concentration are available for it now; the
  pEC50 values move by the usual small amount between two engines.

## MALDIcellassay 0.4.47.9000

- **the dose-response curves are now fitted with `drc` by default.** The
  engine is chosen with `fitCurve(fitEngine = )`; `"nplr"` is still
  available and is the engine the published results were produced with.
  `drc` fits the same curves, reaches a smaller residual sum of squares
  on almost every feature and reports the uncertainty of the fit.
- **the effect concentration (`pEC50`) is now the middle between the two
  asymptotes of the fitted curve** - the EC50 of the model - and no
  longer 50 % of the range of the curve inside the measured
  concentrations. For a curve that reaches both asymptotes within the
  measured range the value does not change; for a weak feature the old
  value was the middle of the measured range, so it did not depend on
  the fit at all. `CRS`, `log2FC`, `R2` and the peaks the publication
  reports are unaffected (checked on the four reference datasets).
- **`pEC50` is only reported when the EC50 lies inside the measured
  concentration range.** Outside it the fit extrapolates without data
  behind it, and the value is `NA` instead - the confidence interval
  follows the same rule. On the reference datasets this removes 14 % of
  the features for `nplr` and 41-59 % for `drc`, which are the fits
  whose asymptotes sit far outside the data.
- [`fitCurve()`](https://cemos-mannheim.github.io/MALDIcellassay/reference/fitCurve.md)
  gains the argument `fitEngine`: `"nplr"` (default) or `"drc"`. Both
  fit the same family of curves and express the same EC50; `drc`
  provides a covariance, so it is the engine that can report confidence
  intervals. It uses the start values `drc` computes itself and does not
  depend on `nplr`.
- new
  [`getFitEngine()`](https://cemos-mannheim.github.io/MALDIcellassay/reference/getFitEngine.md)
  returns the engine an assay was fitted with, and the engine is
  recorded in the settings of a `MALDIassay`.
- new
  [`getConfidenceIntervals()`](https://cemos-mannheim.github.io/MALDIcellassay/reference/getConfidenceIntervals.md)
  returns the confidence interval of the fitted effect concentration.
  Only the engine `drc` reports one; for `nplr` the function returns
  `NA` and says so.
- the accessors of the fits (`pEC50`, `R2`, fitted curve, inverse of the
  curve) work for both engines, so the rest of the package is
  independent of the engine.
- new
  [`getCurveData()`](https://cemos-mannheim.github.io/MALDIcellassay/reference/getCurveData.md),
  [`getFittedCurve()`](https://cemos-mannheim.github.io/MALDIcellassay/reference/getFittedCurve.md)
  and
  [`getFitGoodness()`](https://cemos-mannheim.github.io/MALDIcellassay/reference/getFitGoodness.md)
  give the observed points, the fitted curve and the goodness of fit of
  an assay for both engines, so plotting a fit no longer needs nplr.
- a feature without a curve is described by a flat line instead of a two
  parameter fit to noise.
- [`plotPeak()`](https://cemos-mannheim.github.io/MALDIcellassay/reference/plotPeak.md)
  gains `centroided` and `showPeaks` arguments: centroided data are
  drawn as sticks instead of profile curves, and the peaks that are used
  for curve fitting are marked with open circles (default `TRUE`)
- explain acronyms in DESCRIPTION file
- make readme more informative
- add logo
- add citation
- corrections in example-vignette

## MALDIcellassay 0.4.47

CRAN release: 2024-08-29

- fix problems with description and title field in DESCRITPION file

## MALDIcellassay 0.4.46

- fix problems related to invalid file URI in man/calculateZPrime.Rd
- add examples to all functions
- add example data
- add verbose argument to functions that print via cat
- substituted cat with warning or stop whenever possible

## MALDIcellassay 0.4.45

- fix problems with CRAN submission about using ::: to import functions

## MALDIcellassay 0.4.40

- Initial CRAN submission.
