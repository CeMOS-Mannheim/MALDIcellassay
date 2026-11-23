# MALDIcellassay (development version)
* `fitCurve()` gains the argument `fitEngine`: `"nplr"` (default, unchanged
  results) or `"drc"`. Both fit the same family of curves; `drc` is fitted with
  the start values of the `nplr` fit and provides a covariance, so it is the
  engine that can report confidence intervals.
* new `getFitEngine()` returns the engine an assay was fitted with, and the
  engine is recorded in the settings of a `MALDIassay`.
* new `getConfidenceIntervals()` returns the confidence interval of the fitted
  effect concentration. Only the engine `drc` reports one; for `nplr` the
  function returns `NA` and says so.
* the accessors of the fits (`pEC50`, `R2`, fitted curve, inverse of the curve)
  work for both engines, so the rest of the package is independent of the
  engine.
* `plotPeak()` gains `centroided` and `showPeaks` arguments: centroided data are
  drawn as sticks instead of profile curves, and the peaks that are used for
  curve fitting are marked with open circles (default `TRUE`)
* explain acronyms in DESCRIPTION file
* make readme more informative
* add logo
* add citation
* corrections in example-vignette

# MALDIcellassay 0.4.47
* fix problems with description and title field in DESCRITPION file

# MALDIcellassay 0.4.46
* fix problems related to invalid file URI in man/calculateZPrime.Rd 
* add examples to all functions
* add example data
* add verbose argument to functions that print via cat
* substituted cat with warning or stop whenever possible

# MALDIcellassay 0.4.45
* fix problems with CRAN submission about using ::: to import functions

# MALDIcellassay 0.4.40

* Initial CRAN submission.
