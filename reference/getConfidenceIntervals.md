# Confidence intervals of the dose-response curve fits

Confidence intervals of the dose-response curve fits

## Usage

``` r
getConfidenceIntervals(object, level = 0.95, idx = NULL)
```

## Arguments

- object:

  Object of class `MALDIassay`

- level:

  Numeric, the confidence level, between 0 and 1.

- idx:

  Numeric, the features to report (all of them by default).

## Value

A tibble with the columns `mzIdx`, `mz`, `pEC50`, `pEC50_low`,
`pEC50_high` and `level`. Empty (zero rows) when the assay has no fits.

## Details

The intervals are the ones `drc` provides for the effect concentration:
the concentration at the level of the fitted curve `pEC50` refers to
(see
[`getPeakStatistics`](https://cemos-mannheim.github.io/MALDIcellassay/reference/getPeakStatistics.md)),
computed with the delta method on the covariance of the fit.

The fit uses the single spectra (see
[`singleSpectraMatrix`](https://cemos-mannheim.github.io/MALDIcellassay/reference/singleSpectraMatrix.md)),
so the covariance describes the scatter of one measurement and the
interval is the one of the fit - nothing is scaled afterwards. It
describes the spread from spectrum to spectrum inside this experiment,
not the reproducibility across experiments: spectra of one well share
their preparation, so a repeat of the experiment can scatter more than
this interval says.

Only the engine `drc` reports a covariance of the fit, so for an assay
fitted without a covariance (a flat line) the function returns `NA` and
says so instead of inventing an interval.

A wide interval means the fit is not well determined by the data - which
is not visible in `pEC50` and `R2` alone.

## Examples

``` r
data(Blank2022res)
if (FALSE) { # \dontrun{
# needs an assay fitted with fitCurve(fitEngine = "drc")
getConfidenceIntervals(Blank2022res)
} # }
```
