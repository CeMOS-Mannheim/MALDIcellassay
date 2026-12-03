# Confidence band of the fitted curves

Confidence band of the fitted curves

## Usage

``` r
getFittedCurveInterval(object, mzIdx = NULL, level = 0.95)
```

## Arguments

- object:

  Object of class `MALDIassay`

- mzIdx:

  Numeric, indices of the features (see
  [`getPeakStatistics()`](https://cemos-mannheim.github.io/MALDIcellassay/reference/getPeakStatistics.md)).
  All features by default.

- level:

  Numeric, the confidence level, between 0 and 1.

## Value

A tibble with the columns `mzIdx`, `mz`, `conc` (log10 of the
concentration), `lower` and `upper`.

## Details

The band describes how well the fitted curve itself is determined: for
every concentration of the curve grid the response plus/minus the
standard error of the prediction. It comes from the covariance of the
fit, so only the engine A flat line has none and is reported as `NA`.

It is the band of the curve, not of a single measurement: it says where
the fitted line could be, not where the next spectrum would land.

## Examples

``` r
data(Blank2022res)
if (FALSE) { # \dontrun{
# needs an assay fitted with fitCurve(fitEngine = "drc")
getFittedCurveInterval(Blank2022res, mzIdx = 1)
} # }
```
