# The fitted curves

The fitted curves

## Usage

``` r
getFittedCurve(object, mzIdx = NULL)
```

## Arguments

- object:

  Object of class `MALDIassay`

- mzIdx:

  Numeric, indices of the features (see
  [`getPeakStatistics()`](https://cemos-mannheim.github.io/MALDIcellassay/reference/getPeakStatistics.md)).
  All features by default.

## Value

A tibble with the columns `mzIdx`, `mz`, `conc` and `intensity`.

## Details

The curve of a feature in the same shape as
[`getCurveData()`](https://cemos-mannheim.github.io/MALDIcellassay/reference/getCurveData.md):
`conc` is the log10 of the concentration, `intensity` the response of
the fit at that concentration. A feature without a curve (a flat line)
is returned as well.

## Examples

``` r
data(Blank2022res)
head(getFittedCurve(Blank2022res, mzIdx = 1))
#> # A tibble: 6 × 4
#>   mzIdx    mz  conc intensity
#>   <dbl> <dbl> <dbl>     <dbl>
#> 1     1  407. -2.40     0.288
#> 2     1  407. -2.36     0.288
#> 3     1  407. -2.32     0.287
#> 4     1  407. -2.28     0.287
#> 5     1  407. -2.24     0.286
#> 6     1  407. -2.20     0.285
```
