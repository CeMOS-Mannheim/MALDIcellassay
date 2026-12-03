# Observed data of the fitted curves

Observed data of the fitted curves

## Usage

``` r
getCurveData(object, mzIdx = NULL)
```

## Arguments

- object:

  Object of class `MALDIassay`

- mzIdx:

  Numeric, indices of the features (see
  [`getPeakStatistics()`](https://cemos-mannheim.github.io/MALDIcellassay/reference/getPeakStatistics.md)).
  All features by default.

## Value

A tibble with the columns `mzIdx`, `mz`, `conc` and `intensity`, one row
per concentration and feature.

## Details

The concentration is returned as its log10, which is the scale the
curves are fitted on; `10^conc` is the concentration in the unit of the
assay.

## Examples

``` r
data(Blank2022res)
head(getCurveData(Blank2022res, mzIdx = 1))
#> # A tibble: 6 × 4
#>   mzIdx    mz    conc intensity
#>   <dbl> <dbl>   <dbl>     <dbl>
#> 1     1  407. -2.40       0.250
#> 2     1  407. -1.40       0.326
#> 3     1  407. -0.921      0.250
#> 4     1  407. -0.432      0.270
#> 5     1  407.  0.0453     0.146
#> 6     1  407.  0.522      0.198
```
