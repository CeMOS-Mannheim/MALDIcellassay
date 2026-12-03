# Statistics of a single feature

Statistics of a single feature

## Usage

``` r
getFeatureStatistics(object, idx)
```

## Arguments

- object:

  A `MALDIassay`.

- idx:

  Numeric, the index of the feature in the result.

## Value

A one row tibble with `mzIdx`, `mz`, `pEC50`, `pEC50_low`, `pEC50_high`,
`R2`, `systematic_error`, `log2FC`, `AIC` and `model`.

## Details

The same numbers the whole table has for a feature: the effect
concentration with its interval, the goodness of fit, the fold change,
how much of the missed variance is systematic, the AIC and the model.
Everything that comes from the intensities (SSMD, V', Z') is not part of
it - those do not depend on the curve.

## Examples

``` r
data(Blank2022res)
getFeatureStatistics(Blank2022res, 1)
#> # A tibble: 1 × 10
#>   mzIdx    mz  pEC50 pEC50_low pEC50_high    R2 systematic_error log2FC   AIC
#>   <int> <dbl>  <dbl>     <dbl>      <dbl> <dbl>            <dbl>  <dbl> <dbl>
#> 1     1  407. -0.997        NA         NA 0.194           0.0969  -9.11 -40.5
#> # ℹ 1 more variable: model <chr>
```
