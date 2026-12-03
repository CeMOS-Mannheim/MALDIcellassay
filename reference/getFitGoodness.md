# Goodness of fit of the curves

Goodness of fit of the curves

## Usage

``` r
getFitGoodness(object, mzIdx = NULL)
```

## Arguments

- object:

  Object of class `MALDIassay`

- mzIdx:

  Numeric, indices of the features (see
  [`getPeakStatistics()`](https://cemos-mannheim.github.io/MALDIcellassay/reference/getPeakStatistics.md)).
  All features by default.

## Value

A tibble with the columns `mzIdx`, `mz`, `gof` and `wgof`.

## Details

`gof` is 1 - SSE/SST of the fit, the value the peak statistics report as
`R2`. `wgof` is the same with the residuals weighted, the value the
cluster filter uses.

## Examples

``` r
data(Blank2022res)
head(getFitGoodness(Blank2022res))
#> # A tibble: 6 × 4
#>   mzIdx    mz   gof  wgof
#>   <dbl> <dbl> <dbl> <dbl>
#> 1     1  407. 0.194 0.194
#> 2     2  428. 0.394 0.394
#> 3     3  439. 0.174 0.174
#> 4     4  439. 0.158 0.158
#> 5     5  567. 0.456 0.456
#> 6     6  676. 0.690 0.690
```
