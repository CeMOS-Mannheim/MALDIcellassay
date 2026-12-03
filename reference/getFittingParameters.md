# Get fitting parameters

Get fitting parameters

## Usage

``` r
getFittingParameters(object)
```

## Arguments

- object:

  Object of class MALDIassay

## Value

tibble of fitting parameters for each fitted m/z-value.

`bottom` and `top` are `NA` when the curve does not reach that asymptote
within the measured concentrations - an asymptote outside the measured
range is an extrapolation, not a result. `log2FC`, `V'` and `CRS` are
`NA` for such a feature as well.

## Examples

``` r
# see example for `fitCurve()` to see how this data was generated
data(Blank2022res)
head(getFittingParameters(Blank2022res))
#> # A tibble: 6 × 8
#>   mzIdx mz                npar  bottom    top   xmid   scal     s
#>   <dbl> <chr>            <dbl>   <dbl>  <dbl>  <dbl>  <dbl> <dbl>
#> 1     1 406.914179312518     4 NA       0.303  0.997 -0.381     1
#> 2     2 428.004148122325     4  0.0620  0.237 -0.343 -9.95      1
#> 3     3 438.890840417409     4 -0.0827 NA      6.31   0.412     1
#> 4     4 439.04236275974      4  0.746  NA      3.81   0.773     1
#> 5     5 566.961543638002     4  0.0792  0.260  0.827  2.00      1
#> 6     6 676.48546371062      4  0.574  NA      0.949  1.93      1
```
