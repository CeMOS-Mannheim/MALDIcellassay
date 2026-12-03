# Calculate peak statistics

Calculate peak statistics

## Usage

``` r
calculatePeakStatistics(curveFits, singlePeaks, spec)
```

## Arguments

- curveFits:

  list of curve fits as returned by
  [`MALDIcellassay::calculateCurveFit()`](https://cemos-mannheim.github.io/MALDIcellassay/reference/calculateCurveFit.md).

- singlePeaks:

  list of MALDIquant::MassPeaks.

- spec:

  list of MALDIquant::MassSpectrum.

## Value

A tibble with peak statistics.

## Examples

``` r
data(Blank2022intmat)
fits <- calculateCurveFit(Blank2022intmat, idx = 1:5)
#> fitting 402.407 (1/5)
#> fitting 406.997 (2/5)
#> fitting 407.016 (3/5)
#> fitting 408.043 (4/5)
#> fitting 408.062 (5/5)

peakstats <- calculatePeakStatistics(curveFits = fits, 
                                     singlePeaks = Blank2022peaks, 
                                     spec = Blank2022spec)
head(peakstats)
#> # A tibble: 6 × 12
#>   sample mz       min  mean   max  stdev `cv%`      R2    wgof    fc pIC50 mzIdx
#>   <chr>  <chr>  <dbl> <dbl> <dbl>  <dbl> <dbl>   <dbl>   <dbl> <dbl> <dbl> <dbl>
#> 1 0      402.4…  9.00 16.7   33.0  11.1   66.5 0.00974 0.00974    NA    NA     1
#> 2 0.04   402.4…  7.00 10.00  14.0   3.16  31.6 0.00974 0.00974    NA    NA     1
#> 3 0.12   402.4… 15.0  18.5   21.0   3.00  16.2 0.00974 0.00974    NA    NA     1
#> 4 0.37   402.4…  9.00 14.7   22.0   5.91  40.1 0.00974 0.00974    NA    NA     1
#> 5 1.11   402.4… 13.0  93.7  326   155.   165.  0.00974 0.00974    NA    NA     1
#> 6 10     402.4… 20.0  24.0   28.0   4.08  17.0 0.00974 0.00974    NA    NA     1
```
