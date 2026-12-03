# Extract peak statistics

Extract peak statistics

## Usage

``` r
getPeakStatistics(object, summarise = FALSE)
```

## Arguments

- object:

  Object of class MALDIassay

- summarise:

  Logical, return summarized results (one result per mz and not per mz
  and spectra)

## Value

A tibble with peak statistics (R?, fold-change, CV%, etc.)

## Examples

``` r
# see example for `fitCurve()` to see how this data was generated
data(Blank2022res)
head(getPeakStatistics(Blank2022res, summarise = TRUE))
#> # A tibble: 6 × 9
#>      mz mzIdx pEC50    R2 log2FC  SSMD  `V'`  `Z'`   CRS
#>   <dbl> <dbl> <dbl> <dbl>  <dbl> <dbl> <dbl> <dbl> <dbl>
#> 1  407.     1 -1     0.19  -9.11  0.99 NA    -3.24     0
#> 2  428.     2  0.34  0.39  -1.93  1.83 -2.62 -1.25     0
#> 3  439.     3 NA     0.17  NA     0.46 NA    -5.54     0
#> 4  439.     4 NA     0.16   5.81  0.57 NA    -4.97     0
#> 5  567.     5 -0.83  0.46   1.72  1.29 -1.3  -1.63     0
#> 6  676.     6 -0.95  0.69   0.88  1.79 NA    -0.96     0
```
