# The AIC of every fitted family of a feature

The AIC of every fitted family of a feature

## Usage

``` r
getCandidateAic(object, idx = NULL)
```

## Arguments

- object:

  A `MALDIassay`.

- idx:

  Numeric, the features to report (all of them by default).

## Value

A tibble with `mzIdx`, `mz` and one column per family: `AIC_4PL`,
`AIC_5PL`, `AIC_BC`.

## Details

The families that were fitted with the result are kept with each
feature, so the table can offer them and show what each of them weighs.
A family that was not fitted (or did not converge) is `NA`.

## Examples

``` r
data(Blank2022res)
head(getCandidateAic(Blank2022res))
#> # A tibble: 6 × 5
#>   mzIdx    mz AIC_4PL AIC_5PL AIC_BC
#>   <int> <dbl>   <dbl>   <dbl>  <dbl>
#> 1     1  407.   -40.5   -39.4  -39.4
#> 2     2  428.   -43.2   -41.2  -35.5
#> 3     3  439.    40.8    42.5   41.3
#> 4     4  439.    53.8    55.8   55.7
#> 5     5  567.   -70     -68.1  -66.6
#> 6     6  676.   -43.5   -41.6  -41.4
```
