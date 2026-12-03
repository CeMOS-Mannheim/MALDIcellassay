# The model behind every fitted curve

The model behind every fitted curve

## Usage

``` r
getFitModel(object)
```

## Arguments

- object:

  Object of class `MALDIassay`

## Value

A tibble with the columns `mzIdx`, `mz`, `model` (`4PL`, `5PL`, `BC` or
`none`) and `npar`.

## Details

A feature gets four parameters if a dose-response curve describes it. If
that fit fails, five parameters are tried, and if there is no curve at
all the feature gets a flat line - the placeholder both engines use.

The differences matter: a `5PL` curve can describe a feature that a four
parameter curve cannot, and `none` says that the feature has no
dose-response behaviour. Without this column all three look like a
fitted curve in the statistics.

## Examples

``` r
data(Blank2022res)
head(getFitModel(Blank2022res))
#> # A tibble: 6 × 4
#>   mzIdx    mz model  npar
#>   <int> <dbl> <chr> <dbl>
#> 1     1  407. 4PL       4
#> 2     2  428. 4PL       4
#> 3     3  439. 4PL       4
#> 4     4  439. 4PL       4
#> 5     5  567. 4PL       4
#> 6     6  676. 4PL       4
```
