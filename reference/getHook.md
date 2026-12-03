# The maximum of a biphasic curve

The maximum of a biphasic curve

## Usage

``` r
getHook(object, idx = NULL)
```

## Arguments

- object:

  A `MALDIassay`.

- idx:

  Numeric, one or more feature indices; all features by default.

## Value

A tibble with `mzIdx`, `mz`, `hooked` (logical), `hook_dose` and
`hook_max`.

## Details

Only a feature that is fitted with the Brain-Cousens family has a hook.
The values describe the fitted curve: the concentration where it turns
(`hook_dose`) and how far the turn rises above the baseline, as a share
of the response window (`hook_max`, in percent). Everything is taken
from the curve between the lowest and the highest measured
concentration, because only there it is supported by data.

## Examples

``` r
data(Blank2022res)
head(getHook(Blank2022res))
#> # A tibble: 6 × 5
#>   mzIdx    mz hooked hook_dose hook_max
#>   <int> <dbl> <lgl>      <dbl>    <dbl>
#> 1     1  407. FALSE         NA       NA
#> 2     2  428. FALSE         NA       NA
#> 3     3  439. FALSE         NA       NA
#> 4     4  439. FALSE         NA       NA
#> 5     5  567. FALSE         NA       NA
#> 6     6  676. FALSE         NA       NA
```
