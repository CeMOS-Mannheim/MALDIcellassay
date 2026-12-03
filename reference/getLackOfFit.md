# Lack-of-fit test of the fitted curves

Lack-of-fit test of the fitted curves

## Usage

``` r
getLackOfFit(object, idx = NULL)
```

## Arguments

- object:

  Object of class `MALDIassay`

- idx:

  Numeric, the features to test (all of them by default).

## Value

A tibble with the columns `mzIdx`, `mz`, `F`, `df1`, `df2`, `p_value`
and `systematic_error` (the share of the total variance that is
systematic error instead of noise, 0 to 1), `NA` where the test cannot
be computed.

## Details

The test asks whether the dose-response model describes the data worse
than the replicates of the same concentration do, that is whether there
is structure left in the residuals that the model cannot explain.

For every feature the residual sum of squares of the fit is compared
with the pure error of the replicates (their scatter around the mean of
their concentration) in an F test:

\$\$F = ((SSE - SSPE) / (k - p)) / (SSPE / (N - k))\$\$

with `k` concentrations, `p` parameters and `N` spectra, `k - p` and
`N - k` degrees of freedom. The fit uses the single spectra (see
[`singleSpectraMatrix`](https://cemos-mannheim.github.io/MALDIcellassay/reference/singleSpectraMatrix.md)),
so the test compares like with like.

**A small p value is evidence that the model does not fit.** A large one
is *not* evidence that it does: with 8 to 12 concentrations the test has
little power, and with 16 spectra per concentration it has a lot - a
curve that is good in practice can still be rejected because the
replicates are precise enough to resolve a deviation that does not
matter. Use it to mark the features that are demonstrably not a
dose-response curve, not to certify the others.

The size of the deviation is the column `systematic_error`: the share of
the total variance that the model cannot explain and that is not noise.
Together with `R2` (the share explained) and the pure error it adds up
to one, so a feature can have a tiny p value and still be described
well - 93.0 % explained and 1.6 % systematic error is the published
target of Unger2020, with p = 5.6e-07.

The test needs replicates per concentration. Without them there is no
pure error and the function returns `NA`.

## Examples

``` r
data(Blank2022res)
head(getLackOfFit(Blank2022res))
#> # A tibble: 6 × 7
#>   mzIdx    mz     F   df1   df2 p_value systematic_error
#>   <int> <dbl> <dbl> <dbl> <int>   <dbl>            <dbl>
#> 1     1  407. 0.820     4    24   0.525           0.0969
#> 2     2  428. 0.122     4    24   0.973           0.0121
#> 3     3  439. 0.293     4    24   0.880           0.0385
#> 4     4  439. 0.423     4    24   0.790           0.0555
#> 5     5  567. 0.421     4    24   0.792           0.0357
#> 6     6  676. 0.733     4    24   0.578           0.0338
```
