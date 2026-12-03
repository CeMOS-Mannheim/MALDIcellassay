# Calculate V'-Factor

Calculate V'-Factor

## Usage

``` r
calculateVPrime(res, idx = NULL)
```

## Arguments

- res:

  Object of class MALDIassay

- idx:

  Numeric, the features to score (all of them by default).

## Value

Numeric vector of V'-factors

## Details

The V'-factor is a generalization of the Z'-factor to a dose-response
curve. See [M.-A. Bray and A. Carpenter, Advanced assay development
guidelines for image-based high content screening and
analysis](https://www.ncbi.nlm.nih.gov/books/NBK126174/pdf/Bookshelf_NBK126174.pdf)
for details. It is defined as: \$\$V' = 1 - 6 \* \sigma_f/\|\mu_p -
\mu_n\|\$\$

with

\$\$\sigma_f = \sqrt{1/N \* \sum{y_fit - y_measured}^2}\$\$

In other words, \\\sigma_f\\ is the standard deviation of residuals.

Note, we do not need to estimate the variance for the mean of the
positive and negative value. So, this function uses the top and bottom
asymptote directly instead of taking the top and bottom concentrations
in consideration.

A curve that does not reach its asymptotes inside the measured
concentrations has none: V' is NA for it, and so is the curve response
score.

## Examples

``` r
# see example for `fitCurve()` to see how this data was generated
data(Blank2022res)

calculateVPrime(Blank2022res) 
#> 406.914179312518 428.004148122325 438.890840417409  439.04236275974 
#>               NA      -2.62334134               NA               NA 
#> 566.961543638002  676.48546371062 703.586302710989 725.549678767662 
#>      -1.29947827               NA       0.19741757               NA 
#> 726.555224351122 727.552261844131 741.536331525695 756.548766477324 
#>               NA               NA      -0.92852032      -0.92725371 
#> 772.540544210589 782.576459866652 783.582670135904 798.563935188934 
#>      -0.25795061               NA               NA      -0.03042562 
#> 799.567533081609 804.556275997241 810.622931490855 811.624377177317 
#>      -0.12345447               NA               NA               NA 
#> 824.581976994136 832.601007890076 835.677399275517 
#>      -0.03027584               NA               NA 
```
