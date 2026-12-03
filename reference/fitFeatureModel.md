# Fit one feature with a given model

Fit one feature with a given model

## Usage

``` r
fitFeatureModel(object, mzIdx, model = c("4PL", "5PL", "BC"))

setFeatureModel(object, mzIdx, model = c("4PL", "5PL", "BC"))
```

## Arguments

- object:

  A `MALDIassay`.

- mzIdx:

  Numeric, the index of the feature in the result.

- model:

  Character, `"4PL"` or `"5PL"`.

## Value

For `fitFeatureModel()` a list with the fitted model (`model`), its
`aic`, `R2`, `pIC50` and `npar`; for `setFeatureModel()` the assay with
that fit replaced.

## Details

Takes the single spectrum intensities of one feature from the result and
fits the requested model to them. One feature takes a few ten
milliseconds, because the data are already there.
