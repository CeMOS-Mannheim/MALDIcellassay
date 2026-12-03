# Get the engine the dose-response curves were fitted with

Get the engine the dose-response curves were fitted with

## Usage

``` r
getFitEngine(object)
```

## Arguments

- object:

  Object of class MALDIassay

## Value

Character, `drc`. Before the engine was recorded the package fitted with
`nplr`, which is gone; such an assay has to be fitted again.

## Examples

``` r
# see example for `fitCurve()` to see how this data was generated
data(Blank2022res)
getFitEngine(Blank2022res)
#> [1] "drc"
```
