# Fit dose-response curves

Fit dose-response curves

## Usage

``` r
fitCurve(
  spec,
  unit = c("M", "mM", "uM", "nM", "pM", "fM"),
  varFilterMethod = c("mean", "median", "q25", "q75", "none"),
  monoisotopicFilter = FALSE,
  averageMethod = c("mean", "median", "sum"),
  normMz = NULL,
  normTol = 0.1,
  alignTol = 0.01,
  binTol = 2e-04,
  SNR = 3,
  halfWindowSize = 3,
  allowNoMatches = TRUE,
  normMeth = c("mz", "TIC", "median", "none"),
  SinglePointRecal = TRUE,
  verbose = TRUE,
  fitEngine = "drc",
  fitModel = c("prefer4PL", "best", "4PL", "5PL")
)
```

## Arguments

- spec:

  List of MALDIquant::MassSpectrum

- unit:

  Character, unit of concentration. Used to calculate the concentration
  in Moles so that pIC50 is correct. Set to "M" if you dont want changes
  in your concentrations.

- varFilterMethod:

  Character, function applied for high variance filtering. One of the
  following options `mean` (default), `median`, `q25`, `q75` or `none`
  (no filtering).

- monoisotopicFilter:

  Logical, filter peaks and just use monoisotopic peaks for curve fit.

- averageMethod:

  Character, aggregation method for average mass spectra ("mean" or
  "median")

- normMz:

  Numeric, mz used for normalization AND for single point recalibration.

- normTol:

  Numeric, tolerance in Dalton to match normMz

- alignTol:

  Numeric, tolerance for spectral alignment in Dalton.

- binTol:

  Numeric, tolerance for binning of peaks.

- SNR:

  Numeric, signal to noise ratio for peak detection.

- halfWindowSize:

  2ction. See
  [`MALDIquant::detectPeaks()`](https://rdrr.io/pkg/MALDIquant/man/detectPeaks-methods.html).

- allowNoMatches:

  Logical, if normMz can not be found in a spectrum, proceed and exclude
  spectrum or stop

- normMeth:

  Character, normalization method. Can either be "TIC", "median" or
  "mz". If "mz" then the normMz is used. If none no normalization is
  done.

- SinglePointRecal:

  Logical, perform single point recalibration to normMz

- verbose:

  Logical, print logs to console.

- fitEngine:

  Character, the engine used for the dose-response curves. `drc` is the
  only one; `nplr` was removed and is mapped to it with a warning.

- fitModel:

  Character, how the curve family is chosen for the engine `drc`.
  `"prefer4PL"` (default) takes the four parameter curve whenever it
  fits and falls back to five parameters only when it does not; `"best"`
  fits both families and lets AIC decide. The latter follows the advice
  that a significant lack of fit means the family is too rigid - at the
  price of one more fit per feature.

## Value

Object of class `MALDIassay`. The most important slot is `fits` which
contains the IC50 curve fits.

## Examples

``` r
data(Blank2022spec)

fitCurve(spec = Blank2022spec,
         SinglePointRecal = TRUE, 
         normMz = 760.585, 
         alignTol = 0.1, 
         normTol = 0.1,
         varFilterMethod = "mean") 
#> found mz 760.585 in 32 / 32 spectra
#> 10:13 mzshift was -0.07964664 in mean and 0.08278404  abs. max.
#> 10:13 normalizing... 
#> 10:13 aligning spectra... 
#> 10:13 calculating mean spectra... 
#> 10:13 Building intensity matrix and applying variance filter... 
#>       Found 216 peaks in total.
#> 10:13 fitting curves... 
#>       Found 23 peaks with high variance using `mean` method.
#> fitting 406.775 (1/23)
#> fitting 406.914 (2/23)
#> fitting 407.933 (3/23)
#> fitting 408.897 (4/23)
#> fitting 409.006 (5/23)
#> fitting 409.96 (6/23)
#> fitting 412.753 (7/23)
#> fitting 412.906 (8/23)
#> fitting 422.889 (9/23)
#> fitting 423.933 (10/23)
#> fitting 424.746 (11/23)
#> fitting 424.903 (12/23)
#> fitting 425.784 (13/23)
#> fitting 425.836 (14/23)
#> fitting 425.913 (15/23)
#> fitting 427.873 (16/23)
#> fitting 428.004 (17/23)
#> fitting 428.848 (18/23)
#> fitting 428.971 (19/23)
#> fitting 437.903 (20/23)
#> fitting 438.04 (21/23)
#> fitting 438.891 (22/23)
#> fitting 439.042 (23/23)
#> 10:13 Done! 
#> ------MALDIassay object------
#> 
#> Including 8 concentrations,
#> ranging from 0 to 30 .
#> Normalization on m/z 760.58 ± 0.1 Da.
#> 
#> Single point recalibation on 760.58 with 0.1 Da tolerance.
#> Avg. mass shift before recal.: -0.0796 Da. Max abs. shift: 0.0828 Da.
#> Avg. mass shift after recal. : -0.0127 Da. Max abs. shift: 0.0127 Da.
#> 
#> Found 216 peaks (SNR 3) and 23 high variance peaks
#> using variance filtering method: mean.
#> 
#> Top5-features based on Fold-Change and R²:
#>        mz mzIdx pEC50   R2 log2FC SSMD   V'    Z'  CRS
#> 1 810.623    19 -1.00 0.98   1.59 5.04 0.83  0.27 65.7
#> 2 811.624    20 -0.99 0.98   1.87 4.67 0.80  0.22 65.1
#> 3 804.556    18 -1.21 0.97   2.21 3.97 0.77  0.08 59.4
#> 4 832.601    22 -0.94 0.96   1.94 4.33 0.71  0.14 58.1
#> 5 835.677    23 -0.87 0.94   1.19 3.66 0.47 -0.02 29.7
```
