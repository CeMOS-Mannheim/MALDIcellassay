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
  fitModel = c("prefer4PL", "best", "4PL", "5PL"),
  onLog = NULL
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

- onLog:

  Optional function called with `(level, message)` for every line the
  fit reports, `level` being `"DEBUG"`, `"INFO"` or `"WARN"`. A caller
  that keeps a log file passes its own logger here; `NULL` (default)
  prints to the console as before.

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
#> 08:37 mzshift was -0.07964664 in mean and 0.08278404  abs. max.
#> 08:37 normalizing... 
#> 08:37 aligning spectra... 
#> 08:37 calculating mean spectra... 
#> 08:37 Building intensity matrix and applying variance filter... 
#>       Found 216 peaks in total.
#> 08:37 fitting curves... 
#>       Found 23 peaks with high variance using `mean` method.
#> fitting 406.914 (1/23)
#> fitting 428.004 (2/23)
#> fitting 438.891 (3/23)
#> fitting 439.042 (4/23)
#> fitting 566.962 (5/23)
#> fitting 676.485 (6/23)
#> fitting 703.586 (7/23)
#> fitting 725.55 (8/23)
#> fitting 726.555 (9/23)
#> fitting 727.552 (10/23)
#> fitting 741.536 (11/23)
#> fitting 756.549 (12/23)
#> fitting 772.541 (13/23)
#> fitting 782.576 (14/23)
#> fitting 783.583 (15/23)
#> fitting 798.564 (16/23)
#> fitting 799.568 (17/23)
#> fitting 804.556 (18/23)
#> fitting 810.623 (19/23)
#> fitting 811.624 (20/23)
#> fitting 824.582 (21/23)
#> fitting 832.601 (22/23)
#> fitting 835.677 (23/23)
#> 08:37 Done! 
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
#>        mz mzIdx pEC50   R2 log2FC SSMD    V'    Z'  CRS
#> 1 824.582    21 -0.33 0.85  -1.39 4.34 -0.03  0.15 27.0
#> 2 798.564    16 -0.48 0.84  -1.10 3.87 -0.03 -0.01 12.5
#> 3 799.568    17 -0.47 0.83  -1.03 3.87 -0.12  0.03 11.2
#> 4 703.586     7 -0.83 0.88   0.89 3.19  0.20 -0.22  3.1
#> 5 772.541    13 -0.55 0.80  -1.00 4.05 -0.26 -0.02  2.7
```
