#' Calculate peak statistics
#'
#' @param curveFits       list of curve fits as returned by `MALDIcellassay::calculateCurveFit()`.
#' @param singlePeaks     list of MALDIquant::MassPeaks.
#' @param spec            list of MALDIquant::MassSpectrum.
#'
#' @return
#' A tibble with peak statistics.
#' 
#' @importFrom dplyr join_by
#' @importFrom MALDIquant intensityMatrix isMassPeaksList
#' @export
#' @examples
#' data(Blank2022intmat)
#' fits <- calculateCurveFit(Blank2022intmat, idx = 1:5)
#' 
#' peakstats <- calculatePeakStatistics(curveFits = fits, 
#'                                      singlePeaks = Blank2022peaks, 
#'                                      spec = Blank2022spec)
#' head(peakstats)
calculatePeakStatistics <- function(curveFits, singlePeaks, spec) {
  if (!is.list(curveFits)) {
    stop("curveFits must be a list of curve fits. See MALDIcellassay::calculateCurveFit().\n")
  }
  if (!isMassPeaksList(singlePeaks)) {
    stop("singlePeaks must be a list of MALDIquant::MassPeaks.\n")
  }
  if (is.null(names(singlePeaks))) {
    stop("singlePeaks must have concentrations as names!\n")
  }
  
  if(isMassPeaksList(spec)) {
    intensityMatrix <- intensityMatrix(singlePeaks)
  } else {
    intensityMatrix <- intensityMatrix(singlePeaks, spec)  
  }
  
  rownames(intensityMatrix) <- names(singlePeaks)

  # the fits carry the m/z of their feature as name; the join below is a string
  # join, so a name that does not match a column ends in an empty table without
  # a word - say it instead
  fit_names <- names(curveFits)
  if (is.null(fit_names) || any(!nzchar(fit_names))) {
    stop("curveFits must be named by the m/z of their feature.\n")
  }
  unknown <- setdiff(fit_names, colnames(intensityMatrix))
  if (length(unknown) > 0L) {
    stop("curveFits name m/z values the intensity matrix does not contain: ",
         paste(unique(unknown), collapse = ", "), "\n", call. = FALSE)
  }

  fit_df <- lapply(curveFits, function(x) {
    model <- x$model

    res_df <-
      suppressMessages(
      suppressWarnings(
        as_tibble(
          .fitGoodness(model)
        )
      )
    ) %>%
      mutate(
        fc = calculateFC(model),
        pIC50 = .getEstimates(model, 0.5)
      )
    return(res_df)
  }) %>%
    bind_rows(.id = "mz") %>%
    rename("R2" = "gof")

  stat_df <-
    intensityMatrix %>%
    as_tibble() %>%
    mutate(sample = rownames(intensityMatrix)) %>%
    gather("mz", "int", -"sample") %>%
    arrange(as.numeric(.data[["mz"]])) %>%
    group_by(.data[["sample"]], .data[["mz"]]) %>%
    summarise(
      min = min(.data$int, na.rm = TRUE),
      mean = mean(.data$int, na.rm = TRUE),
      max = max(.data$int, na.rm = TRUE),
      stdev = sd(.data$int, na.rm = TRUE),
      "cv%" = .data$stdev / .data$mean * 100
    ) %>%
    ungroup() %>%
    left_join(fit_df, by = join_by("mz")) %>%
    filter(!is.na(.data$R2)) %>%
    arrange(as.numeric(.data[["mz"]])) %>%
    mutate(mzIdx = as.numeric(as.factor(as.numeric(.data$mz)))) 
  return(stat_df)
}
