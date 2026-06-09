#' Get SSC along with alpha and beta penalty terms
#'
#' @description Calculate shift- and shape sensitive congruence (Wunsch et al., 2019)
#' and additionally return the peak position and penalty terms. An expansion of the
#' ssc() function from the staRdom package, with an included incorporation of peak
#' detection wavelengths so that external spectra-trimming algorithms
#' (e.g., extract_complete_peak()) can apply this to spectra subsets.
#'
#' @param mat1 a matrix
#' @param mat2 a matrix
#' @param tcc TRUE/FALSE to return only TCC value instead of SSC, alpha and beta.
#' @param alpha_start NULL or a value to set the starting point for peak detection. If a numeric value is supplied, in nanometres, this will be set as the start of the search for the peak position in each spectra. If the value is NULL or NA, the operation is ignored.
#' @param abs_beta TRUE/FALSE to use the absolute value of both mats when calculating the beta term. This prevents negative values in either mat from reducing the penalty score.
#'
#' @references
#' Wünsch, U. J., Bro, R., Stedmon, C. A., Wenig, P., & Murphy, K. R. (2019).
#' Emerging patterns in the global distribution of dissolved organic matter fluorescence.
#' Analytical Methods, 11(7), 888–893. https://doi.org/10.1039/C8AY02422G
#'
#' Pucher M, Wünsch U, Weigelhofer G, Murphy K, Hein T, Graeber D (2019). “staRdom: Versatile Software
#' for Analyzing Spectroscopic Data of Dissolved Organic Matter in R.” _Water_, *11*, 2366.
#' doi:10.3390/w11112366 <https://doi.org/10.3390/w11112366>,
#' <https://www.mdpi.com/2073-4441/11/11/2366>.
#'
#' @importFrom pracma isempty
#'
#' @noRd
#'
ssc_more_int <- function (mat1,
                          mat2,
                          tcc = FALSE,
                          alpha_start = NULL,
                          abs_beta = TRUE) {
  if (any(is.null(mat1), is.na(mat1), is.null(mat2), is.na(mat2))) {
    a <- NA
  } else {
    a <- lapply(1:ncol(mat1), function(nc) {
      col1 <- mat1[, nc]
      apply(mat2, 2, function(col2) {
        tcc_cal <- sum(col1 * col2)/sqrt(sum(col1^2) *
                                           sum(col2^2))
        if (!tcc) {
          wl <- as.numeric(names(col1))
          if (any(is.na(wl)) | isempty(wl)) {
            stop("SSCs cannot be calculated. Please add wavelengths as rownames of the matrices!")
          }
          if(!is.null(alpha_start) && !is.na(alpha_start)){
            if(!is.numeric(alpha_start)){
              stop("The trough wavelength value used for the modified alpha calculation must be numeric.")
            }
            trough_ind <- as.numeric(which(wl == alpha_start))
            wl_trim <- wl[trough_ind:length(wl)]
            alpha <- abs((wl_trim[which.max(col1[trough_ind:length(col1)])] - wl_trim[which.max(col2[trough_ind:length(col2)])])/diff(range(wl)))
          } else {
            # Normal alpha calculation
            alpha <- abs((wl[which.max(col1)] - wl[which.max(col2)])/diff(range(wl)))
          }
          if(isTRUE(abs_beta)){
            col2abs <- abs(col2)
            col1abs <- abs(col1)
            beta <- abs((sum(col1abs/max(col1abs)) - sum(col2abs/max(col2abs)))/diff(range(wl)))
          } else {
            beta <- abs((sum(col1/max(col1)) - sum(col2/max(col2)))/diff(range(wl)))
          }
          ssc <- tcc_cal - alpha - beta
          ssc <- c(ssc, alpha, beta)
          # rownames(a) <- (c("ssc","alpha","beta"))
        } else {
          tcc_cal
        }
      })
    }) %>% setNames(colnames(mat1)) %>% do.call(rbind, .)
  }
  attr(a, "method") <- ifelse(tcc, "TCC", "SSC")
  if(!isTRUE(tcc)){
    rownames (a) <- c("ssc","alpha","beta")
  }
  a
}
