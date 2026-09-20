#' Perform spectral smoothing with a Savitzky-Golay filter.
#'
#' @description Use a Savitzky-Golay filter to smooth a spectra. Includes handling
#' for negative values. Smoothing is performed using signal::sgolayfilt.
#'
#' @param mat an input data.matrix
#' @param rev_spec TRUE/FALSE to reverse the input matrix prior (and following) filter calculation. May reduce short-wavelength boundary artefacts.
#' @param neg_to_0 TRUE/FALSE to set negative values to 0. Defaults to true
#' @param p filter order. See ?signal::sgolayfilt
#' @param n window filter size (must be odd). See \code{?signal::sgolayfilt}
#' @param ... arguments passed on to signal::sgolayfilt
#'
#' @importFrom signal sgolayfilt
#'
#' @noRd
#'
sg_smooth <- function(mat, rev_spec = TRUE, neg_to_0 = FALSE, p = 2, n = 21, m = 0, ts = 1){
  # Apply Savitzky-Golay smoother.
  # Reversing spectra as in practice this seems to reduce boundary artefacts at shorter wavelengths
  mat_init = mat # preserve initial matrix for rownames
  if(isTRUE(rev_spec)){
    mat <- mat[nrow(mat):1,]
  }
  mat_smth <- sgolayfilt(mat, p = p, n = n, m = m, ts = 1) %>%
    data.matrix() %>%
    'rownames<-'(c(rownames(mat)))
  if(isTRUE(rev_spec)){
    mat_smth <- mat_smth[nrow(mat_smth):1,] %>% data.matrix() %>% 'rownames<-'(c(rownames(mat_init)))
  }
  if(isTRUE(neg_to_0)){
    mat_smth[1][mat_smth[1] < 0] <- 0 # Legacy code; unsure why I wrote this. Perhaps an issue with first/last rows trending to <0?
  }
  mat_smth
}
