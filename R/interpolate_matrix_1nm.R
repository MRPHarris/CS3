#' Interpolate spectra to 1nm wavelength bands.
#'
#' @description A simple interpolating function that ensures spectra are comprised
#' of uniform 1nm bandwidths. Adapted from the Murphy (2011) MATLAB code.
#'
#' @param matrix a data.matrix with wavelengths as rownames
#' @param mat_out TRUE/FALSE to output a matrix of identical format to the input (i.e. a data.matrix with the wavelengths as the rownames)
#'
#' @references
#' Murphy, K. R. (2011). notes A Note on Determining the Extent of the Water Raman Peak
#' in Fluorescence Spectroscopy. Applied Spectroscopy, 65(2), 233–236. https://doi.org/10.1366/10-06136.
#'
#' Murphy, K. R., Stedmon, C. A., Graeber, D. and Bro, R.: Fluorescence spectroscopy
#' and multi-way techniques. PARAFAC, Anal. Methods, 5, 6557-6566, 2013.
#'
#' @importFrom stats approx
#' @importFrom tibble column_to_rownames
#'
#' @noRd
#'
interpolate_matrix_1nm <- function(mat, mat_out = FALSE){
  if(is.null(rownames(mat))){
    stop("Please add wavelengths as the rownames of the input matrix")
  }
  values <- as.numeric(mat)
  wavelengths <- as.numeric(rownames(mat))
  min_wl_ind <- as.numeric(which(wavelengths == min(wavelengths)))
  max_wl_ind <- as.numeric(which(wavelengths == max(wavelengths)))
  wl_for_interp <- seq(min(wavelengths),max(wavelengths),1)
  new_values <- approx(x = wavelengths, # linear interpolation using approx()
                       y = values,
                       xout = wl_for_interp,
                       method = "linear")
  new_values_df <- data.frame(matrix(t(unlist(new_values)), nrow = length(new_values$x), ncol = 2))
  colnames(new_values_df) <- c("wavelength","value")
  if(!isTRUE(mat_out)){
    new_values_df
  } else {
    # Return matrix for other purposes.
    new_values_mat <- new_values_df %>%
      column_to_rownames('wavelength') %>%
      data.matrix
    new_values_mat
  }
}
