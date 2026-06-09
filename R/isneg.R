#' Determine if a matrix contains only negative values
#'
#' @description Negative value determination in a matrix
#'
#' @param Xmatrix the input matrix
#'
#' @references
#' Murphy, K. R. (2011). notes A Note on Determining the Extent of the Water Raman Peak
#' in Fluorescence Spectroscopy. Applied Spectroscopy, 65(2), 233–236. https://doi.org/10.1366/10-06136.
#'
#' Murphy, K. R., Stedmon, C. A., Graeber, D. and Bro, R.: Fluorescence spectroscopy
#' and multi-way techniques. PARAFAC, Anal. Methods, 5, 6557-6566, 2013.
#'
#' @noRd
#'
isneg <- function(Xmatrix){
  has.pos <- apply(as.data.frame(Xmatrix), 1, function(col) any(col > 0))
  if(any(has.pos == TRUE, na.rm = TRUE)){
    TrueOrFalse = 0
  } else {
    TrueOrFalse = 1
  }
  TrueOrFalse
}
