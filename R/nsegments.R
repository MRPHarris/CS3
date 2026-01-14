#' Determine the number of discrete gradient segments.
#'
#' @description given a set of gradients, return the number of uninterrupted positive
#' and negative gradient sequences.
#'
#' @param grads gradient values, returned from get_gradient_vals()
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
nsegments <- function(grads){
  segments <- lapply(1:length(grads), function(g){
    type <- grads[[g]]
    diffs <- diff(type)[which(!is.na(diff(type)))]
    nseg <- as.numeric(length(diffs[diffs > 1])+1)
  })
  names(segments) <- names(grads)
  segments
}
