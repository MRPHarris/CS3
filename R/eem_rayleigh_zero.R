#' Ensure that wavelengths where Ex > Em are set to 0 when removing 1st-order Rayleigh scattering.
#'
#' @description A modification to eemR's scatter removal function that ensures wavelengths proximal to
#'      the 1st order Rayleigh scatter line where Excitation > Emission are set to 0, ensuring there is
#'      no impossible fluorescence upon subsequent interpolation over scattering areas.
#'
#' @param eem an eem object compliant with the eem/eemR/staRdom framework
#' @param order integer, either 1 for first order or 2 for second order
#' @param width width in nm for the scatter excission
#' @param corr0 logical; TRUE/FALSE; if TRUE, ensures wavelengths where Ex > Em are set to an intensity of 0.
#'
#' @references
#' Massicotte P (2024). _eemR: Tools for Pre-Processing Emission-Excitation-Matrix (EEM) Fluorescence
#' Data_. R package version 1.0.1.9000, commit 04e9f6b76624d5e2dc9d3db64e5993ede0a5ebf9,
#' <https://github.com/PMassicotte/eemR>
#'
#' @noRd
#'
eem_rayleigh_zero <- function (eem, order = 1, width = 10, corr0 = TRUE){
  if (class(eem) == "eemlist") {
    res <- lapply(eem, eem_rayleigh_zero,
                  order = order, width = width)
    class(res) <- class(eem)
    return(res)
  }
  x <- eem$x
  em <- eem$em
  ex <- eem$ex
  ind1 <- mapply(function(x) em <= x, order * ex)
  ind2 <- mapply(function(x) em <= x, order * ex + width)
  ind3 <- ifelse(ind1 + ind2 == 1, NA, 1)
  x <- x * ind3
  if(isTRUE(corr0)){
    ind4 <- mapply(function(x) em <= x, ex)
    ind5 <- ifelse(ind4 == 1, 0, 1)
    x <- x * ind5
  }
  res <- eem
  res$x <- x
  attributes(res) <- attributes(eem)
  attr(res, "is_scatter_corrected") <- TRUE
  class(res) <- class(eem)
  return(res)
}
