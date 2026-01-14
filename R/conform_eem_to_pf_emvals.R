#' Interpolate emission increments of EEM to match a PARAFAC model
#'
#' @description Using spline interpolation provided by spline(), interpolate
#' along each emission scan within an EEMto match the increments used in a
#' PARAFAC model. Generally only best to perform this function on EEMs that pass
#' a rough comparison check, such as that provided by compare_dims_eem_pf.
#'
#' @param eem an EEM object compliant with the eem/eemR/staRdom framework.
#' @param pfmodel A PARAFAC model object returned by staRdom::eem_parafac or an
#' equivalent function.
#' @param rayleigh1_width numeric value in nm of the width of the 1st order
#' rayleigh line, which is re-masked and interpolated to ensure no intensity
#' values exist at wavelengths where Ex > Em.
#' @param cores number of cores to use to interpolate missing values.
#'
#' @importFrom magrittr %>%
#' @importFrom staRdom eem_interp
#' @importFrom parallel detectCores
#'
#' @noRd
#'
conform_eem_to_pf_emvals <- function (eem,
                                      pfmodel,
                                      rayleigh1_width = 10,
                                      cores = detectCores(logical = FALSE)){
  # Prep
  eemdf <- as.data.frame(eem, gather = F)
  pfdf <- as.data.frame(extrpf_eems(pfmodel)[[1]], gather = F)
  # Divs em
  eem_emdivs <- as.numeric(rownames(eemdf))
  pf_emdivs <- as.numeric(rownames(pfdf))
  new_eemdf <- lapply(eemdf,function(emscan){
    div_it <- as.matrix(emscan)
    rownames(div_it) <- eem_emdivs
    new_emscan <- do.call(cbind.data.frame, spline(x = eem_emdivs, y = div_it, xout = pf_emdivs))
    new_emscan <- new_emscan$y
    new_emscan
  }) %>%
    as.data.frame() %>%
    'rownames<-'(c(pf_emdivs)) %>%
    'colnames<-'(c(colnames(pfdf))) %>%
    eemdf_to_eem_int(sample = eem$sample)
  # Ensure no negative values.
  eeml <- list(new_eemdf) %>% 'class<-'(c('eemlist')) %>%
    eem_rayleigh_zero(order = 1, width = rayleigh1_width) %>%
    eem_interp(cores = cores)
  new_eem <- eeml[[1]] %>% 'class<-'(c('eem'))
  new_eem
}
