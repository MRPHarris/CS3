#' Obtain PARAFAC component maxima value within an EEM.
#'
#' @description Using the max ex/em wavelength coordinates of a PARAFAC component (maxima),
#' obtain the intensity value at those coordinates within an EEM. EEM must be reasonably similar
#' to the pfmodel in terms of ex and em bounds, and ex and em divs (i.e. resolution/increments)
#'
#' @param eem an EEM object compliant with the EEM/eemR/staRdom framework, matching
#' the pfmodel to a reasonable degree
#' @param pfmodel a PARAFAC model object. Single output from staRdom::eem_parafac.
#' @param comp numeric, number of the component to be targeted within the supplied PARAFAC model.
#' @param force_correct TRUE/FALSE to attempt to coerce the EEM to be the same
#' dimensions/bandwidth spacing as the PARAFAC model using spline interpolation.
#' @param complete_peak_ex TRUE/FALSE to use the gradient method to find the max
#' intensity (i.e. peak) following the removal of an incomplete peak. Ex only.
#'
#' @references
#'
#'
#'
#' @importFrom dplyr filter
#'
#' @export
#'
pfcomp_pickmaxima <- function(eem,
                              pfmodel,
                              comp,
                              force_correct = FALSE,
                              complete_peak_ex = FALSE){
  # Var pass
  tgt_eem <- eem
  # Parse component
  pf_peak_spectra <- extrpf_peak_spectra_int(pfmodel, component = comp)
  # Get target ex and em
  target_em <- pf_peak_spectra$max_em[1]
  target_ex <- pf_peak_spectra$max_ex[1]
  # Incomplete peak trimmming
  if(isTRUE(complete_peak_ex)){
    target_excomp <- as.matrix(pfmodel$C[,comp])
    complete_ex <- extract_complete_peak(target_excomp,target_excomp, return_trough = F) # gradient peak trimming.
    target_ex <- as.numeric(rownames(complete_ex$mat1)[which(complete_ex$mat1 == max(complete_ex$mat1))])
  }
  # EEM picking
  if(class(tgt_eem) != 'eem'){
    stop('MQL_eem must be an object of class "eem"')
  }
  dimcheck <- compare_dims_eem_pf(pfmodel = pfmodel, eem = tgt_eem)
  if(!all(dimcheck$Pass)){
    message("Comparison of pfmodel and background/MQL/MDL EEM:")
    print(dimcheck)
    if(isTRUE(force_correct)){
      message("Mismatch in background/MQL/MDL emission increments. Spline interpolating to match PARAFAC model.")
      tgt_eem <- conform_eem_to_pf_emvals(tgt_eem, pfmodel)
      message("Done!")
    } else {
      stop("!! PARAFAC model and MQL EEM exhibit ex/em differences, implying a difference in methods. Choose a different EEM, or modify it to match the PARAFAC model.")
    }
  }
  # If they are sufficiently similar, but there is a minor difference in emission increments, we can forge ahead:
  if(!setequal(as.numeric(tgt_eem$em), as.numeric(rownames(pfmodel$B)))){
    # Interpolate EEM to match PARAFAC model
    message("Minor mismatch in EEM emission increments. Spline interpolating to match PARAFAC model.")
    MQL_eem <- conform_eem_to_pf_emvals(tgt_eem, pfmodel)
    message("Done!")
  }
  # Identify LoQ value after Agostino et al., 2021.
  tgt_eem_match <- as.data.frame(tgt_eem) %>%
    dplyr::filter(em == target_em, ex == target_ex)
  tgt_val <- tgt_eem_match$value
  # return
  tgt_val
}
