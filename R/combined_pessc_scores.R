#' Generate average component-sample similarity scores.
#'
#' @description Produce a simple average of PARAFAC component-sample similarity scores, with
#'        option for limit of quantification (LoQ) threshold.
#'
#' @param per_eem_ssc_res an output from per_eem_ssc
#' @param LoQ_threshold logical TRUE/FALSE. If TRUE, the function will only use scores for samples that exceed the LoQ. This will have been calculated previously if an MQL EEM object was supplied to the per_eem_ssc function.
#'
#' @importFrom dplyr filter
#'
#' @export
#'
combined_pessc_scores <- function(per_eem_ssc_res,
                                  LoQ_threshold = TRUE){
  # Input check
  if(isTRUE(LoQ_threshold)){
    # Apply LoQ threshold.
    if(!'above_LoQ' %in% colnames(per_eem_ssc_res)){
      # No LoQ values supplied.
      message("No LoQ threshold info in supplied results table. Defaulting to inclusion of all scores.")
      message("To exclude samples that exhibit per-component intensities below the LoQ, supply per_eem_ssc with an MDL EEM.")
      combined_vals <- data.frame(matrix(NA,nrow = 1, ncol = 3)) %>%
        'colnames<-'(c('mean_mSSC','mean_mTCC','pct_above_LoQ'))
      combined_vals[,'mean_mSSC'] <- mean(per_eem_ssc_res$mSSC, na.rm = T)
      combined_vals[,'mean_mTCC'] <- mean(per_eem_ssc_res$mTCC, na.rm = T)
      combined_vals
    } else {
      # LoQ values supplied.
      per_eem_ssc_res2 <- per_eem_ssc_res %>%
        dplyr::filter(above_LoQ == 1)
      # Generate combined values
      combined_vals <- data.frame(matrix(NA,nrow = 1, ncol = 3)) %>%
        'colnames<-'(c('mean_mSSC','mean_mTCC','pct_above_LoQ'))
      combined_vals[,'mean_mSSC'] <- mean(per_eem_ssc_res2$mSSC, na.rm = T)
      combined_vals[,'mean_mTCC'] <- mean(per_eem_ssc_res2$mTCC, na.rm = T)
      combined_vals[,'pct_above_LoQ'] <- (nrow(per_eem_ssc_res2)/nrow(per_eem_ssc_res))*100
      combined_vals
    }
  } else {
    # No LoQ parsing.
    combined_vals <- data.frame(matrix(NA,nrow = 1, ncol = 3)) %>%
      'colnames<-'(c('mean_mSSC','mean_mTCC','pct_above_LoQ'))
    combined_vals[,'mean_mSSC'] <- mean(per_eem_ssc_res$mSSC, na.rm = T)
    combined_vals[,'mean_mTCC'] <- mean(per_eem_ssc_res$mTCC, na.rm = T)
    combined_vals
  }
}
