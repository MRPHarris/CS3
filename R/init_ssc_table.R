#' Initialise an SSC table
#'
#' @description create an empty SSC table using vars specific to the eemlist
#' and higher-level function options.
#'
#' @param eemlist A list of EEMs, compliant with the eemR/staRdom framework.
#' @param modified_metrics TRUE/FALSE to include modified metrics
#'
#' @noRd
#'
init_ssc_table <- function(eemlist,
                           modified_metrics){
  types <- c("tcc","ssc","alpha","beta")
  cats <- c("excitation","emission")
  types_pst <- paste(rep(cats, each = length(types)), types, sep = "_")
  SSC_table <- data.frame(matrix(NA, nrow = length(eemlist), ncol = length(types_pst)))
  colnames(SSC_table) <- types_pst
  if(isTRUE(modified_metrics)){
    SSC_table$mSSC <- NA
    SSC_table$mTCC <- NA
  }
  SSC_table$sample <- unlist(lapply(eemlist,"[[","sample"))
  SSC_table
}
