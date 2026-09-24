#' Generate mean component-sample similarity scores.
#'
#' @description Produce a mean of PARAFAC component-sample similarity scores, with
#'        option for limit of quantification (LoQ) threshold. Options also to set a loadings
#'        'floor' to exclude values below a certain intensity.
#'
#' @param per_eem_ssc_res an output from per_eem_ssc. Either a single-component data.frame, or a list containing the results of multiple components from a PARAFAC model.
#' @param LoQ_threshold logical TRUE/FALSE. If TRUE, the function will only use scores for samples that exceed the LoQ. This can be supplied either by an output from per_eem_ssc() that used a MQL EEM to calculate the LoQ limit, or by setting the parameter set_threshold_pct to a numeric value between 1 and 100.
#' @param set_threshold_pct NULL or numeric value between 1 and 100. A numeric threshold will be calculated by finding this percentage of the maximum fmax for a given component. Values beneath this 'floor' will be excluded from the combined scores calculation.
#' @param fmax_loading Non-normalised A-mode loading values. One of either: (1) If a single component table is supplied to per_eem_ssc_res, a numeric vector containing per-sample component loadings is required. (2) If a whole-model list is supplied to per_eem_ssc_res, loadings should be supplied as a data.frame containing columns corresponding to each component, and named appropriately. It is advised in this case to use an output of eemUtils::extrpf_loadings() or eemUtils::extrpf_loadings_denorm().
#'
#' @importFrom dplyr filter
#'
#' @export
#'
combined_pessc_scores <- function(per_eem_ssc_res,
                                  LoQ_threshold = TRUE,
                                  set_threshold_pct = NULL,
                                  loading_values = NULL){
  # Takes either a data frame(single component result from per_eem_ssc),
  # or a list (assumed to be a whole-model output containing multiple components)
  if(is.data.frame(per_eem_ssc_res)){
    # Likely the results from a single-component run of per_eem_ssc()
    if(!isTRUE(LoQ_threshold)){
      # No LoQ parsing; easy as
      combined_vals <- data.frame(matrix(NA,nrow = 1, ncol = 5)) %>%
        'colnames<-'(c('mean_mSSC','sd_mSSC','mean_mTCC','sd_mTCC','pct_above_LoQ')) %>%
        mutate(mean_mSSC = mean(per_eem_ssc_res2$mSSC, na.rm = T)) %>%
        mutate(sd_mSSC = sd(per_eem_ssc_res2$mSSC, na.rm = T)) %>%
        mutate(mean_mTCC = mean(per_eem_ssc_res2$mTCC, na.rm = T)) %>%
        mutate(sd_mTCC = sd(per_eem_ssc_res2$mTCC, na.rm = T)) %>%
        mutate(pct_above_LoQ = (nrow(per_eem_ssc_res2)/nrow(per_eem_ssc_res))*100)
      combined_vals
    } else {
      # We are LoQ parsing. Two routes for this.
      if(is.null(set_threshold_pct)){
        # We are taking LoQ values already supplied from per_eem_ssc.
        if(!'above_LoQ' %in% colnames(per_eem_ssc_res)){
          # There isn't an above_LoQ column. Return error.
          stop("LoQ_threshold set to TRUE, but there is no 'above_LoQ' column in the supplied per_eem_ssc_res. ","\n",
               "Either set LoQ_threshold to FALSE, re-run per_eem_ssc with a supplied MQL EEM, ","\n",
               "or supply a numeric percentage value between 1 and 100 to set_threshold_pct.")
        } else {
          # There's a column with LoQ values; use these.
          per_eem_ssc_res2 <- per_eem_ssc_res %>%
            dplyr::filter(above_LoQ == 1)
          # Generate combined values
          combined_vals <- data.frame(matrix(NA,nrow = 1, ncol = 5)) %>%
            'colnames<-'(c('mean_mSSC','sd_mSSC','mean_mTCC','sd_mTCC','pct_above_LoQ')) %>%
            mutate(mean_mSSC = mean(per_eem_ssc_res2$mSSC, na.rm = T)) %>%
            mutate(sd_mSSC = sd(per_eem_ssc_res2$mSSC, na.rm = T)) %>%
            mutate(mean_mTCC = mean(per_eem_ssc_res2$mTCC, na.rm = T)) %>%
            mutate(sd_mTCC = sd(per_eem_ssc_res2$mTCC, na.rm = T)) %>%
            mutate(pct_above_LoQ = (nrow(per_eem_ssc_res2)/nrow(per_eem_ssc_res))*100)
          combined_vals
        }
      } else {
        if(set_threshold_pct < 0 | set_threshold_pct > 100){
          stop("set_threshold_pct must be a value between 0 and 100.")
        }
        # We are excluding certain values, but it's using a LoQ threshold.
        if(length(loading_values) != nrow(per_eem_ssc_res)){
          stop("Length of fmax_loading must be equal to the number of rows in per_eem_ssc_res.")
        }
        per_eem_ssc_res <- per_eem_ssc_res %>%
          mutate(fmax = loading_values) %>%
          mutate(above_LoQ = ifelse(fmax > (max(fmax, na.rm = T) * set_threshold_pct/100),
                                    yes = 1,
                                    no = 0)) %>%
          select(-c(fmax))
        combined_vals <- combined_pessc_scores(per_eem_ssc_res,
                                               LoQ_threshold = TRUE)
      }
      return(combined_vals)
    }
  } else if(is.list(per_eem_ssc_res)){
    # A list; outputs from a model. Recurse via a loop, after adding pct thresholds if necessary.
    if(length(which(grepl("Comp.",colnames(loading_values)))) != length(per_eem_ssc_res)){
      stop("Please supply a data frame to fmax_loading that contains columns of the same number of components","\n",
           "as the per_eem_ssc_res has list elements. The components must match. Columns for component fmax values ","\n",
           "data frame must have colnames of the pattern 'Comp.n' where n is the component number.")
    }
    # Make indexing a bit more straightforward
    if("sample" %in% colnames(loading_values)){
      loading_values <- loading_values %>% select(-c(sample))
    }
    # Use explicit name matching
    combined_val_list <- vector('list', length = length(per_eem_ssc_res)) %>%
      'names<-'(c(names(per_eem_ssc_res)))
    for(c in seq_along(combined_val_list)){
      # c = 1
      this_res <- per_eem_ssc_res[[c]]
      this_fmax <- loading_values[,c]
      combined_val_list[[c]] <- combined_pessc_scores(this_res,
                                                      LoQ_threshold = TRUE,
                                                      set_threshold_pct = set_threshold_pct,
                                                      loading_values = this_fmax)
    }
    return(combined_val_list)
  }
}
