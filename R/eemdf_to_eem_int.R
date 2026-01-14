#' EEM object constructor
#'
#' @description Turn a dataframe into an EEM.
#'
#' @param eemdf the dataframe to be coerced to an EEM object.
#' @param file filename of the EEM, if applicable.
#' @param sample the samplename of the EEM, if applicable.
#' @param location the location of the EEM file, if applicable.
#' @param gathered TRUE/FALSE is the eemdf in a short (not gathered; FALSE) or a long (gathered; TRUE) format?
#'
#' @references
#' Pucher M, Wünsch U, Weigelhofer G, Murphy K, Hein T, Graeber D (2019). “staRdom: Versatile Software
#' for Analyzing Spectroscopic Data of Dissolved Organic Matter in R.” _Water_, *11*, 2366.
#' doi:10.3390/w11112366 <https://doi.org/10.3390/w11112366>,
#' <https://www.mdpi.com/2073-4441/11/11/2366>.
#'
#' @importFrom magrittr %>%
#' @importFrom tidyr spread
#' @importFrom dplyr select
#'
#' @noRd
#'
eemdf_to_eem_int <- function(eemdf,
                             file = NULL,
                             sample = NULL,
                             location = NULL,
                             gathered = FALSE){
  # code adapted from staRdom's .eem_csv importer.
  x <- eemdf
  if(!isTRUE(gathered)){
    # The eem is in a short, non-gathered format.
    ex <- colnames(x)[] %>% as.numeric()
    em <- rownames(x) %>% as.numeric()
    x <- x[,] %>% as.matrix() %>% unname()
    x <- x[!is.na(em),!is.na(ex)]
    ex <- ex[!is.na(ex)]
    em <- em[!is.na(em)]
    l <- list(
      file = file,
      sample = sample,
      x = x,
      ex = ex,
      em = em,
      location = location
    )
    class(l) <- "eem"
    return(l)
  } else {
    # The eem is in a long or 'gathered' format.
    gath_df <- eemdf
    gath_df$value <- as.numeric(as.character(gath_df$value)) # factor management
    if("sample" %in% colnames(gath_df)){
      gath_df <- subset(gath_df, select = -c(sample))
    }
    if(colnames(gath_df)[3] == "z"){
      gath_df_short <- spread(data = gath_df, key = "ex", value = "z")
    } else {
      gath_df_short <- spread(data = gath_df, key = "ex", value = "value")
    }
    rnames <- as.matrix(gath_df_short[,1])
    rownames(gath_df_short) <- as.numeric(rnames)
    gath_df_short <- select(gath_df_short, -c(1))
    eem <- eemdf_to_eem(eemdf = gath_df_short,
                        file = file,
                        sample = sample,
                        location = location,
                        gathered = FALSE)
    return(eem)
  }
}
