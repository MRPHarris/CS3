#' Trim incomplete lower wavelength peaks from spectral data
#'
#' @description Apply a gradient detection method to identify and trim incomplete
#' peaks towards higher wavenumbers/lower wavelengths. See Murphy (2011) for a detailed
#' breakdown of how the gradient-defined peak identification works.
#'
#' @param mat1 a single spectra in the form of a data.matrix
#' @param mat2 a single spectra in the form of a data.matrix
#' @param tolerance numeric decimal value representing percentage tolerance. 0.05 (5%) by default.
#' @param verbose TRUE/FALSE to return various messages during operation.
#' @param return_trough TRUE/FALSE to, instead of a trimmed spectra, return the trough value used to define the start of the trimmed spectra.
#' @param skip_allneg TRUE/FALSE to skip spectra that contain only negative values.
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
extract_complete_peak <- function(mat1, mat2, tolerance = 0.05, verbose = FALSE, return_trough = TRUE, skip_allneg = TRUE){
  # list matrices
  matrices <- list(mat1,mat2) %>%
    'names<-'(c("mat1","mat2"))
  # Repeated, essential interpolation. Also formats matrix for gradient calcs.
  matrices_interpolated <- lapply(matrices, interpolate_matrix_1nm) %>%
    'names<-'(c("mat1","mat2"))
  # get gradient segments
  gradient_values <- lapply(matrices_interpolated, get_gradient_vals, tolerance = tolerance) %>%
    'names<-'(c("mat1","mat2"))
  # Skip condition: if the matrix starts with positive gradients, it is skipped. Skipping occurs later by
  # setting the trough value to NA.
  counterA <- 0
  skip_condition <- lapply(gradient_values, function(x){
    counterA <- counterA + 1
    if(all(is.na(unlist(x)))){
      checkval <- TRUE # All NA?
    } else if(all(unlist(matrices[counterA]) <= 0) && isTRUE(skip_allneg)){
      checkval <- TRUE # VALUES (not gradients) negative?
    } else if(all(is.na(x$pos))){
      checkval <- TRUE # All gradient values are negative; there can be no peaks. Usually a "full shoulder" feature.
    } else {
      checkval <- x$pos[min(which(!is.na(x$pos)))] < x$neg[min(which(!is.na(x$neg)))] # Does it start with positive gradients?
    }
  })
  # get number of segments per segment object
  # In a typical  incomplete peak scenario the EEM will feature two negative segments and one positive.
  # This code may be defunct; I certainly don't use it for anything other than a warning.
  segments <- lapply(gradient_values, nsegments)
  if(length(which(as.numeric(unlist(segments)) > 2)) > 0 & isTRUE(verbose)){
    message("More than 2 negative gradient sections. Either there's more than two peaks present, or the data is noisy (and you should increase the tolerance value).")
  }
  ## If the above message doesn't trip, proceed.
  # primary peak locations: max intensity value in the given spectra.
  primary_peak_locations <- lapply(matrices, function(mat){
    rownames(mat)[which.max(mat)]
  }) %>%
    `names<-`(c("mat1", "mat2"))
  # Secondary peak locations. Not needed explicitly, but useful.
  counter <- 0
  secondary_peak_locations <- lapply(matrices, function(mat){
    counter <<- counter + 1
    if(all(is.na(unlist(gradient_values[[counter]][['pos']])))){
      val <- NA
    } else {
      val <- binary_search_nearest_int(data = rownames(mat), value = max(gradient_values[[counter]][['pos']], na.rm = TRUE))
      val
    }
  })
  ## trough locations. Looped; couldn't figure out a lapply here.
  trough_wavelengths <- vector("list", length = 2)
  for(v in seq_along(trough_wavelengths)){
    mat <- matrices[[v]]
    neg_grads_it <- gradient_values[[v]][['neg']][!is.na(gradient_values[[v]][['neg']])]
    trough <- neg_grads_it[which(diff(neg_grads_it) != 1)]
    trough_location <- binary_search_nearest_int(data = rownames(mat), value = trough)
    trough_wavelengths[[v]] <- trough_location
  }
  ## Skip handling for spectra that commence with positive gradients (in which case an incomplete peak cannot occur)
  if(any(unlist(skip_condition))){
    skip <- which(unlist(skip_condition))
    if(length(skip) == 2){
      trough_wavelengths <- lapply(trough_wavelengths, function(x){x <- NA})
    } else {
      if(!is.na(trough_wavelengths[[skip]])){
        trough_wavelengths[[skip]] <- NA
      }
    }
  }
  ## Fork in the path: is this function returning the trough location, or spectra trimmed using said trough (if it exists)?
  if(isTRUE(return_trough)){
    ## RETURNING TROUGH LOCATION
    # Return the trough location. If there's no trough in either spectra, return NA.
    troughs <- unlist(trough_wavelengths)
    if(any(is.na(troughs))){
      missing <- which(is.na(troughs))
      if(length(missing) == 1){
        ## ONE TROUGH
        # There's one trough. In this case, set the NA to 0 and carry on.
        troughs[missing] <- 0 # set to 0; the max find below will ignore it.
        ## find the greater of the two wavelengths.
        trough_val <- max(troughs, na.rm = TRUE)
        trough_val # return the trough wavelength value
      } else if(length(missing) == 2){
        ## NO TROUGHS
        # No troughs, but returning the trough locations? NA, then.
        trough_val <- NA
        trough_val # return the trough wavelength value.
      }
    } else {
      ## TWO TROUGHS
      # Two troughs, get the greater one.
      trough_val <- max(troughs, na.rm = TRUE) # Shouldn't be any NA values here, but just in case.
      trough_val # return the trough wavelength value.
    }
  } else {
    ## RETURNING THE TRIMMED SPECTRA.
    # Return the trough location. If there's no trough in either spectra, return NA.
    troughs <- unlist(trough_wavelengths)
    if(any(is.na(troughs))){
      missing <- which(is.na(troughs))
      if(length(missing) == 1){
        ## ONE TROUGH
        # There's one trough. In this case, set the NA to 0 and carry on.
        troughs[missing] <- 0 # set to 0; the max find below will ignore it.
        ## find the greater of the two wavelengths.
        starting_wavelength <- max(troughs)
        secondary_spectra <- lapply(matrices, function(mat){
          mat_new <- data.matrix(mat[which(rownames(mat) == starting_wavelength):nrow(mat),])
        })
        names(secondary_spectra) <- c("mat1","mat2")
        secondary_spectra # Return trimmed spectra
      } else if(length(missing) == 2){
        ## NO TROUGHS
        # No troughs. No trimming occurs; return the matrices untrimmed.
        secondary_spectra <- list(mat1,mat2)
        names(secondary_spectra) <- c("mat1","mat2")
        secondary_spectra # Return untrimmed spectra
      }
    } else {
      ## TWO TROUGHS
      # Two troughs, get the greater one.
      starting_wavelength <- max(troughs, na.rm = TRUE) # Shouldn't be any NA values here, but just in case.
      # New spectra
      secondary_spectra <- lapply(matrices, function(mat){
        mat_new <- data.matrix(mat[which(rownames(mat) == starting_wavelength):nrow(mat),])
      })
      # Return
      names(secondary_spectra) <- c("mat1","mat2")
      secondary_spectra # Return trimmed spectra.
    }
  }
}
