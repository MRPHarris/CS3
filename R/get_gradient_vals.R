#' Find the wavelength values of positive and negative gradients in a matrix.
#'
#' @description Use a discrete numerical gradient to find all gradient values in a given matrix.
#'
#' @param mat a data.matrix
#' @param tolerance a decimal representing percentage tolerance. 0.01 (1%) by default.
#'
#' @references
#' Murphy, K. R. (2011). notes A Note on Determining the Extent of the Water Raman Peak
#' in Fluorescence Spectroscopy. Applied Spectroscopy, 65(2), 233–236. https://doi.org/10.1366/10-06136.
#'
#' Murphy, K. R., Stedmon, C. A., Graeber, D. and Bro, R.: Fluorescence spectroscopy
#' and multi-way techniques. PARAFAC, Anal. Methods, 5, 6557-6566, 2013.
#'
#' @importFrom stats smooth
#'
#' @noRd
#'
get_gradient_vals <- function(mat, tolerance = 0.01){
  RAMmat <- mat
  RAMmat <- as.matrix(t(RAMmat))
  col_ok = apply(RAMmat,2,function(x)!any(is.na(x))) # identify columns containing NAs, assign logical T/F
  RAMmat <- as.matrix(RAMmat[,col_ok]) # remove NAs
  # Next: passing to MATLAB code.
  # Perform checks and read functions.
  if(ncol(RAMmat) < nrow(RAMmat)){ # check that the data is in rows. If not, transpose.
    RAMmat = t(RAMmat)
  } # Ensure R is in rows, not columns. Transposes if in columns.
  # Use ispos to confirm wavelengths are in the first row of RAMmat.
  if(ispos(Xmatrix = pracma::gradient(RAMmat[1,])) == 0){
    warning("check that wavelengths are in the first row of RAMmat, and that scans for different samples are in subsequent rows!")
  }
  # Next: iterate along n samples, determining gradients.
  NoSamples = as.numeric(length(RAMmat[,1])) - 1 # n samples. Leave for now.
  gradient_list <- vector("list", length = NoSamples)
  # for(z in seq_along(gradient_list)){
  # zn <- formatC(z, width = 2, format = "d", flag = "0") # formatted sample numbers (for <100 sample groups)
  # tolcheck <- tolerance.
  # tolerance; what's the minimum acceptable gradient threshold? 1% to start.
  tolcheck <- tolerance
  # R <- RAMmat[c(1,z+1),] # pull out sample data.
  R <- RAMmat
  x = R[1,]
  y = R[2,]
  g <- pracma::gradient(R[2,]) # determine gradient, return y output.
  sg = forecast::ma(g, 5, TRUE) #5 point moving average
  sg2 = smooth(g)
  sg <- as.matrix(sg)
  #Identify sequences of positive and negative gradients
  # wtf is sequence?
  sequence = 8
  p = matrix(0,nrow=length(sg),ncol=1)
  n = p
  sq = sequence - 1
  for (i in seq_along(1:length(sg))){
    sgsub_pos = sg[i]
    p[i] = ispos(sgsub_pos)
  } # logical 1/0 for positives
  for (i in seq_along(1:length(sg))){
    sgsub_neg = sg[i]
    n[i] = isneg(sgsub_neg)
  } # logical 1/0 for negatives
  sgp = sg*p
  sgn = sg*n
  # restrict gradient bounds to avoid rayleigh scatter in determining the maximum gradient
  min_wl_ind <- as.numeric(which(R[1,] == min(R[1,])))
  max_wl_ind <- as.numeric(which(R[1,] == max(R[1,])))
  sgmax = max(sg[x > min_wl_ind], na.rm = TRUE)
  # incorporate tolerance.
  xi = x[sgp - tolcheck*sgmax > 0]
  sgpi = sgp[sgp - tolcheck*sgmax > 0]
  xf = x[sgn + tolcheck*sgmax < 0]
  sgnf = sgn[sgn + tolcheck*sgmax < 0]
  # xi are the indices of positive gradients. xf of negative gradient locations.
  # format, add to list
  grad_list_it <- list(xi,xf)
  names(grad_list_it) <- c("pos","neg")
  grad_list_it
}
