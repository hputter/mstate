#' @import survival
#' @importFrom data.table .N `:=` .SD  
#' @importFrom rlang .data
#' @importFrom graphics box lines par plot polygon text title
#' @importFrom stats as.formula delete.response model.frame model.matrix 
#'   model.offset model.response rnorm terms time aggregate approxfun
#'   quantile rpois weighted.mean approx qnorm
#' @importFrom utils flush.console head tail
#' @importFrom lattice xyplot
#' @importFrom lifecycle deprecated
#' 
#' @useDynLib mstate, .registration=TRUE
NULL