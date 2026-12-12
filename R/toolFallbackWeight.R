#' @title toolFallbackWeight
#' @description Aggregation weight with a fallback: a tiny land-area term decides only in clusters where the
#'              weight is zero in every cell.
#'
#' @param weight   aggregation weight on cell level
#' @param landArea land area of the cells
#' @return weight plus the fallback term
#'
#' @author Florian Humpenoeder
toolFallbackWeight <- function(weight, landArea) {
  return(weight + 10^-15 * landArea)
}
