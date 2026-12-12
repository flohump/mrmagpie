#' @title toolBackcastAgeShares
#' @description Moves the shares of ten-year age classes back in time. Stands younger than the gap are dropped,
#'              the oldest class keeps its share.
#'
#' @param ageShares matrix of age-class shares, one row per cell, the oldest class in the last column
#' @param years     gap in years, a multiple of 5
#' @return matrix of the same form
#'
#' @author Florian Humpenoeder
toolBackcastAgeShares <- function(ageShares, years) {
  if (years < 0 || years %% 5 != 0) {
    stop("toolBackcastAgeShares: backcast needs a multiple of 5 years")
  }
  if (years == 0) {
    return(ageShares)
  }
  oldest <- ncol(ageShares)
  # five-year halves of the classes below the oldest
  halves <- ageShares[, rep(seq_len(oldest - 1), each = 2), drop = FALSE] / 2
  shifted <- cbind(halves[, -seq_len(years / 5), drop = FALSE], matrix(0, nrow(halves), years / 5))
  firstHalf <- seq(1, ncol(shifted), 2)
  backcast <- cbind(shifted[, firstHalf, drop = FALSE] + shifted[, firstHalf + 1, drop = FALSE],
                    ageShares[, oldest])
  colnames(backcast) <- colnames(ageShares)
  return(backcast)
}
