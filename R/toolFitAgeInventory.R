#' @title toolFitAgeInventory
#' @description Iterative proportional fitting of each country's age-class shares to its inventory shares. Every
#'              cell keeps its total; the share not covered by the inventory keeps the current class shares; a
#'              target class without area gets a seed.
#'
#' @param ageAreas area per cell (x.y.iso) and age class
#' @param target   inventory share of the country's area per age class (country level)
#' @return ageAreas with the classes of the countries in target fitted
#'
#' @author Florian Humpenoeder
toolFitAgeInventory <- function(ageAreas, target) {
  stopifnot(nyears(ageAreas) == 1, nyears(target) == 1)
  seed <- 1e-9
  tolerance <- 1e-6
  minArea <- 1e-12
  maxIterations <- 200
  iso <- getItems(ageAreas, dim = "iso", full = TRUE)
  classes <- getNames(ageAreas)
  areas <- matrix(as.numeric(ageAreas), ncol = length(classes))
  for (country in intersect(getItems(target, 1), unique(iso))) {
    targetShares <- as.numeric(target[country, , classes])
    rows <- which(iso == country)
    countryAreas <- areas[rows, , drop = FALSE]
    total <- rowSums(countryAreas)
    if (sum(targetShares) <= 0 || sum(total) <= 0) {
      next
    }
    goal <- targetShares + (1 - sum(targetShares)) * colSums(countryAreas) / sum(countryAreas)
    empty <- colSums(countryAreas) <= 0 & goal > 0
    countryAreas[, empty] <- seed * total
    for (iteration in seq_len(maxIterations)) {
      share <- colSums(countryAreas) / sum(countryAreas)
      countryAreas <- sweep(countryAreas, 2, ifelse(share > 0, goal / share, 0), "*")
      countryAreas <- countryAreas * total / pmax(rowSums(countryAreas), minArea)
      deviation <- max(abs(colSums(countryAreas) / sum(countryAreas) - goal))
      if (deviation < tolerance) {
        break
      }
    }
    if (deviation >= tolerance) {
      vcat(1, "toolFitAgeInventory: inventory fit for ", country, " deviates by ", signif(deviation, 2))
    }
    areas[rows, ] <- countryAreas
  }
  ageAreas[, , ] <- areas
  return(ageAreas)
}
