#' @title calcPlantationShare
#' @description Share of plantation forest in the planted forest of the 1995 land initialisation: the FRA 2025
#' country share (mrland \code{calcPlantedForest}) on every cell, weighted by the cell's planted forest area.
#' Clusters without planted forest get the land-area-weighted share.
#'
#' @return magpie object in cellular resolution with the planted forest area as weight
#' @author Florian Humpenoeder
#' @seealso \code{\link{calcPlantationClimateClass}}
#'
#' @examples
#' \dontrun{
#' calcOutput("PlantationShare", aggregate = "cluster")
#' }
calcPlantationShare <- function() {
  landIni <- calcOutput("LanduseInitialisation", nclasses = "seven", aggregate = FALSE, cellular = TRUE,
                        cells = "lpjcell", input_magpie = TRUE, years = "y1995")
  planted <- setYears(landIni[, , "forestry"], NULL)
  countryShare <- calcOutput("PlantedForest", aggregate = FALSE)
  stopifnot(length(countryShare) == nregions(countryShare))
  # a cell of a country without share stops the selection
  cellMap <- data.frame(country = getItems(planted, dim = "iso", full = TRUE), cell = getItems(planted, dim = 1))
  cellShare <- toolAggregate(countryShare[unique(cellMap$country), , ], cellMap, from = "country", to = "cell")
  getSets(cellShare, fulldim = FALSE)[1] <- "x.y.iso"

  return(list(x = cellShare,
              weight = toolFallbackWeight(planted, setYears(dimSums(landIni, dim = 3), NULL)),
              unit = "share",
              min = 0,
              max = 1,
              description = "Share of plantation forest in planted forest (FRA 2025 country shares)",
              isocountries = FALSE))
}
