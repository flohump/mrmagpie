#' @title calcPlantationClimateClass
#' @description Koeppen-Geiger climate class shares of the timber plantation estate. The cell's class shares are
#' weighted by its plantation area in 1995 (forestry area of the land initialisation times the share of
#' \code{calcPlantationShare}); clusters without plantations get land-area-weighted shares.
#'
#' @return magpie object in cellular resolution with the plantation area as weight
#' @author Florian Humpenoeder
#' @seealso \code{\link{calcPlantationShare}}
#'
#' @examples
#' \dontrun{
#' calcOutput("PlantationClimateClass", aggregate = "cluster")
#' }
calcPlantationClimateClass <- function() {
  koeppen <- calcOutput("ClimateClass", datasource = "koeppen", years = "y2001", aggregate = FALSE)
  landIni <- calcOutput("LanduseInitialisation", nclasses = "seven", aggregate = FALSE, cellular = TRUE,
                        cells = "lpjcell", input_magpie = TRUE, years = "y1995")
  share <- calcOutput("PlantationShare", aggregate = FALSE)
  plantArea <- setYears(landIni[, , "forestry"], NULL) * share[getItems(landIni, dim = 1), , ]

  return(list(x = setYears(koeppen[getItems(landIni, dim = 1), , ], NULL),
              weight = toolFallbackWeight(plantArea, setYears(dimSums(landIni, dim = 3), NULL)),
              unit = "share",
              min = 0,
              max = 1,
              description = "Koeppen-Geiger climate class shares of the timber plantation estate",
              isocountries = FALSE))
}
