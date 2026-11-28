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
                        cells = "lpjcell", input_magpie = TRUE)[, 1995, ]
  share <- calcOutput("PlantationShare", aggregate = FALSE)
  plantArea <- setYears(landIni[, , "forestry"], NULL) * as.vector(share[getItems(landIni, dim = 1), , ])
  landArea <- setYears(dimSums(landIni, dim = 3), NULL)
  # the tiny land-area term decides only in clusters without plantations
  weight <- plantArea + 10^-15 * landArea

  return(list(x = setYears(koeppen[getItems(landIni, dim = 1), , ], NULL),
              weight = weight,
              unit = "share",
              description = "Koeppen-Geiger climate class shares of the timber plantation estate",
              isocountries = FALSE))
}
