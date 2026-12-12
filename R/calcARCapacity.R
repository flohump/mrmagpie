#' @title calcARCapacity
#'
#' @description Base planting capacity for re/afforestation per cell: the observed FRA 2025 afforestation of the
#'              country, spread over its cells by establishment potential (potential forest area minus forest
#'              area in 2015). Countries without any afforestation report get the rate of the reporting countries
#'              with establishment potential per hectare of it; afforestation reported in countries without
#'              establishment potential is not kept. Each country's rate is the mean of its reported values in
#'              the two periods with the highest World afforestation, or of all its reported periods if both are blank.
#'
#' @param lpjml Defines LPJmL version for the natveg inputs of the potential forest area.
#' @param climatetype Switch between different GCM climate scenarios.
#'
#' @return magpie object in cellular resolution (lpjcell)
#' @author Florian Humpenoeder
#'
#' @examples
#' \dontrun{
#' calcOutput("ARCapacity", aggregate = FALSE)
#' }

calcARCapacity <- function(lpjml = c(natveg = "LPJmL4_for_MAgPIE_44ac93de"),
                           climatetype = "MRI-ESM2-0:ssp370") {
  potForest <- calcOutput("PotentialForestArea", lpjml = lpjml, climatetype = climatetype,
                          years = "y2015", aggregate = FALSE)
  land <- calcOutput("LanduseInitialisation", aggregate = FALSE, cellular = TRUE, nclasses = "seven",
                     input_magpie = TRUE, cells = "lpjcell", years = "y2015")
  forest <- dimSums(land[, , c("primforest", "secdforest", "forestry")], dim = 3)
  potential <- setYears(potForest - forest, NULL)
  potential[potential < 0] <- 0
  potCountry <- dimSums(potential, dim = c("x", "y"))

  # one value per reporting period at its start year (the reader also copies values to years in between);
  # without conversion blanks stay NA
  periods <- c("y1990", "y2000", "y2010", "y2015", "y2020")
  fra <- collapseNames(readSource("FRA2025", "afforestation", convert = FALSE)[, periods, ]) / 1000
  reporting <- intersect(where(dimSums(!is.na(fra), dim = 2) > 0)$true$regions, getItems(potCountry, 1))
  fra <- fra[reporting, , ]
  worldByPeriod <- dimSums(fra, dim = 1, na.rm = TRUE)
  topPeriods <- getYears(worldByPeriod)[order(worldByPeriod, decreasing = TRUE)[1:2]]
  meanReported <- function(x) dimSums(x, dim = 2, na.rm = TRUE) / pmax(dimSums(!is.na(x), dim = 2), 1)
  rate <- meanReported(fra[, topPeriods, ])
  blankInTop <- dimSums(!is.na(fra[, topPeriods, ]), dim = 2) == 0
  rate[blankInTop] <- meanReported(fra)[blankInTop]

  # rate per hectare of establishment potential: observed where reported, pooled elsewhere
  perHa <- potCountry
  withPotential <- reporting[as.vector(potCountry[reporting, , ]) > 0]
  perHa[, , ] <- sum(rate[withPotential, , ]) / sum(potCountry[withPotential, , ])
  observed <- rate / potCountry[reporting, , ]
  observed[potCountry[reporting, , ] <= 0] <- 0
  perHa[reporting, , ] <- observed

  cellMap <- data.frame(country = getItems(potential, dim = "iso", full = TRUE), cell = getItems(potential, dim = 1))
  out <- potential * toolAggregate(perHa, cellMap, from = "country", to = "cell")[getItems(potential, dim = 1), , ]
  getNames(out) <- NULL

  return(list(x = out,
              weight = NULL,
              unit = "Mha per yr",
              description = "Base planting capacity for re/afforestation from FRA 2025",
              isocountries = FALSE))
}
