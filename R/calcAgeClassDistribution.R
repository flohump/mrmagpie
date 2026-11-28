#' @title calcAgeClassDistribution
#' @description Forest area in 15 age classes. With \code{dataset = "GFAD"} (default) the
#' distribution comes directly from the Global Forest Age Dataset (GFAD v1.1, Poulter et al.
#' 2019): per-cell class fractions times cell area, summed over the four forest types.
#' With \code{dataset = "GAMI"} the *age distribution* comes from GAMI v2.1 (Besnard et al.
#' 2024) while the per-cell forest *area* is taken from the GFAD product. GAMI supplies only
#' the within-forest age shares (12 classes, summing to 1); keeping the GFAD forest-area map
#' as the spatial weight conserves each cell's total forest area and isolates the pure
#' age-structure change. GAMI's 12 twenty-year classes are mapped onto the 15 GFAD ten-year
#' classes (each split 50/50 into two adjacent classes; all classes >=140 yr, i.e. GAMI
#' `140-160 ... >299`, collapse into `class15`, the mature bin routed to `acx` in module 28).
#' Where GAMI reports no forest but GFAD does, the GFAD age shape is retained (area-conserving).
#' The GAMI ages are moved back from \code{gamiYear} to 1995, and the classes of each country with an inventory
#' age structure (mrland \code{calcForestAgeInventory}) are fitted to it.
#'
#' Forest of the 1995 land initialisation that the age map does not cover is added to \code{class15} (both
#' datasets; dry woodland and sparse boreal forest outside the GFAD mask, forest cleared between 1995 and the age
#' map, and with GAMI the land of stands younger than the gap between 1995 and \code{gamiYear}).
#' @param cells lpjcell for 67420 cells
#' @param dataset "GFAD" (default) or "GAMI"
#' @param gamiYear GAMI reference year when \code{dataset = "GAMI"}: "y2010" (default, matches
#'   the GFAD vintage) or "y2020"
#'
#' @return magpie object in cluster resolution
#' @author Abhijeet Mishra, Felicitas Beier, Florian Humpenoeder
#'
#' @examples
#' \dontrun{
#' calcOutput("AgeClassDistribution", aggregate = FALSE)
#' calcOutput("AgeClassDistribution", dataset = "GAMI", aggregate = FALSE)
#' }

calcAgeClassDistribution <- function(cells = "lpjcell", dataset = "GFAD", gamiYear = "y2010") {

  if (cells == "magpiecell") {
    stop("magpiecell is no longer supported")
  }

  # GFAD forest area per cell and age class (Mha): per-cell class fractions times cell area, summed over forest types
  gfadAreaByClass <- function() {
    poulterDataset <- readSource("GFAD", convert = "onlycorrect")

    mapping <- mstools::toolGetMappingCoord2Country()
    cellBelongings <- toolGetMapping("LPJ_CellBelongingsToCountries.csv",
                                     type = "cell", where = "mrcommons")
    # 111e3 m ~ length of one degree of latitude; (111e3 * 0.5)^2 = area of a 0.5-degree cell
    # at the equator (m2); cos(lat) corrects for the convergence of meridians towards the poles
    cellArea <- (111e3 * 0.5) * (111e3 * 0.5) * cos(cellBelongings$lat / 180 * pi)
    cellArea <- as.magpie(cellArea, spatial = 1) /  1e10 # convert to Mha
    getItems(cellArea, dim = 1, raw = TRUE) <- paste(mapping$coords, mapping$iso, sep = ".")
    getSets(cellArea) <- c("x", "y", "iso", "year", "data")

    gfadArea <- poulterDataset * cellArea
    gfadArea <- dimSums(gfadArea, dim = 3.1)
    getNames(gfadArea) <- gsub(pattern = "X", replacement = "class", x = getNames(gfadArea))
    return(gfadArea)
  }

  # moves the age shares back by `years`: stands younger than the gap are dropped, class15 stays
  backcastShares <- function(shape15, years) {
    if (years < 0 || years %% 5 != 0) {
      stop("calcAgeClassDistribution: backcast needs a multiple of 5 years")
    }
    if (years == 0) {
      return(shape15)
    }
    halves  <- shape15[, rep(1:14, each = 2), drop = FALSE] / 2                         # 5-yr halves under 140 yr
    shifted <- cbind(halves[, -seq_len(years / 5), drop = FALSE], matrix(0, nrow(halves), years / 5))
    backcast <- cbind(shifted[, seq(1, 27, 2), drop = FALSE] + shifted[, seq(2, 28, 2), drop = FALSE],
                      shape15[, 15])
    colnames(backcast) <- colnames(shape15)
    return(backcast)
  }

  # iterative proportional fitting of each country's class shares to its target (unlisted share keeps the current
  # shares); every cell keeps its total, a target class without area gets a seed
  fitToInventory <- function(ageAreas, target) {
    seed <- 1e-9
    tolerance <- 1e-6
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
        countryAreas <- countryAreas * total / pmax(rowSums(countryAreas), 1e-12)
        deviation <- max(abs(colSums(countryAreas) / sum(countryAreas) - goal))
        if (deviation < tolerance) {
          break
        }
      }
      if (deviation >= tolerance) {
        vcat(1, "calcAgeClassDistribution: inventory fit for ", country, " deviates by ", signif(deviation, 2))
      }
      areas[rows, ] <- countryAreas
    }
    ageAreas[, , ] <- areas
    return(ageAreas)
  }

  if (dataset == "GFAD") {

    out <- gfadAreaByClass()
    descr <- "Forest area in 15 age classes based on the Global Forest Age Dataset (GFAD) from Poulter et al. 2019"

  } else if (dataset == "GAMI") {

    # within-forest age shares from GAMI v2.1 (native 0.5-degree grid, 12 classes, sum to 1 where forest exists)
    gami <- readSource("GAMI", convert = "onlycorrect")

    # project GAMI onto the 67420 lpjcell grid and attach ISO codes (done here, not in the read function)
    coordMap <- mstools::toolGetMappingCoord2Country()
    gami <- gami[coordMap$coords, , ]
    getItems(gami, dim = 1, raw = TRUE) <- paste(coordMap$coords, coordMap$iso, sep = ".")
    getSets(gami) <- c("x", "y", "iso", "year", "ageClass")

    if (!gamiYear %in% getItems(gami, 2)) {
      stop("calcAgeClassDistribution: gamiYear must be one of ", paste(getItems(gami, 2), collapse = ", "))
    }
    shares <- collapseNames(gami[, gamiYear, ])

    # per-cell forest AREA from the GFAD product (same forest-area map -> isolates the age change)
    gfad  <- gfadAreaByClass()
    cellIt <- getItems(gfad, 1)
    gfadM  <- matrix(as.numeric(gfad[cellIt, , ]), nrow = length(cellIt), ncol = 15,
                     dimnames = list(cellIt, paste0("class", 1:15)))
    forestArea <- rowSums(gfadM)
    sharesM <- matrix(as.numeric(shares[cellIt, , ]), nrow = length(cellIt), ncol = 12,
                      dimnames = list(cellIt, NULL))

    # remap 12 GAMI 20-yr classes -> 15 GFAD 10-yr classes
    remap <- matrix(0, nrow = 12, ncol = 15)
    for (g in 1:7) {
      remap[g, 2 * g - 1] <- 0.5
      remap[g, 2 * g]     <- 0.5
    }
    remap[8:12, 15] <- 1                                   # all GAMI classes >=140 yr -> class15 (acx)
    shape15 <- sharesM %*% remap                           # rowSums = 1 (forest) or 0

    # fallback: keep the GFAD age shape where GAMI has no forest but GFAD does (area-conserving)
    gfadShape <- gfadM / pmax(forestArea, 1e-12)
    useGami   <- rowSums(sharesM) > 1e-6
    shape15[!useGami, ] <- gfadShape[!useGami, ]
    shape15 <- backcastShares(shape15, as.integer(sub("y", "", gamiYear)) - 1995)

    areaByClass <- shape15 * forestArea                    # per-cell total forest area == GFAD (conserved)

    out <- gfad                                            # reuse the GFAD magpie skeleton (cells x 1 x 15)
    out[cellIt, , ] <- areaByClass

    descr <- paste0("Forest area in 15 age classes: age distribution from GAMI v2.1 (Besnard et al. 2024, ",
                    gamiYear, ", moved back to 1995) on the GFAD-derived per-cell forest-area weight")

  } else {
    stop("calcAgeClassDistribution: 'dataset' must be 'GFAD' or 'GAMI'")
  }

  # forest of the land initialisation (MAgPIE's start year 1995) beyond the age map goes to the oldest class
  cellIt <- getItems(out, 1)
  land   <- calcOutput("LanduseInitialisation", nclasses = "seven", cellular = TRUE, cells = cells,
                       input_magpie = TRUE, years = "y1995", aggregate = FALSE)
  forest <- as.numeric(dimSums(land[cellIt, , c("primforest", "secdforest", "forestry")], dim = 3))
  excess <- pmax(forest - as.numeric(dimSums(out, dim = 3)), 0)
  out[cellIt, , "class15"] <- out[cellIt, , "class15"] + excess
  descr <- paste0(descr, "; forest of the 1995 land initialisation beyond the age map in class15")
  if (dataset == "GAMI") {
    out <- fitToInventory(out, calcOutput("ForestAgeInventory", aggregate = FALSE))
    descr <- paste0(descr, "; countries with an inventory age structure fitted to it")
  }

  return(list(x = out,
              weight = NULL,
              unit = "Mha",
              description = descr,
              isocountries = FALSE))
}
