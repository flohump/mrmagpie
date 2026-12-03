#' @title calcReconversionTargetsBTC2
#' @description Cumulative reconversion targets of the Bending the Curve 2.0 (BTC2) protocol for
#' agricultural land (pool C, "ag") and managed forest (pool D, "forest"), by milestone:
#' m1 = 2030 target, m2 = cumulative 2050 target.
#'
#' The regional targets are distributed to the cells of each AgMIP region in descending order of the
#' restoration priority (RRp) until the target is met. A cell provides at most its pool area, and at
#' most its 2020 cropland and pasture (pool C) or its 2020 secondary forest outside WDPA and the BTC2
#' conservation layer (pool D). The part of the pool D target that does not fit goes to pool D forest in
#' the BTC2 conservation layer ("forest_consv"). A message lists regions where this land is smaller than
#' the target.
#'
#' Pool D is managed forest in the protocol: naturally regenerating forest with signs of management
#' and planted forest. Here it is matched to secondary forest only, not to the planted forest of the
#' land type forestry.
#'
#' Rehabilitation targets of degraded agricultural land (pool B, "rehab") are filled the same way, in
#' descending order of the degraded share of the cell, on at most its 2020 cropland and pasture.
#'
#' @param pools pools to return: "ag" (pool C), "forest" (pool D, with "forest_consv"), "rehab" (pool B)
#' @return List with a magpie object (Mha) at 0.5 degree land cells (lpjcell)
#' @author Florian Humpenoeder
#' @seealso \code{\link{readBendingTheCurve2}}
#' @examples
#' \dontrun{
#' calcOutput("ReconversionTargetsBTC2", aggregate = FALSE)
#' }
#'
calcReconversionTargetsBTC2 <- function(pools = c("ag", "forest")) {
  pools <- unique(pools)
  unknown <- setdiff(pools, c("ag", "forest", "rehab"))
  if (length(unknown) > 0) {
    stop("Unknown pools: ", paste(unknown, collapse = ", "), "; use ag, forest, rehab")
  }

  # pool areas, priority and targets of the protocol; 2020 land, WDPA and BTC2 conservation layer on the same cells
  area <- collapseDim(readSource("BendingTheCurve2", subtype = "pools", convert = "onlycorrect"), dim = 2)
  rrp <- collapseDim(readSource("BendingTheCurve2", subtype = "rrp", convert = "onlycorrect"), dim = 2)
  targets <- readSource("BendingTheCurve2", subtype = "targets", convert = "onlycorrect")
  land <- collapseDim(calcOutput("LanduseInitialisation", aggregate = FALSE, cellular = TRUE, nclasses = "seven",
                                 input_magpie = TRUE, cells = "lpjcell", years = "y2020"), dim = 2)
  land <- land[getItems(area, dim = 1), , ]
  wdpa <- calcOutput("ProtectedAreaBaseline", aggregate = FALSE, nclasses = "seven",
                     cells = "lpjcell", magpie_input = TRUE)[getItems(area, dim = 1), "y2020", "WDPA.secdforest"]
  btc2 <- calcOutput("ConservationBTC2", aggregate = FALSE)[getItems(area, dim = 1), , "BTC2.secdforest"]
  # 2020 secondary forest outside WDPA (secdNoWdpa) and also outside the BTC2 conservation layer (secdFree)
  secdNoWdpa <- pmax(0, as.vector(land[, , "secdforest"]) - as.vector(wdpa))
  secdFree <- pmax(0, secdNoWdpa - as.vector(btc2))

  agLand <- as.vector(dimSums(land[, , c("crop", "past")], dim = 3))
  # what a cell can provide per pool: its pool area, capped by the 2020 land the pool is matched to
  capacity <- list(ag = pmin(as.vector(area[, , "poolC"]), agLand),
                   forest = pmin(as.vector(area[, , "poolD"]), secdFree),
                   rehab = pmin(as.vector(area[, , "poolB"]), agLand))
  # pool D area beyond the free secondary forest, on secondary forest in the BTC2 layer
  capacity$forest_consv <- pmin(as.vector(area[, , "poolD"]), secdNoWdpa) - capacity$forest
  # "forest" is returned with "forest_consv" right after it; both fill the pool D target
  if ("forest" %in% pools) {
    pools <- append(pools, "forest_consv", after = match("forest", pools))
  }
  poolOf <- c(ag = "poolC", forest = "poolD", forest_consv = "poolD", rehab = "poolB")[pools]

  # AgMIP region of each cell
  mapping <- toolGetMapping("regionmappingAgMIP.csv", type = "regional", where = "mappingfolder")
  region <- mapping$RegionCode[match(getItems(area, dim = "iso", full = TRUE), mapping$CountryCode)]
  if (anyNA(region) || !setequal(unique(region), getItems(targets, dim = 1))) {
    stop("AgMIP regions of the cells do not match the regions of the targets")
  }
  # restoration priority for reconversion, degraded share of the cell for rehabilitation
  degraded <- as.vector(area[, , "poolB"]) / pmax(as.vector(dimSums(land, dim = 3)), 1e-10)
  priority <- list(ag = as.vector(rrp), forest = as.vector(rrp), forest_consv = as.vector(rrp), rehab = degraded)

  # fill cells by descending priority; the same ranking for both milestones keeps m1 within m2
  fill <- function(area, prio, target) {
    ord <- order(prio, decreasing = TRUE)
    before <- c(0, utils::head(cumsum(area[ord]), -1))
    out <- numeric(length(area))
    out[ord] <- pmin(area[ord], pmax(0, target - before))
    return(out)
  }

  x <- new.magpie(getItems(area, dim = 1), NULL, paste(rep(pools, each = 2), c("m1", "m2"), sep = "."), fill = 0,
                  sets = c("x.y.iso", "t", "pool.milestone"))
  short <- NULL
  for (r in getItems(targets, dim = 1)) {
    inRegion <- which(region == r)
    for (p in names(poolOf)) {
      # pools sharing a target (forest, forest_consv) fill the remainder in turn; own column is still 0
      same <- names(poolOf)[poolOf == poolOf[p]]
      for (m in c("m1", "m2")) {
        target <- as.vector(targets[r, c(m1 = "y2030", m2 = "y2050")[m], poolOf[p]])
        target <- target - sum(x[inRegion, , paste(same, m, sep = ".")])
        x[inRegion, , paste(p, m, sep = ".")] <- fill(capacity[[p]][inRegion], priority[[p]][inRegion], target)
      }
      gap <- as.vector(targets[r, "y2050", poolOf[p]]) - sum(x[inRegion, , paste0(same, ".m2")])
      if (gap > 1e-6 && p == utils::tail(same, 1)) {
        short <- c(short, paste0(r, " ", p, " ", round(gap, 2), " Mha"))
      }
    }
  }
  if (!is.null(short)) {
    message("Land smaller than the BTC2 reconversion target in: ", paste(short, collapse = ", "))
  }
  return(list(x = x, weight = NULL, unit = "Mha",
              description = paste("Cumulative BTC2 targets of pools C (ag), D (forest, forest_consv in the",
                                  "conservation layer) and B (rehab) since 2025"),
              isocountries = FALSE))
}
