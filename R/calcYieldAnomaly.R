#' @title calcYieldAnomaly
#' @description It calculates the anomalies from a [certain number of years] moving average for LPJmL data,
#' calculated as (x-xAvg)/xAvg
#' @param climatetype details of climate model and scenario
#' @param initialYear Initial year of the magpie object, e.g., 1995
#' @param endYear End year of the magpie object, e.g., 2100
#' @param yearsOver Window of years for the moving average. E.g., 30
#' @param kcr "all" or specific crop type to calculate vulnerability
#' @param version "version of LPJmL to use
#' @param timeStep years difference between time steps of the output
#' @return magpie object
#' @author Edna J. Molina Bacca
#' @examples
#' \dontrun{
#' calcOutput("calcYieldAnomaly", subtype = "MRI-ESM2-0:ssp370", initialYear = 1995,
#'                                  yearsOver = 20, kcr = "all")
#' }
#'
#' @importFrom magclass as.magpie
#' @importFrom madrat toolSplitSubtype
#' @importFrom data.table as.data.table  frollmean
#' @importFrom data.table :=

calcYieldAnomaly <- function(climatetype = "MRI-ESM2-0:ssp370", initialYear = 1995, endYear = 2100,
                             yearsOver = 30, kcr = "all", version = "lpjml5.10.0-m4",
                             timeStep = 5, gsadapt = TRUE) {

  year <- celliso <- data <- value <- rollingMean <- anomaly <- NULL

  # LPJmL raw data from the initialYear - yearsOver + 1

  subtype <- if(gsadapt) "cropsIR:pft_harvestc" else "cropsIR_constgsadapt:pft_harvestc"
  irrigLPJ <- calcOutput("LPJmLTransform", lpjmlversion = version,
                    climatetype = climatetype, subtype = subtype,
                    subdata = NULL, stage = "raw:cut",
                    monthly = FALSE, aggregate = FALSE)[,,"irrigated"]
  
  subtype <- if(gsadapt) "cropsRF:pft_harvestc" else "cropsRF_constgsadapt:pft_harvestc"
  rainfedLPJ <- calcOutput("LPJmLTransform", lpjmlversion = version,
                    climatetype = climatetype, subtype = subtype,
                    subdata = NULL, stage = "raw:cut",
                    monthly = FALSE, aggregate = FALSE)[,,"rainfed"]

  years <- seq(initialYear - yearsOver + 1, endYear, 1)              
  lpjmLData <- mbind(irrigLPJ[, years, ], rainfedLPJ[, years, ])


  # Calculation of target years
  targetYears <- seq(initialYear, endYear, timeStep)
   
  # rolling average and anonaly calculation
  out <- mbind(lapply(targetYears, function(y) {
  window      <- lpjmLData[, seq(y - yearsOver + 1, y), ]
  rollingMean <- setYears(dimSums(window, dim = 2) / yearsOver, y)
  round((lpjmLData[, y, ] - rollingMean) / rollingMean, 2)
  })) 
  

  out[!is.finite(out)] <- 0
  weight <-  calcOutput("AvlCropland", marginal_land = "magpie", cell_upper_bound = 0.9,
                        aggregate = FALSE)[, , "q33_marginal"]
  getNames(weight) <- NULL

  return(list(
    x = out,
    weight = weight,
    unit ="Fraction (relative difference)",
    description = paste0("Relative difference from a", yearsOver, " moving average"),
    isocountries = FALSE
  ))
}
