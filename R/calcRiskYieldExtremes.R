#' @title calcRiskYieldExtremes
#' @description It calculates the anomalies from a [certain number of years] moving average for LPJmL data,
#' calculated as (x-xAvg)/xAvg
#' @param subtype details of climate model and scenario
#' @param initialYear Initial year of the magpie object. Due to data availability first year available is 2010
#' @param endYear End year of the magpie object, e.g., 2100
#' @param yearsOver Window of years for the moving average. E.g., 30
#' @param kcr "all" or specific crop type to calculate vulnerability
#' @param version "version of LPJmL to use
#' @param timeStep years difference between time steps of the output
#' @param extremeType Type of extreme "p_e" (dry) , "pr" (wet), or "tasmax" (heat) extreams or multi
#'             (any of the three)
#' @param gsadapt TRUE/FALSE to use the LPJmL version with or without gsadapt
#' @param source selects th source of the hazard date, at the moment only "Biess2024" is the only source available
#' @return magpie object
#' @author Edna J. Molina Bacca
#' @examples
#' \dontrun{
#' calcOutput("calcRiskYieldExtremes", subtype = "MRI-ESM2-0:ssp370", initialYear = 1995,
#'                                  yearsOver = 20, kcr = "all")
#' }
#'
#' @importFrom magclass as.magpie
#' @importFrom madrat toolSplitSubtype
#' @import data.table
#' @importFrom stats wilcox.test

calcRiskYieldExtremes <- function(subtype = "MRI-ESM2-0:ssp370", initialYear = 2025, endYear = 2100,
                                  yearsOver = 30, kcr = "all", version = "lpjml5.10.0-m4",
                                  timeStep = 5, extremeType = "multi", gsadapt = TRUE, source = "Biess2024") {

 if (!(source %in% c("Biess2024"))) {
    stop("Source is not available")
  }

 celliso <- year <- value <- valueHazard <- data <- eHaz <- eNoHaz <- r1 <- r0 <- NULL

#Converts only the unique labels and then maps them back with match(),
# instead of running a regex over every row of a very long table.

  asYear <- function(x) {
    u <- unique(x)
    as.integer(sub("y", "", u))[match(x, u)]
  }


targetYears <- as.integer(seq(initialYear, endYear, by = timeStep))

 # ---- Hazard (binary) -------------------------------------------------------
  binaryHazard <- as.data.table(readSource("Biess2024", subtype = paste0(subtype, ":", extremeType),
                                           subset = seq((initialYear - yearsOver + 1), endYear, 1)))
  setnames(binaryHazard, c("celliso.region.region1", "Year", "Data1.data.data1"), c("celliso", "year", "data"))
  binaryHazard <- binaryHazard[, list(celliso, year = asYear(year), valueHazard = value)]

  # ---- Yield anomaly ---------------------------------------------------------
  yieldAnomaly <- as.data.table(calcOutput("YieldAnomaly", aggregate = FALSE, climatetype = subtype,
                                           initialYear = (initialYear - yearsOver + 1), endYear = endYear,
                                           yearsOver = yearsOver, kcr = kcr, version = version, timeStep = 1,
                                           gsadapt = gsadapt))
  setnames(yieldAnomaly, c("x.y.iso", "irrigation.crop"), c("celliso", "data"))
  yieldAnomaly[, year := asYear(year)]

  # Inner join 
  anomHazDT <- binaryHazard[yieldAnomaly, on = c("celliso", "year"), nomatch = NULL]
  rm(binaryHazard, yieldAnomaly)

#sorting
 setkey(anomHazDT, celliso, data, year)


# Rounded anomalies split by hazard / no hazard. 
anomHazDT[, `:=`(r1 = fifelse(valueHazard == 1, round(value, 2), NA_real_),
                   r0 = fifelse(valueHazard == 0, round(value, 2), NA_real_))]

 # ---- Expected anomaly with / without hazard in each window ------------------
 expectHaz <- rbindlist(lapply(targetYears, function(y) {
    anomHazDT[year <= y & year > (y - yearsOver + 1),
              list(eHaz = mean(r1, na.rm = TRUE),
                   eNoHaz = mean(r0, na.rm = TRUE)),
              by = list(celliso, data)][, year := y]
  }))
  expectHaz[eNoHaz < eHaz, eHaz := 0]

  # ---- Risk from the mean ----------------------------------------------------
  hazProbability <- as.data.table(calcOutput("ExtremesFrequency", subtype = paste0(subtype, ":", extremeType),
                                             initialYear = initialYear,
                                             yearsOver = yearsOver, percentage = "fraction", method = source,
                                             aggregate = FALSE))
  setnames(hazProbability, c("x.y.iso", "Year"), c("celliso", "year"))
  hazProbability <- hazProbability[, year := asYear(year)][year %in% targetYears, list(celliso, year, value)]

  riskDT <- merge(hazProbability, expectHaz[, list(celliso, year, data, eHaz)], by = c("celliso", "year"))
  riskDT[, value := value * eHaz]
  riskDT[!is.finite(value) | value > 0, value := 0]
  riskDT <- riskDT[, list(celliso, year, data, value)]
  rm(hazProbability, expectHaz)

  # ---- Significance test -----------------------------------------------------
  # Make the risk zero for those year-crop combinations where pValue is larger than 0.05
  # (meaning that the Haz - noHaz data are not statistically different).

pValue <- anomHazDT[year %in% targetYears,
                      list(pValue = wilcox.test(value[valueHazard == 1],
                                                value[valueHazard == 0])$p.value),
                      by = list(data, year)]
  rm(anomHazDT)

  nonSig <- pValue[pValue > 0.05 | is.na(pValue)]

  # Update-join on the data.table: replaces the loop that modified the magpie object
  # one year-crop at a time (each assignment copied the whole array).
  riskDT[nonSig, on = c("data", "year"), value := 0]


 # ---- To magpie -------------------------------------------------------------
  out <- as.magpie(riskDT, spatial = "celliso", temporal = "year")
  getNames(out) <- gsub("_", "\\.", getNames(out))
  getCells(out) <- gsub("_", "\\.", getCells(out))
  out[!is.finite(out)] <- 0

  # Mapping LPJmL to MAgPIE crops
  lpj2mag <- toolGetMapping("MAgPIE_LPJmL.csv", type = "sectoral", where = "mappingfolder")
  out <- toolAggregate(out, lpj2mag, from = "LPJmL5",
                       to = "MAgPIE", dim = 3.2, partrel = TRUE)


  weight <- calcOutput("AvlCropland", marginal_land = "magpie", cell_upper_bound = 0.9,
                       aggregate = FALSE)[, , "q33_marginal"]



  return(list(
    x = out,
    weight = weight,
    unit = paste0("Fraction of yield at risk"),
    description = "Fraction of yield at risk due to extreme events based on a probabilistic risk analysis",
    isocountries = FALSE
  ))
}
