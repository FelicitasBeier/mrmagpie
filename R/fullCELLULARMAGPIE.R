#' @title fullCELLULARMAGPIE
#' @description Function that produces the complete cellular data set required
#'              for running the MAgPIE model.
#'
#' @param rev data revision which should be used as input (numeric_version).
#' @param ctype aggregation clustering type, which is a combination of a single letter,
#'              indicating the cluster methodology, and a number, indicating the number
#'              of resulting clusters. Available methodologies are
#'              - hierarchical clustering (h),
#'              - normalized k-means clustering (n) and
#'              - combined hierarchical/normalized k-means clustering (c).
#'              In the latter hierarchical clustering is used to determine the cluster
#'              distribution among regions whereas normalized k-means is used for the
#'              clustering within a region.
#' @param dev development suffix to distinguish development versions for the same data revision.
#'            This can be useful to distinguish parallel lines of development.
#' @param climatetype Global Circulation Model to be used
#' @param lpjml Defines LPJmL version for crop/grass and natveg specific inputs
#' @param isimip Defines isimip crop model input which replace maiz, tece, rice_pro and soybean
#' @param emu_id Pasture Soil carbon emulator ID
#' @param clusterweight Should specific regions be resolved with more or less detail?
#'                      Values > 1 mean higher share, < 1 lower share
#'                      e.g. cfg$clusterweight <- c(LAM=2) means that
#'                      a higher level of detail for region LAM if set to NULL
#'                      all weights will be assumed to be 1. Examples:
#'                      c(LAM=1.5,SSA=1.5,OAS=1.5) or c(LAM=2,SSA=2,OAS=2)
#' \code{\link[madrat]{setConfig}} (e.g. for setting the mainfolder if not already set properly).
#'
#' @author Kristine Karstens, Jan Philipp Dietrich
#' @seealso
#' \code{\link[madrat]{readSource}},\code{\link[madrat]{getCalculations}},\code{\link[madrat]{calcOutput}},
#' \code{\link[madrat]{setConfig}}
#' @examples
#' \dontrun{
#' retrieveData("CELLULARMAGPIE", rev = numeric_version("12"),
#'              mainfolder = "pathtowhereallfilesarestored")
#' }
#' @importFrom madrat setConfig getConfig
#' @importFrom magpiesets findset
#' @importFrom digest digest
#' @importFrom stringr str_split
#' @importFrom luplot plotregionscluster
#' @importFrom ggplot2 ggsave
#' @importFrom withr local_options

fullCELLULARMAGPIE <- function(rev = numeric_version("0.1"), dev = "",
                               ctype = "c200",
                               climatetype = "MRI-ESM2-0:ssp370",
                               lpjml = "lpjml5.10.0-m5",
                               isimip = NULL,
                               clusterweight = NULL,
                               emu_id = NULL) { # nolint

  "!# @pucArguments ctype clusterweight"

  withr::local_options(magclass_sizeLimit = 1e+12)

  ### Version settings ###
  if (rev < numeric_version("4.94")) {
    stop("mrmagpie(>= 1.35.2) does not support revision below 4.94 anymore. ",
         "Please use an older snapshot/version of the library, if you need older revisions.")
  }

  message(paste0("Start preprocessing for \n climatescenario: ", climatetype,
                 "\n LPJmL-Versions: ", paste(names(lpjml), lpjml, sep = "->", collapse = ", "),
                 "\n clusterweight: ", paste(names(clusterweight), clusterweight, sep = ":", collapse = ", "),
                 "\n isimip yield subtype: ", paste(names(isimip), isimip, sep = ":", collapse = ", ")))

  # Create version tag (will be returned at the very end of this function)
  versionTag <- paste(ctype,
                      gsub(":", "-", climatetype),
                      paste0("lpjml-", digest::digest(lpjml, algo = getConfig("hash"))),
                      sep = "_")
  versionTag <- ifelse(is.null(isimip), versionTag,
                       paste0(versionTag, "_isimip-",
                              digest::digest(isimip, algo = getConfig("hash"))))
  versionTag <- ifelse(is.null(clusterweight), versionTag,
                       paste0(versionTag, "_clusterweight-",
                              digest::digest(clusterweight, algo = getConfig("hash"))))
  versionTag <- ifelse(is.null(emu_id), versionTag,
                       paste0(versionTag, "_gsoilc-", emu_id))


  magYearsPastLong <- c("y1995", "y2000", "y2005", "y2010", "y2015")
  magYears         <- findset("time")
  shortYears       <- findset("t_all")
  pastTil2015      <- c(findset("past"), "y2015")
  lpjYears         <- seq(1995, 2100, by = 5)
  iniyear          <- 1995
  roundArea        <- 5
  stats            <- c("summary", "sum")

  if (grepl("mrwater", dev)) {
    # default settings for mrwater
    # (scenario settings of the water inputs: mrwater::toolWaterScenarios25)
    irrigationsystem  <- "initialization"
    multicropping     <- "TRUE:actual:irrig_crop"
  } else {
    multicropping <- FALSE
  }

  # Clustering based on 67420 cells
  # Different aggregation weights for different irrigation implementations
  if (grepl("mrwater", dev)) {
    clusterdata <- "yield_increment"
  } else {
    clusterdata <- "yield_airrig"
  }
  map      <- calcOutput("Cluster", ctype = ctype, weight = clusterweight, lpjml = lpjml,
                         clusterdata = clusterdata, aggregate = FALSE)
  weightID <- ifelse(is.null(clusterweight), "", paste0("_", names(clusterweight), clusterweight, collapse = ""))
  clustermapname <- sub("\\.[^.]*$", ".rds",
                        paste0("clustermap_rev", rev, dev, "_", ctype, "_67420",
                               weightID, "_", getConfig("regionmapping")))
  addMapping(clustermapname, map)

  # plot map with regions and clusters
  clustermap <- readRDS(clustermapname) # nolint
  p <- plotregionscluster(clustermap, cells = "lpjcell") # nolint
  suppressWarnings(ggsave(sub(".rds", ".pdf", sub("clustermap", "spamplot", clustermapname)),
                          p, height = 6, width = 10, scale = 1))

  # distinguish between region and superregion if mapping provides this distinction
  mapReg      <- toolGetMapping(getConfig("regionmapping"), type = "regional", where = "mappingfolder")
  superregion <- ifelse("superregion" %in% colnames(mapReg), "superregion", "region")

  # 09 drivers
  calcOutput("GridPop", source = "Gao", subtype = "all", harmonize_until = 2015, urban = FALSE,
             cellular = TRUE,  aggregate = "cluster",
             years = magYears, round = 6, file = "f09_pop_grid.cs3")

  calcOutput("GridPop", source = "Gao", subtype = "all", harmonize_until = 2015, urban = TRUE,
             cellular = TRUE,  aggregate = "cluster",
             years = magYears, round = 6, file = "f09_urbanpop_grid.cs3")

  # 10 land
  ## seven land classes
  calcOutput("LanduseInitialisation", nclasses = "seven",
             aggregate = FALSE, cellular = TRUE,
             input_magpie = TRUE, selectyears = magYearsPastLong,
             round = NULL, outputStatistics = stats, file = "avl_land_t_0.5.mz")
  calcOutput("LanduseInitialisation", nclasses = "seven",
             aggregate = "cluster", cellular = TRUE,
             input_magpie = TRUE, selectyears = magYearsPastLong,
             round = roundArea, outputStatistics = stats, file = paste0("avl_land_t_", ctype, ".mz"))
  calcOutput("LanduseInitialisation", nclasses = "seven",
             aggregate = FALSE, cellular = FALSE,
             input_magpie = TRUE, selectyears = magYearsPastLong,
             round = roundArea, outputStatistics = stats, file = "avl_land_t_iso.cs3")

  ## nine land classes
  calcOutput("LanduseInitialisation", nclasses = "nine",
             aggregate = FALSE, cellular = TRUE,
             input_magpie = TRUE, selectyears = magYearsPastLong,
             round = NULL, outputStatistics = stats, file = "avl_land_full_t_0.5.mz")
  calcOutput("LanduseInitialisation", nclasses = "nine",
             aggregate = "cluster", cellular = TRUE,
             input_magpie = TRUE, selectyears = magYearsPastLong,
             round = roundArea, outputStatistics = stats, file = paste0("avl_land_full_t_", ctype, ".mz"))
  calcOutput("LanduseInitialisation", nclasses = "nine",
             aggregate = FALSE, cellular = FALSE,
             input_magpie = TRUE, selectyears = magYearsPastLong,
             round = roundArea, outputStatistics = stats, file = "avl_land_full_t_iso.cs3")

  calcOutput("AvlLandSi",  aggregate = FALSE,
             round = NULL, outputStatistics = stats, file = "avl_land_si_0.5.mz")
  calcOutput("AvlLandSi", aggregate = "cluster",
             round = roundArea, file = paste0("avl_land_si_", ctype, ".mz"))

  # 13 TC
  calcOutput("PastrTauHist", round = 2,
             file = "f13_pastr_tau_hist.csv",
             aggregate = superregion)

  # 14 yields

  if (dev == "+calibYield") {

    calcOutput("YieldsMAgPIE", aggregate = "cluster",
               multicropping = multicropping,
               datasource = list(lpjml = lpjml, isimip = isimip),
               climatetype = climatetype, round = 2, years = lpjYears,
               calibration = list(refYear = "y1995",
                                  refYields = FALSE,
                                  areaSource = "FAO",
                                  average = 5,
                                  aggregation = "country"),
               outputStatistics = stats, file = paste0("lpj_yields_", ctype, ".mz"))

    # no growing period adaptation
    calcOutput("YieldsMAgPIE", aggregate = "cluster",
               multicropping = multicropping,
               datasource = list(lpjml = paste0(lpjml, "+scen_constgsadapt_crops"), isimip = isimip),
               climatetype = climatetype, round = 2, years = lpjYears,
               calibration = list(refYear = "y1995",
                                  refYields = FALSE,
                                  areaSource = "FAO",
                                  average = 5,
                                  aggregation = "country"),
               outputStatistics = stats, file = paste0("lpj_yields_constgsadapt_", ctype, ".mz"))

  } else if (grepl("india", dev)) {

    calcOutput("YieldsMAgPIE",
               multicropping = multicropping,
               datasource = list(lpjml = lpjml, isimip = isimip), aggregate = FALSE,
               climatetype = climatetype, round = NULL, years = lpjYears,
               outputStatistics = stats, file = "lpj_yields_0.5.mz",
               weighting = "crop+irrigSpecific", indiaYields = TRUE, scaleFactor = 0.5)


    calcOutput("YieldsMAgPIE", aggregate = "cluster",
               multicropping = multicropping,
               datasource = list(lpjml = lpjml, isimip = isimip),
               climatetype = climatetype, round = 2, years = lpjYears,
               outputStatistics = stats, file = paste0("lpj_yields_", ctype, ".mz"),
               weighting = "crop+irrigSpecific", indiaYields = TRUE, scaleFactor = 0.5)

    # no growing period adaptation
    calcOutput("YieldsMAgPIE",
               multicropping = multicropping,
               datasource = list(lpjml = paste0(lpjml, "+scen_constgsadapt_crops"), isimip = isimip),
               aggregate = FALSE,
               climatetype = climatetype, round = NULL, years = lpjYears,
               outputStatistics = stats, file = "lpj_yields_constgsadapt_0.5.mz",
               weighting = "crop+irrigSpecific", indiaYields = TRUE, scaleFactor = 0.5)


    calcOutput("YieldsMAgPIE", aggregate = "cluster",
               multicropping = multicropping,
               datasource = list(lpjml = paste0(lpjml, "+scen_constgsadapt_crops"), isimip = isimip),
               climatetype = climatetype, round = 2, years = lpjYears,
               outputStatistics = stats, file = paste0("lpj_yields_constgsadapt_", ctype, ".mz"),
               weighting = "crop+irrigSpecific", indiaYields = TRUE, scaleFactor = 0.5)

  } else {

    calcOutput("YieldsMAgPIE", aggregate = FALSE,
               multicropping = multicropping,
               datasource = list(lpjml = lpjml, isimip = isimip),
               climatetype = climatetype, round = NULL, years = lpjYears,
               outputStatistics = stats, file = "lpj_yields_0.5.mz",
               weighting = ifelse(grepl("YieldWeights_", dev),
                                  gsub("YieldWeights_", "", dev),
                                  "avlCropland+potIrrig+avlPasture"))

    calcOutput("YieldsMAgPIE", aggregate = "cluster",
               multicropping = multicropping,
               datasource = list(lpjml = lpjml, isimip = isimip),
               climatetype = climatetype, round = 2, years = lpjYears,
               outputStatistics = stats, file = paste0("lpj_yields_", ctype, ".mz"),
               weighting = ifelse(grepl("YieldWeights_", dev),
                                  gsub("YieldWeights_", "", dev),
                                  "avlCropland+potIrrig+avlPasture"))

    # no growing period adaptation
    calcOutput("YieldsMAgPIE", aggregate = FALSE,
               multicropping = multicropping,
               datasource = list(lpjml = paste0(lpjml, "+scen_constgsadapt_crops"), isimip = isimip),
               climatetype = climatetype, round = NULL, years = lpjYears,
               outputStatistics = stats, file = "lpj_yields_constgsadapt_0.5.mz",
               weighting = ifelse(grepl("YieldWeights_", dev),
                                  gsub("YieldWeights_", "", dev),
                                  "avlCropland+potIrrig+avlPasture"))

    calcOutput("YieldsMAgPIE", aggregate = "cluster",
               multicropping = multicropping,
               datasource = list(lpjml = paste0(lpjml, "+scen_constgsadapt_crops"), isimip = isimip),
               climatetype = climatetype, round = 2, years = lpjYears,
               outputStatistics = stats, file = paste0("lpj_yields_constgsadapt_", ctype, ".mz"),
               weighting = ifelse(grepl("YieldWeights_", dev),
                                  gsub("YieldWeights_", "", dev),
                                  "avlCropland+potIrrig+avlPasture"))

  }

  calcOutput("DegradationYieldReduction", aggregate = "cluster", round = 6,
             file = paste0("f14_degradation_yld_reduc_", ctype, ".mz"))

  # Yield reduction risk due to extremes
  calcOutput("RiskYieldExtremes", subtype = climatetype, initialYear = 2025,
             endYear = lpjYears[length(lpjYears)],
             yearsOver = 30, kcr = "all", version = lpjml ,
             timeStep = 5, extremeType = "multi", gsadapt = TRUE, source = "Biess2024", aggregate = "cluster", round = 6,
             outputStatistics = stats, file = paste0("f14_ext_yld_risk.cs3"))           
  
   # Yield reduction risk due to extremes constgsadapt
  calcOutput("RiskYieldExtremes", subtype = climatetype, initialYear = 2025,
             endYear = lpjYears[length(lpjYears)],
             yearsOver = 30, kcr = "all", version = lpjml,
             timeStep = 5, extremeType = "multi", gsadapt = FALSE, source = "Biess2024", aggregate = "cluster", round = 6,
             outputStatistics = stats, file = paste0("f14_ext_yld_risk_constgsadap.cs3"))  

  # 22 land conservation
  calcOutput("ProtectedAreaBaseline", nclasses = "seven",
             magpie_input = TRUE,
             aggregate = FALSE, round = NULL, outputStatistics = stats, file = "wdpa_baseline_0.5.mz")
  calcOutput("ProtectedAreaBaseline", nclasses = "seven",
             magpie_input = TRUE,
             aggregate = "cluster", round = roundArea,
             outputStatistics = stats, file = paste0("wdpa_baseline_", ctype, ".mz"))

  calcOutput("ConservationPriorities", nclasses = "seven",
             aggregate = FALSE, round = NULL, outputStatistics = stats, file = "consv_prio_areas_0.5.mz")
  calcOutput("ConservationPriorities", nclasses = "seven",
             aggregate = "cluster", round = roundArea,
             outputStatistics = stats, file = paste0("consv_prio_areas_", ctype, ".mz"))

  # BTC2 conservation option in its own file, so that MAgPIE versions without it still read the file above
  calcOutput("ConservationBTC2",
             aggregate = FALSE, round = NULL, outputStatistics = stats, file = "consv_prio_btc2_0.5.mz")
  calcOutput("ConservationBTC2",
             aggregate = "cluster", round = roundArea,
             outputStatistics = stats, file = paste0("consv_prio_btc2_", ctype, ".mz"))

  # BTC2 reconversion targets of agricultural land and managed forest
  calcOutput("ReconversionTargetsBTC2",
             aggregate = FALSE, round = NULL, outputStatistics = stats, file = "f22_reconv_target_0.5.mz")
  calcOutput("ReconversionTargetsBTC2",
             aggregate = "cluster", round = roundArea,
             outputStatistics = stats, file = paste0("f22_reconv_target_", ctype, ".mz"))

  # BTC2 rehabilitation targets of degraded agricultural land, not read by GAMS, for reporting
  calcOutput("ReconversionTargetsBTC2", pools = "rehab",
             aggregate = FALSE, round = NULL, outputStatistics = stats, file = "rehab_target_0.5.mz")

  # intact and non-intact forest (Grassi et al. 2023), not read by GAMS, for reporting
  calcOutput("ForestGrassi2023", aggregate = FALSE, round = NULL,
             outputStatistics = stats, file = "forest_grassi2023_0.5.mz")
  calcOutput("ForestGrassi2023", aggregate = "cluster", round = roundArea,
             outputStatistics = stats, file = paste0("forest_grassi2023_", ctype, ".mz"))

  calcOutput("ProtectArea", bhifl = TRUE,
             aggregate = "cluster", round = roundArea,
             outputStatistics = stats, file = paste0("protect_area_", ctype, ".mz"))


  # 30 crop
  # croparea for initialisation (LandInG physical croparea, excluding fallow)
  calcOutput("Croparea", sectoral = "kcr", physical = TRUE,
             cellular = TRUE, irrigation = FALSE, round = roundArea,
             years = pastTil2015,
             aggregate = "cluster", outputStatistics = stats,
             file = paste0("f30_croparea_initialisation_", ctype, ".mz"))
  calcOutput("Croparea", sectoral = "kcr", physical = TRUE,
             cellular = TRUE, irrigation = TRUE, round = roundArea,
             years = pastTil2015,
             aggregate = "cluster", outputStatistics = stats,
             file = paste0("f30_croparea_w_initialisation_", ctype, ".mz"))

  ### As part of mrwater/multiple cropping integration: Change to this function.
  # calcOutput("MulticroppingIntensity", selectyears = magYears, round = 4,
  #           scenario = "crop", sectoral = "kcr",
  #           outputStatistics = stats, file = "fm_multicropping.cs3",
  #           aggregate = "cluster")
  calcOutput("Multicropping", years = magYears, round = 4,
             outputStatistics = stats, file = "fm_multicropping.cs3",
             aggregate = "cluster")

  ## For cellular comparison
  calcOutput("MAPSPAM", subtype = "physical",  aggregate = FALSE, round = NULL,
             outputStatistics = stats, file = "MAPSPAM_croparea_0.5.mz")
  calcOutput("Croparea", sectoral = "kcr", physical = TRUE, cellular = TRUE,
             irrigation = TRUE, round = NULL,
             aggregate = FALSE, outputStatistics = stats, file = "LUH3_croparea_0.5.mz")
  calcOutput("CropareaLandInG", sectoral = "kcr", physical = TRUE,
             cellular = TRUE, irrigation = TRUE, selectyears = "all",
             climatetype = climatetype,
             aggregate = FALSE, outputStatistics = stats,
             file = paste0("croparea_LandInG_", "0.5", ".mz"))

  calcOutput("AvlCropland", marginal_land = "magpie", cell_upper_bound = 0.9,
             aggregate = FALSE,
             round = NULL, outputStatistics = stats, file = "avl_cropland_0.5.mz")
  calcOutput("AvlCropland", marginal_land = "magpie", cell_upper_bound = 0.9,
             aggregate = "cluster",
             round = roundArea, outputStatistics = stats, file = paste0("avl_cropland_", ctype, ".mz"))
  calcOutput("AvlCropland", marginal_land = "magpie", cell_upper_bound = 0.9,
             aggregate = FALSE, country_level = TRUE,
             round = roundArea, outputStatistics = stats, file = "avl_cropland_iso.cs3")

  calcOutput("CroplandTreecover",
             aggregate = FALSE,
             round = NULL, outputStatistics = stats, file = "CroplandTreecover_0.5.mz")
  calcOutput("CroplandTreecover",
             aggregate = "cluster",
             round = roundArea, outputStatistics = stats, file = paste0("CroplandTreecover_", ctype, ".mz"))
  calcOutput("CroplandTreecover",
             aggregate = FALSE, countryLevel = TRUE,
             round = roundArea, outputStatistics = stats, file = "CroplandTreecover_iso.cs2")

  calcOutput("SNVTargetCropland",
             aggregate = FALSE,
             round = NULL, outputStatistics = stats, file = "SNVTargetCropland_0.5.mz")
  calcOutput("SNVTargetCropland",
             aggregate = "cluster",
             round = roundArea, outputStatistics = stats, file = paste0("SNVTargetCropland_", ctype, ".mz"))

  # 32 forestry
  calcOutput("AfforestationMask", subtype = "noboreal", aggregate = "cluster", round = roundArea,
             outputStatistics = stats, file = paste0("aff_noboreal_", ctype, ".mz"))
  calcOutput("AfforestationMask", subtype = "onlytropical", aggregate = "cluster", round = roundArea,
             outputStatistics = stats, file = paste0("aff_onlytropical_", ctype, ".mz"))
  calcOutput("AfforestationMask", subtype = "unrestricted", aggregate = "cluster", round = roundArea,
             outputStatistics = stats, file = paste0("aff_unrestricted_", ctype, ".mz"))

  calcOutput("NpiNdcAdAolcPol", aggregate = "cluster",
             round = roundArea, outputStatistics = stats, file = paste0("npi_ndc_ad_aolc_pol_", ctype, ".mz"))
  calcOutput("NpiNdcAffPol",    aggregate = "cluster",
             round = roundArea, outputStatistics = stats, file = paste0("npi_ndc_aff_pol_", ctype, ".mz"))

  calcOutput("BphEffect", aggregate = "cluster",
             outputStatistics = stats, file = paste0("f32_bph_effect_noTCRE_", ctype, ".mz"))
  calcOutput("BphTCRE",   aggregate = "cluster",
             outputStatistics = stats, file = paste0("f32_localTCRE_", ctype, ".mz"))
  calcOutput("BphMask",   aggregate = "cluster",
             outputStatistics = stats, file = paste0("f32_bph_mask_", ctype, ".mz"))

  # 34 urban land
  if (dev == "+GaoUrbanLand") {

    calcOutput("UrbanLandFuture", subtype = "Gao",
               aggregate = FALSE,
               round = NULL, years = shortYears,
               outputStatistics = stats, file = "f34_urbanland_0.5.mz")
    calcOutput("UrbanLandFuture", subtype = "Gao",
               aggregate = "cluster",
               round = roundArea, years = shortYears,
               outputStatistics = stats, file = paste0("f34_urbanland_", ctype, ".mz"))
  } else {

    calcOutput("UrbanLandFuture", subtype = "LUH3",
               aggregate = FALSE,
               round = NULL, years = shortYears,
               outputStatistics = stats, file = "f34_urbanland_0.5.mz")
    calcOutput("UrbanLandFuture", subtype = "LUH3",
               aggregate = "cluster",
               round = roundArea, years = shortYears,
               outputStatistics = stats, file = paste0("f34_urbanland_", ctype, ".mz"))
  }

  # 28 ageclass: forest age-class distribution from two datasets (GFAD and GAMI). Both are emitted here;
  # which one MAgPIE reads is selected at model runtime via c28_ageclass_source in module 28.
  calcOutput("AgeClassDistribution", dataset = "GFAD", round = 6,
             aggregate = "cluster",
             outputStatistics = stats, file = paste0("forestageclasses_", ctype, ".mz"))
  calcOutput("AgeClassDistribution", dataset = "GAMI", round = 6,
             aggregate = "cluster",
             outputStatistics = stats, file = paste0("forestageclasses_gami_", ctype, ".mz"))

  # potential forest area for module 35 (selected by c35_pot_forest_correction): grassland-ecoregion-corrected
  # (default; RESOLVE 2017 biomes 7-10, where LPJmL overestimates forest cover) and the
  # uncorrected variant. Emitted at BOTH 0.5 deg and cluster resolution so the two stay consistent.
  calcOutput("PotentialForestArea",
             refData = "lpj", lpjml = lpjml, climatetype = climatetype,
             years = lpjYears, grassyCorrection = TRUE,
             aggregate = FALSE, round = NULL, outputStatistics = stats, file = "pot_forest_area_0.5.mz")

  calcOutput("PotentialForestArea",
             refData = "lpj", lpjml = lpjml, climatetype = climatetype,
             years = lpjYears, grassyCorrection = TRUE,
             aggregate = "cluster", round = roundArea,
             outputStatistics = stats, file = paste0("pot_forest_area_", ctype, ".mz"))

  calcOutput("PotentialForestArea",
             refData = "lpj", lpjml = lpjml, climatetype = climatetype,
             years = lpjYears, grassyCorrection = FALSE,
             aggregate = FALSE, round = NULL, outputStatistics = stats, file = "pot_forest_area_uncorrected_0.5.mz")

  calcOutput("PotentialForestArea",
             refData = "lpj", lpjml = lpjml, climatetype = climatetype,
             years = lpjYears, grassyCorrection = FALSE,
             aggregate = "cluster", round = roundArea,
             outputStatistics = stats, file = paste0("pot_forest_area_uncorrected_", ctype, ".mz"))

  # 37 labour prod
  calcOutput("LabourProdImpactEmu", aggregate = "cluster", subtype = "impact",
             round = 6, outputStatistics = stats, file = paste0("f37_labourprodimpact_", ctype, ".mz"))
  calcOutput("LabourProdImpactEmu", aggregate = "cluster", subtype = "relief",
             round = 6, outputStatistics = stats, file = paste0("f37_labourprodrelief_", ctype, ".mz"))

  # 40
  calcOutput("TransportTime", aggregate = "cluster",
             round = 6, outputStatistics = stats, file = paste0("transport_distance_", ctype, ".mz"))
  calcOutput("TransportTime", aggregate = FALSE,
             round = 6, outputStatistics = stats, file = "transport_distance.mz")
  calcOutput("TransportCosts", aggregate = "GLO", round = 4, outputStatistics = stats, file = "f40_transport_costs.csv")

  # 41 area equipped for irrigation
  if (grepl("mrwater", dev)) {
    # area committed for irrigation according to data set used in mrwater
    # (irrigated croparea of the croparea initialisation, f30_croparea_w_initialisation)
    calcOutput("IrrigAreaCommitted",
               selectyears = magYearsPastLong, iniyear = iniyear,
               round = roundArea, aggregateCrops = TRUE,
               aggregate = "cluster", file = paste0("area_irrig_ini_", ctype, ".mz"))
  }
  # keep during development, but delete once mrwater implementation is only remaining
  calcOutput("AreaEquippedForIrrigation",
             aggregate = "cluster", cellular = TRUE,
             selectyears = magYearsPastLong, round = roundArea,
             outputStatistics = stats, file = paste0("avl_irrig_", ctype, ".mz"))

  # 42 water demand
  if (grepl("mrwater", dev)) {
    # irrigation water requirements for chosen irrigation system settings
    # Question: Should we generate different scenarios for different irrigation efficiencies?
    #           (i.e., initialization, all_sprinkler, all_drip)
    #           This would mean an additional set/column in MAgPIE
    # Should we return "off season" and "main season" separately? This would mean an
    # additional set in MAgPIE

    # irrigation water requirements in main growing season
    calcOutput("ActualIrrigWatRequirements", selectyears = lpjYears, iniyear = iniyear,
               lpjml = lpjml, climatetype = climatetype, usagetype = "withdrawal",
               irrigationsystem = irrigationsystem, multicropping = FALSE,
               aggregate = "cluster", file = paste0("irrig_req_crop_main_", ctype, ".mz"))
    # irrigation water requirements with current multiple cropping pattern (used in MAgPIE)
    calcOutput("ActualIrrigWatRequirements", selectyears = lpjYears, iniyear = iniyear,
               lpjml = lpjml, climatetype = climatetype, usagetype = "withdrawal",
               irrigationsystem = irrigationsystem, multicropping = "TRUE:actual:irrig_crop",
               aggregate = "cluster", file = paste0("irrig_req_crop_actualMC_", ctype, ".mz"))
    calcOutput("ActualIrrigWatRequirements", selectyears = lpjYears, iniyear = iniyear,
               lpjml = lpjml, climatetype = climatetype, usagetype = "withdrawal",
               irrigationsystem = irrigationsystem, multicropping = "TRUE:potential:endogenous",
               aggregate = "cluster", file = paste0("irrig_req_crop_annualMC_", ctype, ".mz"))
  }
  # keep during development stage for comparison purpose, but delete once mrwater is only realization
  calcOutput("Irrigation", lpjml = lpjml, years = lpjYears, climatetype = climatetype,
             aggregate = "cluster", round = 6,
             outputStatistics = stats, file = paste0("lpj_airrig_", ctype, ".mz"))
  if (grepl("+griddedL2Mcomp", dev)) {
    # For data comparison when updating lpjml version
    calcOutput("Irrigation", lpjml = lpjml, years = lpjYears, climatetype = climatetype,
               aggregate = FALSE, round = NULL,
               outputStatistics = stats, file = "lpj_airrig_0.5.mz")
  }

  # dummy Growing Period
  calcOutput("GrowingPeriod", lpjml = lpjml, years = lpjYears,
             climatetype = climatetype, yield_ratio = 0.1,
             aggregate = FALSE,
             round = 2, outputStatistics = stats, file = "lpj_grper_0.5.mz")

  if (grepl("mrwater", dev)) {
    # Potentially irrigated areas based on river routing and yield gain ranking
    calcOutput("WaterDataMAgPIE", output = "PotIrrigAreas",
               lpjml = lpjml, climatetype = climatetype,
               selectyears = lpjYears, iniyear = iniyear,
               aggregate = "cluster", file = paste0("area_pot_irrig_", ctype, ".mz"))

    calcOutput("WaterDataMAgPIE", output = "PotIrrigAreas",
               lpjml = lpjml, climatetype = climatetype,
               selectyears = lpjYears, iniyear = iniyear,
               aggregate = FALSE, file = paste0("area_pot_irrig", "_0.5", ".mz"))

    # Land available for irrigation (suitable land before water limitation):
    # end point of the interpolation of PIA and water between the land variants curr and pot
    calcOutput("WaterDataMAgPIE", output = "PotIrrigLand",
               lpjml = lpjml, climatetype = climatetype,
               selectyears = lpjYears, iniyear = iniyear,
               aggregate = "cluster", file = paste0("avl_land_irrig_", ctype, ".mz"))

    # Potential irrigation water withdrawals and consumption from renewable sources
    calcOutput("WaterDataMAgPIE", output = "WaterAvlMAgPIE",
               lpjml = lpjml, climatetype = climatetype,
               selectyears = lpjYears, iniyear = iniyear,
               aggregate = FALSE, file = paste0("pot_irr_wat", "_0.5", ".mz"))

    ### To Do: country-level water input (e.g. as weights in module 25), if needed:
    ### use argument countryAggregation of WaterDataMAgPIE (consistent with the
    ### cluster files; replaces the former pot_irr_wat_iso.cs3)

    calcOutput("WaterDataMAgPIE", output = "WaterAvlMAgPIE",
               lpjml = lpjml, climatetype = climatetype,
               selectyears = lpjYears, iniyear = iniyear,
               aggregate = "cluster", file = paste0("pot_irr_wat_", ctype, ".mz"))

    # Non-renewable groundwater pool for agriculture and non-agricultural uses (withdrawal)
    calcOutput("WaterDataMAgPIE", output = "NonrenGW",
               lpjml = lpjml, climatetype = climatetype,
               selectyears = lpjYears, iniyear = iniyear,
               aggregate = "cluster", file = paste0("nonren_gw_", ctype, ".mz"))

    # Non-agricultural water demand, demand served from renewable sources and unmet demand
    calcOutput("WaterDataMAgPIE", output = "NonAgWater",
               lpjml = lpjml, climatetype = climatetype,
               selectyears = lpjYears, iniyear = iniyear,
               aggregate = "cluster", file = paste0("wat_nonag_", ctype, ".mz"))

    # Environmental flow requirements (discharge-based, not additive across cells:
    # only at 0.5 degree for postprocessing and disaggregation)
    calcOutput("EFRMAgPIE",
               lpjml = lpjml, climatetype = climatetype, selectyears = lpjYears,
               aggregate = FALSE, file = paste0("efr", "_0.5", ".mz"))

    # End of the harmonization period of the water inputs (checked against sm_fix_SSP2 in MAgPIE)
    calcOutput("HarmonizationYearMAgPIE", aggregate = FALSE, file = "f25_harmonization_year.csv")
  }

  # 43 water availability
  calcOutput("AvlWater", lpjml = lpjml, years = lpjYears,
             climatetype = climatetype, seasonality = "grper",
             aggregate = "cluster",
             round = 6, outputStatistics = stats, file = paste0("lpj_watavail_grper_", ctype, ".mz"))
  calcOutput("AvlWater", lpjml = lpjml, years = lpjYears,
             climatetype = climatetype, seasonality = "total",
             aggregate = "cluster",
             round = 6, outputStatistics = stats, file = paste0("lpj_watavail_total_", ctype, ".mz"))

  # Keep for comparison until mrwater is only remaining realization, then delete when no longer needed/used
  calcOutput("EFRSmakthin", lpjml = lpjml, years = lpjYears, climatetype = climatetype,
             aggregate = "cluster",
             round = 6, seasonality = "grper",
             outputStatistics = stats, file = paste0("lpj_envflow_grper_", ctype, ".mz"))
  calcOutput("EFRSmakthin", lpjml = lpjml, years = lpjYears, climatetype = climatetype,
             aggregate = "cluster",
             round = 6, seasonality = "total",
             outputStatistics = stats, file = paste0("lpj_envflow_total_", ctype, ".mz"))

  if (dev == "EFRtest") {
    calcOutput("EnvmtlFlow", lpjml = lpjml, years = lpjYears, climatetype = climatetype,
               aggregate = "cluster",
               round = 6, seasonality = "grper",
               outputStatistics = stats, file = paste0("envflow_grper_", ctype, ".cs3"))
    calcOutput("EnvmtlFlow", lpjml = lpjml, years = lpjYears, climatetype = climatetype,
               aggregate = "cluster",
               round = 6, seasonality = "total",
               outputStatistics = stats, file = paste0("envflow_total_", ctype, ".cs3"))
  }

  # Keep for comparison until mrwater is only realization, then delete when no longer needed/used
  calcOutput("WaterUseNonAg", datasource = "WATERGAP_ISIMIP", usetype = "all:all",
             selectyears = lpjYears, seasonality = "grper", lpjml = lpjml, climatetype = climatetype,
             aggregate = "cluster",
             outputStatistics = stats, file = paste0("watdem_nonagr_grper_", ctype, ".mz"))

  calcOutput("WaterUseNonAg", datasource = "WATERGAP_ISIMIP", usetype = "all:all",
             selectyears = lpjYears, seasonality = "total", lpjml = lpjml, climatetype = climatetype,
             aggregate = "cluster",
             outputStatistics = stats, file = paste0("watdem_nonagr_total_", ctype, ".mz"))

  # 44 biodiversity
  calcOutput("BiomeType", aggregate = "cluster", round = roundArea,
             outputStatistics = stats, file = paste0("biorealm_biome_", ctype, ".mz"))
  calcOutput("Luh2SideLayers", aggregate = "cluster",
             round = roundArea, outputStatistics = stats, file = paste0("luh2_side_layers_", ctype, ".mz"))
  calcOutput("Luh2SideLayers", aggregate = FALSE,
             round = NULL, outputStatistics = stats, file = "luh2_side_layers_0.5.mz")
  calcOutput("RRLayer", aggregate = "cluster",
             round = roundArea, outputStatistics = stats, file = paste0("rr_layer_", ctype, ".mz"))

  # 45 climate
  calcOutput("ClimateClass", aggregate = "cluster", datasource = "koeppen",
             years = "y2001", outputStatistics = stats,
             file = paste0("koeppen_geiger_", ctype, ".mz"))  # years available: 1951, 1976, 2001
  calcOutput("ClimateClass", aggregate = "cluster", datasource = "ipcc",
             outputStatistics = stats, file = paste0("ipcc_climate_zones_", ctype, ".mz"))
  calcOutput("CellCountryFraction", aggregate = "cluster",
             outputStatistics = stats, file = paste0("cell_country_fraction_", ctype, ".mz"))

  # 50 nitrogen
  calcOutput("AtmosphericDepositionRates", cellular = TRUE, aggregate = FALSE, round = NULL,
             file = "f50_AtmosphericDepositionRates_0.5.mz")
  calcOutput("NitrogenFixationRateNatural", aggregate = FALSE, round = NULL,
             file = "f50_NitrogenFixationRateNatural_0.5.mz")

  calcOutput("AtmosphericDepositionRates", cellular = TRUE, aggregate = "cluster", round = 6,
             outputStatistics = stats, file = paste0("f50_AtmosphericDepositionRates_", ctype, ".mz"))
  calcOutput("NitrogenFixationRateNatural", aggregate = "cluster", round = 6,
             outputStatistics = stats, file = paste0("f50_NitrogenFixationRateNatural_", ctype, ".mz"))

  calcOutput("SchulteUebbing", aggregate = FALSE, round = NULL,
             outputStatistics = stats, file = "criticalNitrogenSurplus_0.5.mz")

  # 52 carbon
  calcOutput("Carbon", aggregate = FALSE, lpjml = lpjml, climatetype = climatetype,
             round = NULL, years = lpjYears, outputStatistics = stats, file = "lpj_carbon_stocks_0.5.mz")
  calcOutput("TopsoilCarbon", aggregate = FALSE, lpjml = lpjml, climatetype = climatetype,
             round = NULL, years = lpjYears, outputStatistics = stats, file = "lpj_carbon_topsoil_0.5.mz")

  calcOutput("Carbon", aggregate = "cluster", lpjml = lpjml, climatetype = climatetype,
             round = 6, years = lpjYears, outputStatistics = stats, file = paste0("lpj_carbon_stocks_", ctype, ".mz"))
  calcOutput("TopsoilCarbon", aggregate = "cluster", lpjml = lpjml, climatetype = climatetype,
             round = 6, years = lpjYears, outputStatistics = stats, file = paste0("lpj_carbon_topsoil_", ctype, ".mz"))

  # 58 peatland
  calcOutput("Peatland", subtype = "degraded", aggregate = FALSE,
             round = NULL, outputStatistics = stats, file = "f58_peatland_degrad_0.5.mz")
  calcOutput("Peatland", subtype = "intact", aggregate = FALSE,
             round = NULL, outputStatistics = stats, file = "f58_peatland_intact_0.5.mz")
  calcOutput("Peatland", subtype = "degraded", aggregate = "cluster", round = roundArea,
             outputStatistics = stats, file = paste0("f58_peatland_degrad_", ctype, ".mz"))
  calcOutput("Peatland", subtype = "intact", aggregate = "cluster", round = roundArea,
             outputStatistics = stats, file = paste0("f58_peatland_intact_", ctype, ".mz"))

  calcOutput("Peatland2", aggregate = FALSE, round = NULL,
             outputStatistics = stats, file = "f58_peatland_area_0.5.mz")
  calcOutput("Peatland2", aggregate = "cluster", round = roundArea,
             outputStatistics = stats, file = paste0("f58_peatland_area_", ctype, ".mz"))
  calcOutput("Peatland2", aggregate = FALSE, round = roundArea,
             countryLevel = TRUE, outputStatistics = stats, file = "f58_peatland_area_iso.cs3")

  # 59 som
  calcOutput("SOMinitialsiationPools", aggregate = "cluster", round = 6,
             outputStatistics = stats, file = paste0("f59_som_initialisation_pools_", ctype, ".mz"))
  calcOutput("SOCLossShare", aggregate = "cluster", rate = "loss", round = 6,
             outputStatistics = stats, file = paste0("cshare_released_", ctype, ".mz"))

  ### Preprocessing outputs needed for post-processing and indicator calculation ###
  calcOutput("NPPyearly", subtype = "preind", unit = "tC/m2",
             lpjml = lpjml, climatetype = climatetype,
             aggregate = "cluster",
             file = "NPPpreind.mz")
  calcOutput("NPPyearly", subtype = "pnv", unit = "tC/m2",
             lpjml = lpjml, climatetype = climatetype,
             aggregate = "cluster", years = lpjYears,
             file = "NPPpot.mz")

  calcOutput("NPPyearly", subtype = "preind", unit = "tC/m2",
             lpjml = lpjml, climatetype = climatetype,
             aggregate = FALSE,
             file = "NPPpreind_0.5.mz")
  calcOutput("NPPyearly", subtype = "pnv", unit = "tC/m2",
             lpjml = lpjml, climatetype = climatetype,
             aggregate = FALSE, years = lpjYears,
             file = "NPPpot_0.5.mz")

  ##### AGGREGATION ######

  # create info file
  writeInfo <- function(file, lpjmlData, resHigh, resOut, rev, cluster) {
    functioncall <- paste(deparse(sys.call(-3)), collapse = "")

    map <- toolGetMapping(type = "regional", where = "mappingfolder", name = getConfig("regionmapping"))
    regionscode <- regionscode(map)

    info <- c("lpj2magpie settings:",
              paste("* LPJmL data:", lpjmlData),
              paste("* Revision:", rev),
              "", "aggregation settings:",
              paste("* Input resolution:", resHigh),
              paste("* Output resolution:", resOut),
              paste("* Regionscode:", regionscode),
              "* Number of clusters per region:",
              paste(format(names(cluster), width = 5, justify = "right"), collapse = ""),
              paste(format(cluster, width = 5, justify = "right"), collapse = ""),
              paste("* Call:", functioncall))

    base::cat(info, file = file, sep = "\n")
  }
  nrClusterPerRegion <- substr(attributes(p$data)$legend_text, 6,
                               nchar(attributes(p$data)$legend_text) - 1)

  writeInfo(file = "info.txt",
            lpjmlData = climatetype,
            resHigh = "0.5",
            resOut = ctype,
            rev = rev,
            cluster = nrClusterPerRegion)

  mstools::toolWriteMadratLog()

  return(list(tag = versionTag,
              pucTag = sub("^[^_]*_", "", versionTag)))
}
