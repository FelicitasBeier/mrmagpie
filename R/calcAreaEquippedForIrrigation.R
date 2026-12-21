#' @title calcAreaEquippedForIrrigation
#' @description Calculates the area equipped for irrigation from the physical irrigated croparea
#'              of \code{calcCroparea} including irrigated fallow land, so that it is consistent
#'              with the irrigated croparea and irrigated fallow land of the MAgPIE initialisation.
#'              Cropland irrigated (incl. irrigated fallow) at least once in the last 20 years
#'              is assumed to be equipped for irrigation.
#'
#' @param cellular    if TRUE: 0.5 degree resolution returned
#' @param selectyears default on "past"
#'
#' @return List of magpie objects with results on country/cellular level,
#'         weight on country level, unit and description.
#'
#' @author Benjamin Leon Bodirsky, Kristine Karstens, Felicitas Beier
#'
#' @seealso
#' [calcCroparea()]
#' @examples
#' \dontrun{
#' calcOutput("AreaEquippedForIrrigation", cellular = TRUE, aggregate = FALSE)
#' }
calcAreaEquippedForIrrigation <- function(cellular = FALSE,
                                          selectyears = "past_til2020") {

  selectyears <- sort(magpiesets::findset(selectyears, noset = "original"))
  years       <- as.integer(substring(selectyears, 2))

  # physical irrigated croparea including irrigated fallow land (in Mha)
  irrigArea <- calcOutput("Croparea", sectoral = "kcr", physical = TRUE, fallow = TRUE,
                          cellular = TRUE, irrigation = TRUE, aggregate = FALSE)
  irrigArea <- dimSums(irrigArea[, , "irrigated"], dim = 3)

  # Cropland that is irrigated at least once in the last 20 years
  # is defined as "equipped for irrigation".
  dataYears <- getYears(irrigArea, as.integer = TRUE)
  out <- mbind(lapply(years, function(year) {
    span <- paste0("y", intersect((year - 20):year, dataYears))
    setYears(Reduce(pmax, lapply(span, function(y) irrigArea[, y, ])), paste0("y", year))
  }))
  getItems(out, dim = 3) <- "AEI"

  # aggregate to iso level
  if (!cellular) {
    out <- dimSums(out, dim = c("x", "y"))
    out <- toolCountryFill(out, fill = 0)
  }

  return(list(x            = out,
              weight       = NULL,
              unit         = "million ha",
              description  = "Area equipped for irrigation",
              isocountries = !cellular))
}
