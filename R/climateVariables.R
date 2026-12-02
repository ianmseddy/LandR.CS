#' Build canClimateData's `climateVariables`
#'
#' Makes the list that canClimateData's `climateVariables` expects: one entry per variable, asking for that
#' variable's annual values or normal, projected or historical, as is (`calcAsIs`). LandR.CS and climateYear
#' read the annual climate from `projectedClimateRasters` and the normals (`<var>_normal`) from
#' `historicalClimateRasters`.
#'
#' @param vars climate variables, e.g. `c("MAT", "CMI")` (ClimateNA names).
#' @param type `"projected"` (a GCM projection) or `"historical"` (observed climate).
#' @param years the years (annual values, e.g. `2020:2100`) or the normal period (e.g. `"1991_2020"`).
#' @param yearType what `years` are: `"future_years"`, `"future_period"`, `"historical_years"` or
#'   `"historical_period"`. A period gives normals, named `<var>_normal`. Defaults to annual years of `type`.
#' @param storeAs `"projected"` or `"historical"`: the prefix of the entries' names, which decides the list
#'   canClimateData puts the rasters in (`projectedClimateRasters` or `historicalClimateRasters`). Defaults
#'   to `type`. Use `type = "historical", storeAs = "projected"` to drive a simulation with observed annual
#'   climate (a hindcast): those years are then where climateYear and LandR.CS look for annual climate.
#' @return a named list, as canClimateData's `climateVariables`: names `<storeAs>_<var>` (or
#'   `<storeAs>_<var>_normal`), each a list of `vars` (`<future|historical>_<var>`), `fun` (`calcAsIs`) and
#'   `.dots` (the years, named by `yearType`).
#' @importFrom stats setNames
#' @export
#' @examples
#' ## projected annual climate, and the historical normal that anomalies are measured against
#' c(makeClimateVariables(c("MAT", "CMI"), "projected", years = 2020:2100),
#'   makeClimateVariables(c("MAT", "CMI"), "historical", years = "1991_2020", yearType = "historical_period"))
#' ## a hindcast: observed 1991-2020 years, stored where annual climate is read from
#' makeClimateVariables("MAT", "historical", years = 1991:2020, storeAs = "projected")
makeClimateVariables <- function(vars, type = c("projected", "historical"), years,
                                 yearType = paste0(if (type == "projected") "future" else "historical", "_years"),
                                 storeAs = type) {
  type <- match.arg(type)
  if (missing(years)) stop("`years` is required (e.g. 2020:2100, or \"1991_2020\" for a normal)")
  yearType <- match.arg(yearType, c("future_years", "future_period", "historical_years", "historical_period"))
  storeAs <- match.arg(storeAs, c("projected", "historical"))
  if (!startsWith(yearType, if (type == "projected") "future" else "historical"))
    stop("yearType '", yearType, "' does not match type '", type, "'")
  vars <- unname(as.character(vars))
  if (!length(vars) || anyNA(vars) || any(!nzchar(vars))) stop("`vars` must be climate variable names")
  if (grepl("period", yearType)) vars <- paste0(vars, "_normal")

  source <- if (type == "projected") "future" else "historical"
  out <- lapply(vars, function(var) {
    list(vars = paste0(source, "_", var), fun = quote(calcAsIs), .dots = setNames(list(years), yearType))
  })
  names(out) <- paste0(storeAs, "_", vars)
  out
}
