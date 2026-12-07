#' Climate averaged over a trailing window of years
#'
#' The growth and mortality models are fitted to climate averaged over each plot's remeasurement interval
#' (typically 5-10 years), so single-year climate is more variable than anything they were fitted to. This
#' averages each climate variable over the `window` years ending in `year` (a trailing window: `year - window + 1`
#' to `year`), so the climate a cohort responds to is like the climate the models learned from.
#'
#' Only the growth and mortality predictions use this; modules reading `currentClimateRasters` (e.g. fire) still get
#' single-year climate. When climateYear maps a simulation year to another climate year (e.g. 2107 to 2080 after the
#' projections end), the window ends in that climate year (2074-2080).
#'
#' @param rasters canClimateData-style list of `SpatRaster`s, one per variable, layers named `year<YYYY>`
#'   (e.g. `projectedClimateRasters`).
#' @param vars the climate variables (e.g. `climateVariablesForGMCS`; names are ignored).
#' @param year the (climate) year the window ends in.
#' @param window number of years averaged; 1 returns the single year.
#' @return a `SpatRaster`, one layer per variable, named as the variables.
#' @export
#' @examples
#' r <- terra::rast(nrows = 1, ncols = 1, nlyrs = 3, vals = c(1, 2, 6))
#' names(r) <- paste0("year", 2018:2020)
#' windowClimate(list(MAT = r), "MAT", year = 2020, window = 3) # mean of 2018-2020: 3
windowClimate <- function(rasters, vars, year, window = 1L) {
  vars <- unname(as.character(vars))
  window <- as.integer(window)
  if (length(window) != 1L || is.na(window) || window < 1L) stop("`window` must be a whole number >= 1")
  need <- paste0("year", seq(year - window + 1L, year))
  out <- lapply(vars, function(v) {
    r <- rasters[[v]]
    if (is.null(r)) stop("no climate rasters for ", v)
    missing <- setdiff(need, names(r))
    if (length(missing))
      stop("climate window for ", year, " needs ", paste(missing, collapse = ", "), " of ", v,
           "; ask canClimateData for years from ", year - window + 1L, " (e.g. 10 years before the start)")
    if (window == 1L) r[[need]] else terra::mean(r[[need]])
  }) |>
    rast()
  names(out) <- vars
  out
}
