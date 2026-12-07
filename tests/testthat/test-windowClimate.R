## projected climate for 2010-2020: MAT = 0, 1, ..., 10 (the year minus 2010), CMI = 100 everywhere
testYears <- 2010:2020
testProjected <- function() {
  mat <- terra::rast(lapply(seq_along(testYears) - 1, function(v) testRaster(rep(v, 16))))
  cmi <- terra::rast(lapply(testYears, function(y) testRaster(rep(100, 16))))
  names(mat) <- names(cmi) <- paste0("year", testYears)
  list(MAT = mat, CMI = cmi)
}

test_that("windowClimate averages the trailing window", {
  out <- windowClimate(testProjected(), c(a = "MAT", b = "CMI"), year = 2020, window = 7)
  expect_named(out, c("MAT", "CMI"))
  ## 2014-2020 -> MAT 4..10, mean 7
  expect_equal(unique(terra::values(out[["MAT"]], mat = FALSE)), 7)
  expect_equal(unique(terra::values(out[["CMI"]], mat = FALSE)), 100)
  ## window 1 is the single year
  expect_equal(unique(terra::values(windowClimate(testProjected(), "MAT", 2015, 1)[["MAT"]], mat = FALSE)), 5)
})

test_that("windowClimate ends the window in the climate year it is given (e.g. a year sampled after 2100)", {
  ## a simulation year mapped to climate year 2016 uses 2014-2016, whatever the simulation year is
  out <- windowClimate(testProjected(), "MAT", year = 2016, window = 3)
  expect_equal(unique(terra::values(out, mat = FALSE)), mean(4:6))
})

test_that("windowClimate names the missing years when the run-in is too short", {
  expect_error(windowClimate(testProjected(), "MAT", year = 2012, window = 7), "year2006")
  expect_error(windowClimate(testProjected(), "MAT", year = 2020, window = 0), "whole number")
  expect_error(windowClimate(testProjected(), "DD5", year = 2020, window = 2), "no climate rasters for DD5")
})

test_that("calculateClimateEffect with climateWindow uses the windowed climate, not currentClimateRasters", {
  cce <- testCceArgs(climateShift = 0, model = testModel(coefLogAge = 0, coefBiomass = 0))
  ## currentClimateRasters (single year) would give MAT 2; the 3-year window ending in 2020 gives mean(8:10) = 9
  cce$projectedClimateRasters <- testProjected()
  cce$climateWindow <- 3
  out <- calculateClimateEffect(testCohortData(), testPixelGroupMap(), cce, gmcsGrowthLimits = c(0, 400),
                                gmcsMinAge = 30, time = 2020)
  expect_equal(unique(out[age >= 30, MAT]), 9)
  expect_equal(unique(out[age >= 30, MATanomaly]), 9 - 2)      # anomaly from the normal (2)
  ## the window ends in climateYear when given
  cce$climateYear <- 2016
  out2 <- calculateClimateEffect(testCohortData(), testPixelGroupMap(), cce, gmcsGrowthLimits = c(0, 400),
                                 gmcsMinAge = 30, time = 2107)
  expect_equal(unique(out2[age >= 30, MAT]), mean(4:6))
})

test_that("calculateClimateEffect without climateWindow (or window 1) is unchanged", {
  args <- list(cohortData = testCohortData(), pixelGroupMap = testPixelGroupMap(),
               cceArgs = testCceArgs(climateShift = 1.5), gmcsGrowthLimits = c(0, 400), gmcsMinAge = 30, time = 2011)
  ref <- do.call(calculateClimateEffect, args)
  args$cceArgs$climateWindow <- 1
  expect_equal(do.call(calculateClimateEffect, args), ref)
})

test_that("climateWindow > 1 without projectedClimateRasters fails clearly", {
  cce <- testCceArgs(); cce$climateWindow <- 7
  expect_error(calculateClimateEffect(testCohortData(), testPixelGroupMap(), cce, gmcsGrowthLimits = c(0, 400),
                                      gmcsMinAge = 30, time = 2020), "projectedClimateRasters")
})
