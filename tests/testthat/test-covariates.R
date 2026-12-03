test_that("calculateClimateEffect gives the same result as before the covariate functions were split out", {
  ## the version before the refactor, sourced into its own environment
  old <- new.env(parent = asNamespace("LandR.CS"))
  sys.source(test_path("fixtures", "biomassGM_before_refactor.R"), envir = old)
  for (shift in c(0, 1.5, -2)) {
    args <- list(cohortData = testCohortData(), pixelGroupMap = testPixelGroupMap(),
                 cceArgs = testCceArgs(climateShift = shift, model = testModel(coefLogAge = 1, coefBiomass = 0.02)),
                 gmcsGrowthLimits = c(0, 400), gmcsMinAge = 30, time = 2011)
    expect_equal(do.call(calculateClimateEffect, args), do.call(old$calculateClimateEffect, args))
  }
})

test_that("climateCovariates: variables and their anomalies, averaged by pixelGroup", {
  cce <- testCceArgs(climateShift = 1.5)
  out <- climateCovariates(cce$currentClimateRasters, cce$historicalClimateRasters,
                           cce$climateVariablesForGMCS, testPixelGroupMap())
  data.table::setkey(out, pixelGroup)
  expect_equal(out$pixelGroup, c(1L, 2L))                 # NA pixels dropped
  expect_equal(out$MAT, c(3.5, 3.5))
  expect_equal(out$MATanomaly, c(1.5, 1.5))
  expect_equal(out$CMIanomaly, c(1.5, 1.5))
})

test_that("climateCovariates averages within pixelGroups", {
  pgm <- testPixelGroupMap()
  mat <- testRaster(c(rep(1, 3), rep(3, 3), rep(10, 6), rep(99, 4)))
  names(mat) <- "MAT"
  out <- climateCovariates(mat, NULL, c("MAT"), pgm)
  data.table::setkey(out, pixelGroup)
  expect_equal(out$MAT, c(2, 10))
})

test_that("climateCovariates without anomalies does not need normals", {
  mat <- testRaster(rep(4, 16)); names(mat) <- "MAT"
  expect_named(climateCovariates(mat, NULL, "MAT", testPixelGroupMap()), c("pixelGroup", "MAT"), ignore.order = TRUE)
})

test_that("missing normals fail clearly", {
  cce <- testCceArgs()
  expect_error(climateCovariates(cce$currentClimateRasters, list(MAT_normal = cce$historicalClimateRasters$MAT_normal),
                                 cce$climateVariablesForGMCS, testPixelGroupMap()), "CMI_normal")
})

test_that("normalCovariates: the normals, with anomalies 0", {
  cce <- testCceArgs()
  out <- normalCovariates(cce$historicalClimateRasters, cce$climateVariablesForGMCS, testPixelGroupMap())
  expect_true(all(out$MAT == 2) && all(out$CMI == 1))
  expect_true(all(out$MATanomaly == 0) && all(out$CMIanomaly == 0))
  ## the same columns as a current climate, so both can be predicted on
  cur <- climateCovariates(cce$currentClimateRasters, cce$historicalClimateRasters,
                           cce$climateVariablesForGMCS, testPixelGroupMap())
  expect_setequal(names(out), names(cur))
})

test_that("cohortCovariates: minimum age, stand biomass and biomass-weighted log age, without modifying the input", {
  cd <- testCohortData()
  before <- data.table::copy(cd)
  out <- cohortCovariates(cd, gmcsMinAge = 30)
  expect_equal(cd, before)
  expect_true(all(out$age >= 30))
  pg2 <- out[pixelGroup == 2]
  expect_equal(nrow(pg2), 1L)                          # the age-20 cohort is dropped
  expect_equal(pg2$standBiomass, 150)
  pg1 <- out[pixelGroup == 1]
  expect_equal(unique(pg1$logAge), log((100 * 50 + 200 * 80) / 300))
})

test_that("cohortCovariates works on initial cohorts, which have no mortality column yet", {
  ## cohortData as Biomass_borealDataPrep makes it: Biomass_core adds `mortality` (and `aNPPAct`) in its init
  cd <- testCohortData()[, .(pixelGroup, speciesCode, age, B)]
  out <- cohortCovariates(cd, gmcsMinAge = 30)
  expect_false("mortality" %in% names(out))
  ## the covariates are the same as with the column
  withMort <- cohortCovariates(testCohortData(), gmcsMinAge = 30)
  expect_equal(out, withMort[, -"mortality"])
})

test_that("cohortCovariates names missing required columns", {
  expect_error(cohortCovariates(testCohortData()[, -"B"], gmcsMinAge = 30), "missing: B")
})
