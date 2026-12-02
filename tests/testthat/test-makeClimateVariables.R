## The previous, project-level helper (climateGrowth's R/makeClimateVariablesForModule.R, also proposed in PR #11
## as makeClimateVariablesForGMCS), kept so the new function is checked against what canClimateData got before.
oldMakeClimateVariables <- function(vars, type = "projected", years = 2020:2050, yearType = "future_years") {
  if (grepl("period", yearType)) vars <- paste0(vars, "_normal")
  if (type == "projected") {
    out <- lapply(vars, FUN = function(var, year = years) {
      list(vars = paste0("future_", var), fun = quote(calcAsIs), .dots = list(year))
    })
  } else if (type == "historical") {
    out <- lapply(vars, FUN = function(var, year = years) {
      list(vars = paste0("historical_", var), fun = quote(calcAsIs), .dots = list(year))
    })
  } else stop("incorrect type: ", type)
  names(out) <- paste0(type, "_", vars)
  lapply(out, function(x) { x$.dots <- stats::setNames(x$.dots, yearType); x })
}

test_that("makeClimateVariables gives what the previous helper gave", {
  v <- c("MAT", "CMI")
  expect_identical(makeClimateVariables(v, "projected", years = 2020:2100),
                   oldMakeClimateVariables(v, "projected", years = 2020:2100))
  expect_identical(makeClimateVariables(v, "historical", years = "1991_2020", yearType = "historical_period"),
                   oldMakeClimateVariables(v, "historical", years = "1991_2020", yearType = "historical_period"))
  expect_identical(makeClimateVariables(v, "historical", years = 1991:2020),
                   oldMakeClimateVariables(v, "historical", years = 1991:2020, yearType = "historical_years"))
})

test_that("entries ask canClimateData for each variable, as is", {
  out <- makeClimateVariables(c("MAT", "CMI"), "projected", years = 2020:2030)
  expect_named(out, c("projected_MAT", "projected_CMI"))
  expect_equal(out$projected_MAT$vars, "future_MAT")
  expect_identical(out$projected_MAT$fun, quote(calcAsIs))
  expect_equal(out$projected_MAT$.dots, list(future_years = 2020:2030))
})

test_that("periods give normals, named <var>_normal", {
  out <- makeClimateVariables("MAT", "historical", years = "1991_2020", yearType = "historical_period")
  expect_named(out, "historical_MAT_normal")
  expect_equal(out[[1]]$vars, "historical_MAT_normal")
  expect_equal(out[[1]]$.dots, list(historical_period = "1991_2020"))
})

test_that("storeAs puts observed years where annual climate is read from (a hindcast)", {
  out <- makeClimateVariables(c("MAT", "CMI"), "historical", years = 1991:2020, storeAs = "projected")
  expect_named(out, c("projected_MAT", "projected_CMI"))
  ## still observed data
  expect_equal(out$projected_MAT$vars, "historical_MAT")
  expect_equal(out$projected_MAT$.dots, list(historical_years = 1991:2020))
})

test_that("names of a named vector (the anomaly names in climateVariablesForGMCS) are ignored", {
  expect_named(makeClimateVariables(c(a_MAT = "MAT", "CMI"), "projected", years = 2020),
               c("projected_MAT", "projected_CMI"))
})

test_that("bad arguments fail clearly", {
  expect_error(makeClimateVariables("MAT", "future", years = 2020), "should be one of")
  expect_error(makeClimateVariables("MAT", "projected", years = 2020, yearType = "historical_years"), "does not match")
  expect_error(makeClimateVariables("MAT", "projected", years = 2020, yearType = "decade"), "should be one of")
  expect_error(makeClimateVariables("MAT", "projected", years = 2020, storeAs = "current"), "should be one of")
  expect_error(makeClimateVariables("MAT", "projected"), "`years` is required")
  expect_error(makeClimateVariables(character(), "projected", years = 2020), "climate variable names")
})
