nonlandItems <- c("bioh.primf", "bioh.secmf", "wood_harvest_area.primf", "wood_harvest_area.secmf",
                  "harvest_weight_type.roundwood", "harvest_weight_type.fuelwood", "fertilizer.c3ann")

# the reliability weight of a calibration area, see toolProjectFertilizerKgPerHa
.weight <- function(calibratedMha) calibratedMha / (calibratedMha + 0.001)

test_that("calcNonlandHarmonized works with harmonization = absoluteChanges", {
  harmonizationYear <- 2020

  # real MAgPIE/LUH3 source data is not available in CI, so the source data
  # functions are mocked with synthetic data
  # for reg.one the kg C per Mha of primf drops in the input from 2000 to 500,
  # the raw absolute change is negative, so the harmonizer clamps it to zero
  # and it is later set to the smallest positive rate
  xInput <- new.magpie(c("reg.one", "reg.two"), years = c(2020, 2025, 2030), names = nonlandItems, fill = 0)
  xInput["reg.one", 2020, ] <- c(2000, 1500, 1, 1, 3, 1, 400)
  xInput["reg.one", 2025, ] <- c(500, 1600, 1, 1, 2, 2, 500)
  # in 2030 reg.two has cropland again, so no fertilizer is lost that year
  xInput["reg.one", 2030, ] <- c(500, 1600, 1, 1, 2, 2, 450)
  xInput["reg.two", 2020, ] <- c(1000, 1000, 1, 1, 1, 1, 500)
  xInput["reg.two", 2025, ] <- c(1200, 1000, 1, 1, 1, 1, 600)
  xInput["reg.two", 2030, ] <- c(1200, 1000, 1, 1, 1, 1, 550)
  attr(xInput, "geometry") <- "point"
  attr(xInput, "crs") <- "EPSG:4326"
  getSets(xInput) <- c("region", "id", "year", "category", "data")

  xTarget <- new.magpie(c("reg.one", "reg.two"), years = c(2010, 2020), names = nonlandItems, fill = 0)
  xTarget["reg.one", 2010, ] <- c(1000, 1500, 1, 1, 2, 2, 500)
  xTarget["reg.one", 2020, ] <- c(1000, 1500, 1, 1, 2, 2, 500)
  xTarget["reg.two", 2010, ] <- c(1000, 1000, 1, 1, 1, 1, 400)
  xTarget["reg.two", 2020, ] <- c(1000, 1000, 1, 1, 1, 1, 400)
  getSets(xTarget) <- c("region", "id", "year", "category", "data")

  # fertilizer in the target data is in kg ha-1 yr-1, with 100 Mha of cropland
  # it corresponds to 50 Tg in reg.one and 40 Tg in reg.two
  landTarget <- new.magpie(c("reg.one", "reg.two"), years = c(2010, 2020),
                           names = c("c3ann", "pastr"), fill = 100)
  landHarmonized <- new.magpie(c("reg.one", "reg.two"), years = c(2010, 2020, 2025, 2030),
                               names = c("c3ann", "pastr"), fill = 100)
  # reg.two has no harmonized cropland in 2025, so its rate must be zero
  landHarmonized["reg.two", 2025, "c3ann"] <- 0

  # wood harvest area stays at 1 Mha yr-1 everywhere
  harvestArea <- new.magpie(c("reg.one", "reg.two"), years = c(2010, 2020, 2025, 2030),
                            names = c("wood_harvest_area.primf", "wood_harvest_area.secmf"), fill = 1)
  getSets(harvestArea) <- c("region", "id", "year", "category", "data")

  # temporarily replaces calcOutput in the package namespace, so the internal
  # source data calls return the synthetic data above and anything else errors
  # for equal harmonization years the Extrapolated targets are the LowRes
  # targets returned unchanged (see test-calcNonlandTargetExtrapolated.R)
  local_mocked_bindings(
    calcOutput = function(name, ...) {
      switch(name,
             NonlandInputRecategorized = xInput,
             NonlandTargetExtrapolated = xTarget,
             LandTargetExtrapolated = landTarget,
             LandHarmonized = landHarmonized,
             LandInputRecategorized = landHarmonized,
             WoodHarvestAreaHarmonized = harvestArea,
             stop("unexpected calcOutput call for \"", name, "\""))
    }
  )

  # reg.one's projected rate of 1500 kg ha-1 yr-1 in 2025 is capped at 1200
  expect_no_warning(
    expect_message(
      result <- calcNonlandHarmonized(input = "magpie", target = "luh3",
                                      harmonizationPeriod = c(harmonizationYear, harmonizationYear),
                                      harmonization = "absoluteChanges"),
      "capping fertilizer"
    )
  )
  x <- result$x

  expect_false(is.null(attr(x, "geometry")))
  expect_false(is.null(attr(x, "crs")))
  expect_true(setequal(getItems(x, 3), nonlandItems))
  expect_equal(getYears(x, as.integer = TRUE), c(2010, 2020, 2025, 2030))

  # before and in the harmonization year target data is returned unchanged
  expect_true(max(abs(x[, c(2010, 2020), ] - xTarget[, c(2010, 2020), ])) < 10^-5)

  # the rate offset of the harmonization year (500 - 4000 for reg.one,
  # 400 - 5000 for reg.two), weighted by the 100 Mha that calibrate it, is added
  # to the input rates: reg.one gets 5000 - 3500 in 2025, above the cap of 1200,
  # and 4500 - 3500 in 2030, reg.two has no harmonized cropland in 2025 and gets
  # 5500 - 4600 in 2030
  expect_equal(as.vector(x["reg.one", 2025, "fertilizer"]), 1200)
  expect_equal(as.vector(x["reg.two", 2025, "fertilizer"]), 0)
  expect_equal(as.vector(x["reg.one", 2030, "fertilizer"]), 4500 - 3500 * .weight(100))
  expect_equal(as.vector(x["reg.two", 2030, "fertilizer"]), 5500 - 4600 * .weight(100))
  expect_true(all(is.finite(x)))

  # the parallel target 4500 + (4300 - 5500) = 3300 of the merged region
  # (dimSums reads the dots in reg.one/reg.two as cell separators, merging both
  # cells into one region) is distributed over its clusters (weight:
  # recalculated bioh): the clamped kg C per Mha rate of 0 for reg.one primf is
  # set to the smallest positive rate (1000), giving weights 1000/1600 in
  # reg.one and 1200/1000 in reg.two, so every cluster gets its weight share of
  # the 4800 of the region
  expect_equal(as.vector(x["reg.one", 2025, c("bioh.primf", "bioh.secmf")]),
               3300 * c(1000, 1600) / 4800)
  expect_equal(as.vector(x["reg.two", 2025, c("bioh.primf", "bioh.secmf")]),
               3300 * c(1200, 1000) / 4800)
  expect_equal(as.vector(x["reg.one", 2025, c("harvest_weight_type.roundwood",
                                              "harvest_weight_type.fuelwood")]), c(1, 3))

  # wood harvest area equals the harmonized harvest area
  expect_equal(as.vector(x["reg.one", 2025, "wood_harvest_area.primf"]), 1)
  expect_true(all(x >= 0))
})

test_that("absoluteChanges caps fertilizer rates at the plausibility threshold", {
  # the input rate grows from 1000 to 3000 kg ha-1 yr-1, with the offset of
  # 50 - 1000 the projected rate of 2050 kg ha-1 yr-1 in 2025 is above the
  # plausibility threshold of 1200 and capped there, 85 Tg are removed
  xInput <- new.magpie("reg.one", years = c(2020, 2025), names = nonlandItems, fill = 0)
  xInput[, 2020, ] <- c(1000, 1000, 1, 1, 1, 1, 100)
  xInput[, 2025, ] <- c(1000, 1000, 1, 1, 1, 1, 300)
  attr(xInput, "geometry") <- "point"
  attr(xInput, "crs") <- "EPSG:4326"
  getSets(xInput) <- c("region", "id", "year", "category", "data")

  xTarget <- new.magpie("reg.one", years = c(2010, 2020), names = nonlandItems, fill = 1)
  xTarget[, , "fertilizer.c3ann"] <- 50
  getSets(xTarget) <- c("region", "id", "year", "category", "data")

  land <- new.magpie("reg.one", years = c(2010, 2020, 2025), names = c("c3ann", "pastr"), fill = 100)

  harvestArea <- new.magpie("reg.one", years = c(2010, 2020, 2025),
                            names = c("wood_harvest_area.primf", "wood_harvest_area.secmf"), fill = 1)
  getSets(harvestArea) <- c("region", "id", "year", "category", "data")

  local_mocked_bindings(
    calcOutput = function(name, ...) {
      switch(name,
             NonlandInputRecategorized = xInput,
             NonlandTargetExtrapolated = xTarget,
             LandTargetExtrapolated = land[, c(2010, 2020), ],
             LandHarmonized = land,
             LandInputRecategorized = land,
             WoodHarvestAreaHarmonized = harvestArea,
             stop("unexpected calcOutput call for \"", name, "\""))
    }
  )

  conditions <- captureConditions(
    result <- calcNonlandHarmonized(input = "magpie", target = "luh3",
                                    harmonizationPeriod = c(2020, 2020),
                                    harmonization = "absoluteChanges")
  )
  expect_true(any(grepl("capping fertilizer.*max: 2050.*removed: 85 Tg", conditions$conditions)))
  expect_false(any(grepl("Check failed.*Fertilizer application", conditions$conditions)))
  expect_equal(as.vector(result$x[, 2025, "fertilizer"]), 1200)
})

test_that("clusters with zero harvest area get no bioh for absoluteChanges", {
  # identical to the first test, except reg.one loses its harmonized harvest
  # area after 2020 while keeping positive bioh: under absoluteChanges the
  # regional cover target is distributed over the clusters (weight:
  # recalculated bioh), so the weightless reg.one clusters get nothing and the
  # whole target of the merged region lands on reg.two, the only cluster with
  # harvest area
  xInput <- new.magpie(c("reg.one", "reg.two"), years = c(2020, 2025, 2030), names = nonlandItems, fill = 0)
  xInput["reg.one", 2020, ] <- c(2000, 1500, 1, 1, 3, 1, 400)
  xInput["reg.one", 2025, ] <- c(500, 1600, 1, 1, 2, 2, 500)
  xInput["reg.one", 2030, ] <- c(500, 1600, 1, 1, 2, 2, 450)
  xInput["reg.two", 2020, ] <- c(1000, 1000, 1, 1, 1, 1, 500)
  xInput["reg.two", 2025, ] <- c(1200, 1000, 1, 1, 1, 1, 600)
  xInput["reg.two", 2030, ] <- c(1200, 1000, 1, 1, 1, 1, 550)
  attr(xInput, "geometry") <- "point"
  attr(xInput, "crs") <- "EPSG:4326"
  getSets(xInput) <- c("region", "id", "year", "category", "data")

  xTarget <- new.magpie(c("reg.one", "reg.two"), years = c(2010, 2020), names = nonlandItems, fill = 0)
  xTarget["reg.one", 2010, ] <- c(1000, 1500, 1, 1, 2, 2, 500)
  xTarget["reg.one", 2020, ] <- c(1000, 1500, 1, 1, 2, 2, 500)
  xTarget["reg.two", 2010, ] <- c(1000, 1000, 1, 1, 1, 1, 400)
  xTarget["reg.two", 2020, ] <- c(1000, 1000, 1, 1, 1, 1, 400)
  getSets(xTarget) <- c("region", "id", "year", "category", "data")

  landTarget <- new.magpie(c("reg.one", "reg.two"), years = c(2010, 2020),
                           names = c("c3ann", "pastr"), fill = 100)
  landHarmonized <- new.magpie(c("reg.one", "reg.two"), years = c(2010, 2020, 2025, 2030),
                               names = c("c3ann", "pastr"), fill = 100)
  landHarmonized["reg.two", 2025, "c3ann"] <- 0

  harvestArea <- new.magpie(c("reg.one", "reg.two"), years = c(2010, 2020, 2025, 2030),
                            names = c("wood_harvest_area.primf", "wood_harvest_area.secmf"), fill = 1)
  harvestArea["reg.one", c(2025, 2030), ] <- 0
  getSets(harvestArea) <- c("region", "id", "year", "category", "data")

  local_mocked_bindings(
    calcOutput = function(name, ...) {
      switch(name,
             NonlandInputRecategorized = xInput,
             NonlandTargetExtrapolated = xTarget,
             LandTargetExtrapolated = landTarget,
             LandHarmonized = landHarmonized,
             LandInputRecategorized = landHarmonized,
             WoodHarvestAreaHarmonized = harvestArea,
             stop("unexpected calcOutput call for \"", name, "\""))
    }
  )

  conditions <- captureConditions(
    result <- calcNonlandHarmonized(input = "magpie", target = "luh3",
                                    harmonizationPeriod = c(2020, 2020),
                                    harmonization = "absoluteChanges")
  )
  # no redistribution happens for absoluteChanges, the allocation gives the
  # weightless clusters zero by construction, no bioh check fails and only the
  # fertilizer cap of the unchanged fixture is noted
  expect_false(any(grepl("Check failed.*bioh", conditions$conditions)))
  expect_true(any(grepl("capping fertilizer", conditions$conditions)))
  x <- result$x

  # the weightless clusters end up exactly at zero
  expect_equal(as.vector(x["reg.one", c(2025, 2030), paste0("bioh.", c("primf", "secmf"))]),
               rep(0, 4))

  # reg.two gets the whole parallel target of the merged region (dots
  # read as cell separators merge the cells into one region totalling
  # 4500 + (4300 - 5500) = 3300) on the only weight left, its own
  # recalculated 1200/1000 split, so 3300 * c(1200, 1000) / 2200
  expect_equal(as.vector(x["reg.two", 2025, c("bioh.primf", "bioh.secmf")]),
               c(1200, 1000) * 3300 / 2200)
  expect_equal(as.vector(x["reg.two", 2030, c("bioh.primf", "bioh.secmf")]),
               c(1200, 1000) * 3300 / 2200)

  # global totals equal the regional rescaled parallel total 4500 - 1200
  expect_equal(as.numeric(dimSums(x[, 2025, "bioh"], c(1, 2, 3))), 4500 - 1200)
  expect_equal(as.numeric(dimSums(x[, 2030, "bioh"], c(1, 2, 3))), 4500 - 1200)

  # everything besides bioh and the harvest area stays as in the first test
  expect_equal(as.vector(x["reg.one", 2025, "fertilizer"]), 1200)
  expect_equal(as.vector(x["reg.two", 2025, "fertilizer"]), 0)
  expect_equal(as.vector(x["reg.one", 2030, "fertilizer"]), 4500 - 3500 * .weight(100))
  expect_equal(as.vector(x["reg.two", 2030, "fertilizer"]), 5500 - 4600 * .weight(100))
  expect_equal(as.vector(x["reg.one", 2025, c("harvest_weight_type.roundwood",
                                              "harvest_weight_type.fuelwood")]), c(1, 3))
  expect_equal(as.vector(x["reg.one", 2025, "wood_harvest_area.primf"]), 0)
  expect_true(max(abs(x[, c(2010, 2020), ] - xTarget[, c(2010, 2020), ])) < 10^-5)
  expect_true(all(is.finite(x)))
  expect_true(all(x >= 0))
})

test_that("absoluteChanges keeps regional and global bioh totals parallel to growing input", {
  # regone.1's input bioh grows while land and harvest area stay flat: nothing
  # is clamped, so every region's bioh total equals its target total of the
  # harmonization year plus its own input delta, also globally
  cells <- c("regone.1", "regone.2", "regtwo.1")

  xInput <- new.magpie(cells, years = c(2020, 2025), names = nonlandItems, fill = 0)
  xInput[, , c("bioh.primf", "bioh.secmf")] <- 1000
  xInput["regone.1", 2025, c("bioh.primf", "bioh.secmf")] <- c(1500, 1200)
  xInput[, , c("wood_harvest_area.primf", "wood_harvest_area.secmf")] <- 1
  xInput[, , c("harvest_weight_type.roundwood", "harvest_weight_type.fuelwood")] <- 1
  xInput[, , "fertilizer.c3ann"] <- 100
  attr(xInput, "geometry") <- "point"
  attr(xInput, "crs") <- "EPSG:4326"
  getSets(xInput) <- c("region", "id", "year", "category", "data")

  xTarget <- new.magpie(cells, years = c(2010, 2020), names = nonlandItems, fill = 0)
  xTarget[, , c("bioh.primf", "bioh.secmf")] <- 1000
  xTarget[, , c("wood_harvest_area.primf", "wood_harvest_area.secmf")] <- 1
  xTarget[, , c("harvest_weight_type.roundwood", "harvest_weight_type.fuelwood")] <- 1
  xTarget[, , "fertilizer.c3ann"] <- 100
  getSets(xTarget) <- c("region", "id", "year", "category", "data")

  landTarget <- new.magpie(cells, years = c(2010, 2020), names = "c3ann", fill = 100)
  landHarmonized <- new.magpie(cells, years = c(2010, 2020, 2025), names = "c3ann", fill = 100)

  harvestArea <- new.magpie(cells, years = c(2010, 2020, 2025),
                            names = c("wood_harvest_area.primf", "wood_harvest_area.secmf"), fill = 1)
  getSets(harvestArea) <- c("region", "id", "year", "category", "data")

  local_mocked_bindings(
    calcOutput = function(name, ...) {
      switch(name,
             NonlandInputRecategorized = xInput,
             NonlandTargetExtrapolated = xTarget,
             LandTargetExtrapolated = landTarget,
             LandHarmonized = landHarmonized,
             LandInputRecategorized = landHarmonized,
             WoodHarvestAreaHarmonized = harvestArea,
             stop("unexpected calcOutput call for \"", name, "\""))
    }
  )

  conditions <- captureConditions(
    result <- calcNonlandHarmonized(input = "magpie", target = "luh3",
                                    harmonizationPeriod = c(2020, 2020),
                                    harmonization = "absoluteChanges")
  )
  expect_false(any(grepl("Check failed.*bioh", conditions$conditions)))
  x <- result$x

  # regone: target 4000 + delta 700, regtwo: target 2000 + delta 0
  biohRegion <- dimSums(x[, 2025, "bioh"], c(1.2, 3))
  expect_equal(as.vector(biohRegion["regone", , ]), 4000 + 700)
  expect_equal(as.vector(biohRegion["regtwo", , ]), 2000)
  expect_equal(as.numeric(dimSums(x[, 2025, "bioh"], c(1, 2, 3))), 6000 + 700)

  # with parallelism already holding per cell, the cells keep their values
  expect_equal(as.vector(x["regone.1", 2025, c("bioh.primf", "bioh.secmf")]), c(1500, 1200))
  expect_equal(as.vector(x["regone.2", 2025, c("bioh.primf", "bioh.secmf")]), c(1000, 1000))

  # before and in the harmonization year the target is still reproduced exactly
  expect_true(max(abs(x[, c(2010, 2020), ] - xTarget[, c(2010, 2020), ])) < 10^-5)
})

test_that("absoluteChanges compensates clamped bioh within the region", {
  # regone.1's input bioh collapses far below the target, clamping its primf to
  # zero: the region's parallel target 4000 - 2500 + 500 = 2000 is
  # allocated onto the recalculated bioh (primf floored to the smallest positive
  # rate 500), so both cells share it proportional to their recalculated
  # 1000 and 2500, the other cell compensating for the difference
  cells <- c("regone.1", "regone.2", "regtwo.1")

  xInput <- new.magpie(cells, years = c(2020, 2025), names = nonlandItems, fill = 0)
  xInput[, , c("bioh.primf", "bioh.secmf")] <- 1000
  xInput["regone.1", 2020, c("bioh.primf", "bioh.secmf")] <- c(3000, 1000)
  xInput["regone.1", 2025, c("bioh.primf", "bioh.secmf")] <- c(1000, 500)
  xInput["regone.2", 2025, "bioh.primf"] <- 1500
  xInput[, , c("wood_harvest_area.primf", "wood_harvest_area.secmf")] <- 1
  xInput[, , c("harvest_weight_type.roundwood", "harvest_weight_type.fuelwood")] <- 1
  xInput[, , "fertilizer.c3ann"] <- 100
  attr(xInput, "geometry") <- "point"
  attr(xInput, "crs") <- "EPSG:4326"
  getSets(xInput) <- c("region", "id", "year", "category", "data")

  xTarget <- new.magpie(cells, years = c(2010, 2020), names = nonlandItems, fill = 0)
  xTarget[, , c("bioh.primf", "bioh.secmf")] <- 1000
  xTarget[, , c("wood_harvest_area.primf", "wood_harvest_area.secmf")] <- 1
  xTarget[, , c("harvest_weight_type.roundwood", "harvest_weight_type.fuelwood")] <- 1
  xTarget[, , "fertilizer.c3ann"] <- 100
  getSets(xTarget) <- c("region", "id", "year", "category", "data")

  landTarget <- new.magpie(cells, years = c(2010, 2020), names = "c3ann", fill = 100)
  landHarmonized <- new.magpie(cells, years = c(2010, 2020, 2025), names = "c3ann", fill = 100)

  harvestArea <- new.magpie(cells, years = c(2010, 2020, 2025),
                            names = c("wood_harvest_area.primf", "wood_harvest_area.secmf"), fill = 1)
  getSets(harvestArea) <- c("region", "id", "year", "category", "data")

  local_mocked_bindings(
    calcOutput = function(name, ...) {
      switch(name,
             NonlandInputRecategorized = xInput,
             NonlandTargetExtrapolated = xTarget,
             LandTargetExtrapolated = landTarget,
             LandHarmonized = landHarmonized,
             LandInputRecategorized = landHarmonized,
             WoodHarvestAreaHarmonized = harvestArea,
             stop("unexpected calcOutput call for \"", name, "\""))
    }
  )

  conditions <- captureConditions(
    result <- calcNonlandHarmonized(input = "magpie", target = "luh3",
                                    harmonizationPeriod = c(2020, 2020),
                                    harmonization = "absoluteChanges")
  )
  expect_false(any(grepl("Check failed.*bioh", conditions$conditions)))
  x <- result$x

  biohRegion <- dimSums(x[, 2025, "bioh"], c(1.2, 3))
  expect_equal(as.vector(biohRegion["regone", , ]), 4000 - 2500 + 500)
  expect_equal(as.vector(biohRegion["regtwo", , ]), 2000)
  expect_equal(as.numeric(dimSums(x[, 2025, "bioh"], c(1, 2, 3))), 2000 + 2000)

  # both cells of regone share the target 2000 proportional to their
  # recalculated weights, regone.1 on its floored 500/500, regone.2 on 1500/1000
  expect_equal(as.vector(x["regone.1", 2025, c("bioh.primf", "bioh.secmf")]),
               2000 * c(500, 500) / 3500)
  expect_equal(as.vector(x["regone.2", 2025, c("bioh.primf", "bioh.secmf")]),
               2000 * c(1500, 1000) / 3500)
  expect_equal(as.vector(x["regtwo.1", 2025, c("bioh.primf", "bioh.secmf")]), c(1000, 1000))

  # before and in the harmonization year the target is still reproduced exactly
  expect_true(max(abs(x[, c(2010, 2020), ] - xTarget[, c(2010, 2020), ])) < 10^-5)
})

test_that("absoluteChanges allocates regional bioh proportional to recalculated bioh", {
  # within a region-cover the bioh of the clusters is exactly proportional to
  # biohCalculated (harmonized kg C per Mha times harmonized harvest area):
  # regone.1 recalculates to 2 x 7200, regone.2 to 2 x 1200 and regone.3 to
  # zero, so of the region target 9200 regone.1 holds 6/7, regone.2 1/7
  # and the capacity-less regone.3 exactly nothing, the ratio of the receiving
  # clusters being their recalculated ratio 6:1
  cells <- c("regone.1", "regone.2", "regone.3")

  xInput <- new.magpie(cells, years = c(2020, 2025), names = nonlandItems, fill = 0)
  xInput["regone.1", , c("bioh.primf", "bioh.secmf")] <- 2000
  xInput["regone.1", 2025, c("bioh.primf", "bioh.secmf")] <- 2400
  xInput["regone.2", , c("bioh.primf", "bioh.secmf")] <- 1000
  xInput["regone.2", 2025, c("bioh.primf", "bioh.secmf")] <- 1200
  xInput["regone.3", , c("bioh.primf", "bioh.secmf")] <- 1000
  xInput[, , c("wood_harvest_area.primf", "wood_harvest_area.secmf")] <- 1
  xInput[, , c("harvest_weight_type.roundwood", "harvest_weight_type.fuelwood")] <- 1
  xInput[, , "fertilizer.c3ann"] <- 100
  attr(xInput, "geometry") <- "point"
  attr(xInput, "crs") <- "EPSG:4326"
  getSets(xInput) <- c("region", "id", "year", "category", "data")

  xTarget <- new.magpie(cells, years = c(2010, 2020), names = nonlandItems, fill = 0)
  xTarget["regone.1", , c("bioh.primf", "bioh.secmf")] <- 2000
  xTarget["regone.2", , c("bioh.primf", "bioh.secmf")] <- 1000
  xTarget["regone.3", , c("bioh.primf", "bioh.secmf")] <- 1000
  xTarget[, , c("wood_harvest_area.primf", "wood_harvest_area.secmf")] <- 1
  xTarget[, , c("harvest_weight_type.roundwood", "harvest_weight_type.fuelwood")] <- 1
  xTarget[, , "fertilizer.c3ann"] <- 100
  getSets(xTarget) <- c("region", "id", "year", "category", "data")

  landTarget <- new.magpie(cells, years = c(2010, 2020), names = "c3ann", fill = 100)
  landHarmonized <- new.magpie(cells, years = c(2010, 2020, 2025), names = "c3ann", fill = 100)

  # the harmonized harvest area of regone.1 is tripled, regone.3 loses all of
  # its harvest area, so the recalculated bioh weights are 14400, 2400 and 0
  harvestArea <- new.magpie(cells, years = c(2010, 2020, 2025),
                            names = c("wood_harvest_area.primf", "wood_harvest_area.secmf"), fill = 1)
  harvestArea["regone.1", 2025, ] <- 3
  harvestArea["regone.3", 2025, ] <- 0
  getSets(harvestArea) <- c("region", "id", "year", "category", "data")

  local_mocked_bindings(
    calcOutput = function(name, ...) {
      switch(name,
             NonlandInputRecategorized = xInput,
             NonlandTargetExtrapolated = xTarget,
             LandTargetExtrapolated = landTarget,
             LandHarmonized = landHarmonized,
             LandInputRecategorized = landHarmonized,
             WoodHarvestAreaHarmonized = harvestArea,
             stop("unexpected calcOutput call for \"", name, "\""))
    }
  )

  conditions <- captureConditions(
    result <- calcNonlandHarmonized(input = "magpie", target = "luh3",
                                    harmonizationPeriod = c(2020, 2020),
                                    harmonization = "absoluteChanges")
  )
  expect_false(any(grepl("Check failed", conditions$conditions)))
  x <- result$x

  # the region target 8000 + (9200 - 8000) = 9200 is allocated onto the
  # recalculated 14400 : 2400 : 0, so regone.1 and regone.2 hold 6/7 and 1/7
  # of it, split onto their items by their recalculated item weights
  expect_equal(as.vector(x["regone.1", 2025, c("bioh.primf", "bioh.secmf")]),
               rep(9200 * 7200 / 16800, 2))
  expect_equal(as.vector(x["regone.2", 2025, c("bioh.primf", "bioh.secmf")]),
               rep(9200 * 1200 / 16800, 2))
  expect_equal(as.vector(x["regone.3", 2025, c("bioh.primf", "bioh.secmf")]), c(0, 0))
  expect_equal(as.numeric(sum(x["regone.1", 2025, c("bioh.primf", "bioh.secmf")]) /
                            sum(x["regone.2", 2025, c("bioh.primf", "bioh.secmf")])), 6)
  expect_equal(as.numeric(dimSums(x[, 2025, "bioh"], c(1, 2, 3))), 9200)

  # before and in the harmonization year the target is still reproduced exactly
  expect_true(max(abs(x[, c(2010, 2020), ] - xTarget[, c(2010, 2020), ])) < 10^-5)
})

test_that("absoluteChanges leaves stranded bioh unallocated when no global room is left, failing both checks", {
  # regone.1 keeps positive input bioh but loses all its harvest area after 2020
  # and has no receiver in its region: its parallel target of 2500 - 1400
  # = 1100 kg C yr-1 finds no global room, because regtwo.1's own share of
  # 2000 already fills its recalculated weight, so the stranded 1100 stays
  # unallocated and the regional and global checks fail by design
  xInput <- new.magpie(c("regone.1", "regtwo.1"), years = c(2020, 2025, 2030), names = nonlandItems, fill = 0)
  xInput["regone.1", 2020, c("bioh.primf", "bioh.secmf")] <- c(2000, 1500)
  xInput["regone.1", c(2025, 2030), "bioh.primf"] <- 500
  xInput["regone.1", c(2025, 2030), "bioh.secmf"] <- 1600
  xInput["regtwo.1", , "bioh.primf"] <- 1000
  xInput["regtwo.1", , "bioh.secmf"] <- 1000
  xInput[, , c("wood_harvest_area.primf", "wood_harvest_area.secmf")] <- 1
  xInput[, , c("harvest_weight_type.roundwood", "harvest_weight_type.fuelwood")] <- 1
  xInput[, , "fertilizer.c3ann"] <- 100
  attr(xInput, "geometry") <- "point"
  attr(xInput, "crs") <- "EPSG:4326"
  getSets(xInput) <- c("region", "id", "year", "category", "data")

  xTarget <- new.magpie(c("regone.1", "regtwo.1"), years = c(2010, 2020), names = nonlandItems, fill = 0)
  xTarget["regone.1", , "bioh.primf"] <- 1000
  xTarget["regone.1", , "bioh.secmf"] <- 1500
  xTarget["regtwo.1", , "bioh.primf"] <- 1000
  xTarget["regtwo.1", , "bioh.secmf"] <- 1000
  xTarget[, , c("wood_harvest_area.primf", "wood_harvest_area.secmf")] <- 1
  xTarget[, , c("harvest_weight_type.roundwood", "harvest_weight_type.fuelwood")] <- 1
  xTarget[, , "fertilizer.c3ann"] <- 100
  getSets(xTarget) <- c("region", "id", "year", "category", "data")

  landTarget <- new.magpie(c("regone.1", "regtwo.1"), years = c(2010, 2020), names = "c3ann", fill = 100)
  landHarmonized <- new.magpie(c("regone.1", "regtwo.1"), years = c(2010, 2020, 2025, 2030),
                               names = "c3ann", fill = 100)

  harvestArea <- new.magpie(c("regone.1", "regtwo.1"), years = c(2010, 2020, 2025, 2030),
                            names = c("wood_harvest_area.primf", "wood_harvest_area.secmf"), fill = 1)
  harvestArea["regone.1", c(2025, 2030), ] <- 0
  getSets(harvestArea) <- c("region", "id", "year", "category", "data")

  local_mocked_bindings(
    calcOutput = function(name, ...) {
      switch(name,
             NonlandInputRecategorized = xInput,
             NonlandTargetExtrapolated = xTarget,
             LandTargetExtrapolated = landTarget,
             LandHarmonized = landHarmonized,
             LandInputRecategorized = landHarmonized,
             WoodHarvestAreaHarmonized = harvestArea,
             stop("unexpected calcOutput call for \"", name, "\""))
    }
  )

  conditions <- captureConditions(
    result <- calcNonlandHarmonized(input = "magpie", target = "luh3",
                                    harmonizationPeriod = c(2020, 2020),
                                    harmonization = "absoluteChanges")
  )
  expect_true(any(grepl("Check failed.*Regional forest bioh totals are parallel", conditions$conditions)))
  expect_true(any(grepl("Check failed.*Global bioh totals are parallel", conditions$conditions)))
  x <- result$x

  # regone.1 gets nothing, regtwo.1 receives only its own 2000, the stranded
  # 1100 finds no remaining room and is lost
  biohRegion <- dimSums(x[, c(2025, 2030), "bioh"], c(1.2, 3))
  expect_equal(as.numeric(biohRegion["regone", , ]), rep(0, 2))
  expect_equal(as.numeric(biohRegion["regtwo", , ]), rep(2000, 2))
  expect_equal(as.numeric(dimSums(x[, 2025, "bioh"], c(1, 2, 3))), 2000)
  expect_equal(as.numeric(dimSums(x[, 2030, "bioh"], c(1, 2, 3))), 2000)
})

test_that("absoluteChanges keeps regional forest and other land cover totals of bioh parallel to the input", {
  # bioh item covers: forest = primf, secmf, other = secnf. regone.1 grows its
  # forest bioh while its other land bioh collapses from 500 to 1 far below its
  # target anchor of 300, so the raw absolute change clamps to zero inside one
  # cover. The per-cell renormalization onto kg C per Mha times harvest area
  # then re-splits the cell totals between the covers, which the final
  # cover-granular rescale must undo, keeping each region's cover total at its
  # floored target total plus regional input cover delta
  cells <- c("regone.1", "regone.2", "regtwo.1")
  coverItems <- c("bioh.primf", "bioh.secmf", "bioh.secnf")
  items <- c(nonlandItems, "bioh.secnf", "wood_harvest_area.secnf")

  xInput <- new.magpie(cells, years = c(2020, 2025), names = items, fill = 0)
  xInput[, , c("bioh.primf", "bioh.secmf")] <- 1000
  xInput["regone.1", , "bioh.secnf"] <- 500
  xInput["regone.1", 2025, "bioh.secnf"] <- 1
  xInput["regone.1", 2025, "bioh.secmf"] <- 3000
  xInput["regone.2", , "bioh.secnf"] <- 100
  xInput["regone.2", 2025, "bioh.secnf"] <- 300
  xInput["regtwo.1", , "bioh.secnf"] <- 100
  xInput[, , c("wood_harvest_area.primf", "wood_harvest_area.secmf",
               "wood_harvest_area.secnf")] <- 1
  xInput[, , c("harvest_weight_type.roundwood", "harvest_weight_type.fuelwood")] <- 1
  xInput[, , "fertilizer.c3ann"] <- 100
  attr(xInput, "geometry") <- "point"
  attr(xInput, "crs") <- "EPSG:4326"
  getSets(xInput) <- c("region", "id", "year", "category", "data")

  xTarget <- new.magpie(cells, years = c(2010, 2020), names = items, fill = 0)
  xTarget[, , c("bioh.primf", "bioh.secmf")] <- 1000
  xTarget["regone.1", , "bioh.secnf"] <- 300
  xTarget["regone.2", , "bioh.secnf"] <- 100
  xTarget["regtwo.1", , "bioh.secnf"] <- 100
  xTarget[, , c("wood_harvest_area.primf", "wood_harvest_area.secmf",
                "wood_harvest_area.secnf")] <- 1
  xTarget[, , c("harvest_weight_type.roundwood", "harvest_weight_type.fuelwood")] <- 1
  xTarget[, , "fertilizer.c3ann"] <- 100
  getSets(xTarget) <- c("region", "id", "year", "category", "data")

  landTarget <- new.magpie(cells, years = c(2010, 2020), names = "c3ann", fill = 100)
  landHarmonized <- new.magpie(cells, years = c(2010, 2020, 2025), names = "c3ann", fill = 100)

  # both covers keep 1 Mha yr-1 of harvest area everywhere
  harvestArea <- new.magpie(cells, years = c(2010, 2020, 2025),
                            names = c("wood_harvest_area.primf", "wood_harvest_area.secmf",
                                      "wood_harvest_area.secnf"), fill = 1)
  getSets(harvestArea) <- c("region", "id", "year", "category", "data")

  local_mocked_bindings(
    calcOutput = function(name, ...) {
      switch(name,
             NonlandInputRecategorized = xInput,
             NonlandTargetExtrapolated = xTarget,
             LandTargetExtrapolated = landTarget,
             LandHarmonized = landHarmonized,
             LandInputRecategorized = landHarmonized,
             WoodHarvestAreaHarmonized = harvestArea,
             stop("unexpected calcOutput call for \"", name, "\""))
    }
  )

  conditions <- captureConditions(
    result <- calcNonlandHarmonized(input = "magpie", target = "luh3",
                                    harmonizationPeriod = c(2020, 2020),
                                    harmonization = "absoluteChanges")
  )
  expect_false(any(grepl("Check failed", conditions$conditions)))
  x <- result$x

  # floored target cover totals plus regional input cover deltas: forest 4000 +
  # 2000 = 6000 in regone and 2000 in regtwo, other land 400 - 299 = 101 in
  # regone and 100 in regtwo, also globally
  forest <- dimSums(x[, 2025, c("bioh.primf", "bioh.secmf")], c(1.2, 3))
  other <- dimSums(x[, 2025, "bioh.secnf"], c(1.2, 3))
  expect_equal(as.vector(forest["regone", , ]), 6000, tolerance = 10^-6)
  expect_equal(as.vector(forest["regtwo", , ]), 2000, tolerance = 10^-6)
  expect_equal(as.vector(other["regone", , ]), 101, tolerance = 10^-6)
  expect_equal(as.vector(other["regtwo", , ]), 100, tolerance = 10^-6)
  expect_equal(as.vector(dimSums(forest, 1)[, 2025, ]), 8000, tolerance = 10^-6)
  expect_equal(as.vector(dimSums(other, 1)[, 2025, ]), 201, tolerance = 10^-6)

  # before and in the harmonization year the target is still reproduced exactly
  expect_true(max(abs(x[, c(2010, 2020), coverItems] - xTarget[, c(2010, 2020), coverItems])) < 10^-5)
})

test_that("absoluteChanges allocates the global other land cover target first when a regional one is negative", {
  # regone's input other land bioh collapses from 300 to 1 while its target
  # anchor in the harmonization year is only 100, so its un-floored other land
  # target turns negative while regtwo grows: flooring the regional
  # targets per region would drop regone's negative delta and lift the
  # global other land total above the raw global target, so the global
  # first allocation gives regone nothing and scales regtwo down to keep the
  # global cover total exactly parallel to the un-floored target
  cells <- c("regone.1", "regtwo.1")
  coverItems <- c("bioh.primf", "bioh.secmf", "bioh.secnf")
  items <- c(nonlandItems, "bioh.secnf", "wood_harvest_area.secnf")

  # the forest bioh stays flat at its target anchor in both regions
  xInput <- new.magpie(cells, years = c(2020, 2025, 2030), names = items, fill = 0)
  xInput[, , c("bioh.primf", "bioh.secmf")] <- 1000
  xInput["regone.1", , "bioh.secnf"] <- c(300, 1, 1)
  xInput["regtwo.1", , "bioh.secnf"] <- c(100, 400, 600)
  xInput[, , c("wood_harvest_area.primf", "wood_harvest_area.secmf",
               "wood_harvest_area.secnf")] <- 1
  xInput[, , c("harvest_weight_type.roundwood", "harvest_weight_type.fuelwood")] <- 1
  xInput[, , "fertilizer.c3ann"] <- 100
  attr(xInput, "geometry") <- "point"
  attr(xInput, "crs") <- "EPSG:4326"
  getSets(xInput) <- c("region", "id", "year", "category", "data")

  xTarget <- new.magpie(cells, years = c(2010, 2020), names = items, fill = 0)
  xTarget[, , c("bioh.primf", "bioh.secmf")] <- 1000
  xTarget["regone.1", , "bioh.secnf"] <- 100
  xTarget["regtwo.1", , "bioh.secnf"] <- 100
  xTarget[, , c("wood_harvest_area.primf", "wood_harvest_area.secmf",
                "wood_harvest_area.secnf")] <- 1
  xTarget[, , c("harvest_weight_type.roundwood", "harvest_weight_type.fuelwood")] <- 1
  xTarget[, , "fertilizer.c3ann"] <- 100
  getSets(xTarget) <- c("region", "id", "year", "category", "data")

  landTarget <- new.magpie(cells, years = c(2010, 2020), names = "c3ann", fill = 100)
  landHarmonized <- new.magpie(cells, years = c(2010, 2020, 2025, 2030), names = "c3ann", fill = 100)

  # both covers keep 1 Mha yr-1 of harvest area everywhere
  harvestArea <- new.magpie(cells, years = c(2010, 2020, 2025, 2030),
                            names = c("wood_harvest_area.primf", "wood_harvest_area.secmf",
                                      "wood_harvest_area.secnf"), fill = 1)
  getSets(harvestArea) <- c("region", "id", "year", "category", "data")

  local_mocked_bindings(
    calcOutput = function(name, ...) {
      switch(name,
             NonlandInputRecategorized = xInput,
             NonlandTargetExtrapolated = xTarget,
             LandTargetExtrapolated = landTarget,
             LandHarmonized = landHarmonized,
             LandInputRecategorized = landHarmonized,
             WoodHarvestAreaHarmonized = harvestArea,
             stop("unexpected calcOutput call for \"", name, "\""))
    }
  )

  conditions <- captureConditions(
    result <- calcNonlandHarmonized(input = "magpie", target = "luh3",
                                    harmonizationPeriod = c(2020, 2020),
                                    harmonization = "absoluteChanges")
  )
  expect_false(any(grepl("Check failed", conditions$conditions)))
  x <- result$x

  # the un-floored other land targets are regone 100 - 299 = -199 in both
  # future years and regtwo 400 in 2025 and 600 in 2030, giving the raw global
  # targets 201 and 401
  other <- dimSums(x[, c(2025, 2030), "bioh.secnf"], c(1.2, 3))

  # the global other land total equals the un-floored raw global target
  expect_equal(as.vector(dimSums(other, 1)[, 2025, ]), 201, tolerance = 10^-9)
  expect_equal(as.vector(dimSums(other, 1)[, 2030, ]), 401, tolerance = 10^-9)

  # the loss-making region gets nothing of the cover
  expect_equal(as.vector(other["regone", 2025, ]), 0)
  expect_equal(as.vector(other["regone", 2030, ]), 0)

  # the growing region carries the whole global target, scaled below its own
  expect_equal(as.vector(other["regtwo", 2025, ]), 201, tolerance = 10^-9)
  expect_equal(as.vector(other["regtwo", 2030, ]), 401, tolerance = 10^-9)

  # the forest cover with its unharmed targets stays exactly the same
  forest <- dimSums(x[, c(2025, 2030), c("bioh.primf", "bioh.secmf")], c(1.2, 3))
  expect_equal(as.vector(forest["regone", 2025, ]), 2000, tolerance = 10^-9)
  expect_equal(as.vector(forest["regtwo", 2030, ]), 2000, tolerance = 10^-9)
  expect_equal(as.vector(dimSums(forest, 1)[, 2025, ]), 4000, tolerance = 10^-9)
  expect_equal(as.vector(dimSums(forest, 1)[, 2030, ]), 4000, tolerance = 10^-9)

  # before and in the harmonization year the target is still reproduced exactly
  expect_true(max(abs(x[, c(2010, 2020), coverItems] - xTarget[, c(2010, 2020), coverItems])) < 10^-5)
  expect_true(min(x) >= 0)
})

test_that("absoluteChanges compensates a negative global other land cover target with the forest cover", {
  # both regions' input other land bioh collapses far below their target anchors
  # so the global other land target turns negative while the flat global
  # forest target outweighs the loss: the floored other land total must be
  # compensated for by the forest cover so the global total over all covers stays
  # parallel to the input and the positive forest regions are uniformly scaled
  # by the balancing factor 3702 / 4000
  cells <- c("regone.1", "regtwo.1")
  coverItems <- c("bioh.primf", "bioh.secmf", "bioh.secnf")
  items <- c(nonlandItems, "bioh.secnf", "wood_harvest_area.secnf")

  # the forest bioh stays flat at its target anchor in both regions
  xInput <- new.magpie(cells, years = c(2020, 2025, 2030), names = items, fill = 0)
  xInput[, , c("bioh.primf", "bioh.secmf")] <- 1000
  xInput["regone.1", , "bioh.secnf"] <- c(300, 1, 1)
  xInput["regtwo.1", , "bioh.secnf"] <- c(200, 1, 1)
  xInput[, , c("wood_harvest_area.primf", "wood_harvest_area.secmf",
               "wood_harvest_area.secnf")] <- 1
  xInput[, , c("harvest_weight_type.roundwood", "harvest_weight_type.fuelwood")] <- 1
  xInput[, , "fertilizer.c3ann"] <- 100
  attr(xInput, "geometry") <- "point"
  attr(xInput, "crs") <- "EPSG:4326"
  getSets(xInput) <- c("region", "id", "year", "category", "data")

  xTarget <- new.magpie(cells, years = c(2010, 2020), names = items, fill = 0)
  xTarget[, , c("bioh.primf", "bioh.secmf")] <- 1000
  xTarget["regone.1", , "bioh.secnf"] <- 100
  xTarget["regtwo.1", , "bioh.secnf"] <- 100
  xTarget[, , c("wood_harvest_area.primf", "wood_harvest_area.secmf",
                "wood_harvest_area.secnf")] <- 1
  xTarget[, , c("harvest_weight_type.roundwood", "harvest_weight_type.fuelwood")] <- 1
  xTarget[, , "fertilizer.c3ann"] <- 100
  getSets(xTarget) <- c("region", "id", "year", "category", "data")

  landTarget <- new.magpie(cells, years = c(2010, 2020), names = "c3ann", fill = 100)
  landHarmonized <- new.magpie(cells, years = c(2010, 2020, 2025, 2030), names = "c3ann", fill = 100)

  # both covers keep 1 Mha yr-1 of harvest area everywhere
  harvestArea <- new.magpie(cells, years = c(2010, 2020, 2025, 2030),
                            names = c("wood_harvest_area.primf", "wood_harvest_area.secmf",
                                      "wood_harvest_area.secnf"), fill = 1)
  getSets(harvestArea) <- c("region", "id", "year", "category", "data")

  local_mocked_bindings(
    calcOutput = function(name, ...) {
      switch(name,
             NonlandInputRecategorized = xInput,
             NonlandTargetExtrapolated = xTarget,
             LandTargetExtrapolated = landTarget,
             LandHarmonized = landHarmonized,
             LandInputRecategorized = landHarmonized,
             WoodHarvestAreaHarmonized = harvestArea,
             stop("unexpected calcOutput call for \"", name, "\""))
    }
  )

  conditions <- captureConditions(
    result <- calcNonlandHarmonized(input = "magpie", target = "luh3",
                                    harmonizationPeriod = c(2020, 2020),
                                    harmonization = "absoluteChanges")
  )
  expect_false(any(grepl("Check failed", conditions$conditions)))
  x <- result$x

  # the un-floored other land targets are regone 100 - 299 = -199 and
  # regtwo 100 - 199 = -99, giving the global targets -298 for other land
  # and 4000 for forest in both future years
  other <- dimSums(x[, c(2025, 2030), "bioh.secnf"], c(1.2, 3))
  forest <- dimSums(x[, c(2025, 2030), c("bioh.primf", "bioh.secmf")], c(1.2, 3))

  # the floored other land cover gives up its whole global total
  expect_equal(as.vector(dimSums(other, 1)[, 2025, ]), 0)
  expect_equal(as.vector(dimSums(other, 1)[, 2030, ]), 0)

  # the forest cover compensates for the loss: its global total is the summed
  # un-floored global target 4000 - 298, not its own global target
  expect_equal(as.vector(dimSums(forest, 1)[, 2025, ]), 3702, tolerance = 10^-6)
  expect_equal(as.vector(dimSums(forest, 1)[, 2030, ]), 3702, tolerance = 10^-6)

  # the global total over both covers equals the un-floored target 3702
  expect_equal(as.vector(dimSums(forest + other, 1)[, 2025, ]), 3702, tolerance = 10^-6)
  expect_equal(as.vector(dimSums(forest + other, 1)[, 2030, ]), 3702, tolerance = 10^-6)

  # both positive forest regions are scaled by the balancing factor 3702 / 4000
  expect_equal(as.vector(forest["regone", 2025, ]), 2000 * (3702 / 4000), tolerance = 10^-6)
  expect_equal(as.vector(forest["regtwo", 2025, ]), 2000 * (3702 / 4000), tolerance = 10^-6)
  expect_equal(as.vector(forest["regone", 2030, ]), 2000 * (3702 / 4000), tolerance = 10^-6)
  expect_equal(as.vector(forest["regtwo", 2030, ]), 2000 * (3702 / 4000), tolerance = 10^-6)

  # before and in the harmonization year the target is still reproduced exactly
  expect_true(max(abs(x[, c(2010, 2020), coverItems] - xTarget[, c(2010, 2020), coverItems])) < 10^-5)
  expect_true(min(x) >= 0)
})

test_that("absoluteChanges cross-cover balancing is a no-op without a negative global cover target", {
  # regone's other land target collapses below zero but regtwo's growth
  # keeps the global other land target positive: the balancing factor is
  # exactly 1 and both cover global totals stay parallel as before
  cells <- c("regone.1", "regtwo.1")
  coverItems <- c("bioh.primf", "bioh.secmf", "bioh.secnf")
  items <- c(nonlandItems, "bioh.secnf", "wood_harvest_area.secnf")

  xInput <- new.magpie(cells, years = c(2020, 2025, 2030), names = items, fill = 0)
  xInput[, , c("bioh.primf", "bioh.secmf")] <- 1000
  xInput["regone.1", , "bioh.secnf"] <- c(300, 1, 1)
  xInput["regtwo.1", , "bioh.secnf"] <- c(100, 500, 500)
  xInput[, , c("wood_harvest_area.primf", "wood_harvest_area.secmf",
               "wood_harvest_area.secnf")] <- 1
  xInput[, , c("harvest_weight_type.roundwood", "harvest_weight_type.fuelwood")] <- 1
  xInput[, , "fertilizer.c3ann"] <- 100
  attr(xInput, "geometry") <- "point"
  attr(xInput, "crs") <- "EPSG:4326"
  getSets(xInput) <- c("region", "id", "year", "category", "data")

  xTarget <- new.magpie(cells, years = c(2010, 2020), names = items, fill = 0)
  xTarget[, , c("bioh.primf", "bioh.secmf")] <- 1000
  xTarget["regone.1", , "bioh.secnf"] <- 100
  xTarget["regtwo.1", , "bioh.secnf"] <- 100
  xTarget[, , c("wood_harvest_area.primf", "wood_harvest_area.secmf",
                "wood_harvest_area.secnf")] <- 1
  xTarget[, , c("harvest_weight_type.roundwood", "harvest_weight_type.fuelwood")] <- 1
  xTarget[, , "fertilizer.c3ann"] <- 100
  getSets(xTarget) <- c("region", "id", "year", "category", "data")

  landTarget <- new.magpie(cells, years = c(2010, 2020), names = "c3ann", fill = 100)
  landHarmonized <- new.magpie(cells, years = c(2010, 2020, 2025, 2030), names = "c3ann", fill = 100)

  harvestArea <- new.magpie(cells, years = c(2010, 2020, 2025, 2030),
                            names = c("wood_harvest_area.primf", "wood_harvest_area.secmf",
                                      "wood_harvest_area.secnf"), fill = 1)
  getSets(harvestArea) <- c("region", "id", "year", "category", "data")

  local_mocked_bindings(
    calcOutput = function(name, ...) {
      switch(name,
             NonlandInputRecategorized = xInput,
             NonlandTargetExtrapolated = xTarget,
             LandTargetExtrapolated = landTarget,
             LandHarmonized = landHarmonized,
             LandInputRecategorized = landHarmonized,
             WoodHarvestAreaHarmonized = harvestArea,
             stop("unexpected calcOutput call for \"", name, "\""))
    }
  )

  conditions <- captureConditions(
    result <- calcNonlandHarmonized(input = "magpie", target = "luh3",
                                    harmonizationPeriod = c(2020, 2020),
                                    harmonization = "absoluteChanges")
  )
  expect_false(any(grepl("Check failed", conditions$conditions)))
  x <- result$x

  # the un-floored other land targets are regone -199 and regtwo 500, the
  # global targets 4000 for forest and 301 for other land, both positive
  other <- dimSums(x[, c(2025, 2030), "bioh.secnf"], c(1.2, 3))
  forest <- dimSums(x[, c(2025, 2030), c("bioh.primf", "bioh.secmf")], c(1.2, 3))

  # both cover global totals equal their own un-floored global targets
  expect_equal(as.vector(dimSums(forest, 1)[, 2025, ]), 4000, tolerance = 10^-6)
  expect_equal(as.vector(dimSums(forest, 1)[, 2030, ]), 4000, tolerance = 10^-6)
  expect_equal(as.vector(dimSums(other, 1)[, 2025, ]), 301, tolerance = 10^-6)
  expect_equal(as.vector(dimSums(other, 1)[, 2030, ]), 301, tolerance = 10^-6)

  # the loss-making region stays at zero, the growing region keeps its floored
  # and scaled total, both forest regions stay parallel
  expect_equal(as.vector(other["regone", 2025, ]), 0)
  expect_equal(as.vector(other["regtwo", 2025, ]), 301, tolerance = 10^-6)
  expect_equal(as.vector(forest["regone", 2025, ]), 2000, tolerance = 10^-6)
  expect_equal(as.vector(forest["regtwo", 2025, ]), 2000, tolerance = 10^-6)

  expect_true(max(abs(x[, c(2010, 2020), coverItems] - xTarget[, c(2010, 2020), coverItems])) < 10^-5)
  expect_true(min(x) >= 0)
})
