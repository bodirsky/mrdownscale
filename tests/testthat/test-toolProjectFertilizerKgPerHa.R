inputYears <- c(2015, 2020, 2025, 2030, 2035, 2040, 2045, 2050)

# input fertilizer in Tg yr-1 from rates in kg ha-1 yr-1 on the given cropland
.fertilizerTg <- function(cells, rates, mha = 10) {
  x <- new.magpie(cells, inputYears, "fertilizer.c3ann", fill = 0)
  for (cell in cells) {
    x[cell, , ] <- rates[[cell]] * mha * 10^-3
  }
  return(x)
}

.weight <- toolFertilizerReliabilityWeight

test_that("toolProjectFertilizerKgPerHa keeps the rate offset and fills input gaps", {
  cells <- c("regone.1", "regone.2", "regone.3", "regone.4")
  landInput <- new.magpie(cells, inputYears, "c3ann", fill = 10)
  # regone.1 has no input cropland in 2035 and 2040, regone.2 only from 2040 on,
  # regone.3 never, regone.4 not in the harmonization year
  landInput["regone.1", c(2035, 2040), ] <- 0
  landInput["regone.2", inputYears < 2040, ] <- 0
  landInput["regone.3", , ] <- 0
  landInput["regone.4", 2025, ] <- 0
  fertilizerInput <- .fertilizerTg(cells, list(regone.1 = c(100, 100, 100, 120, 0, 0, 150, 150),
                                               regone.2 = c(0, 0, 0, 0, 0, 60, 90, 90),
                                               regone.3 = rep(0, 8),
                                               regone.4 = c(50, 60, 0, 80, 80, 80, 80, 80)))

  fertilizerTarget <- new.magpie(cells, c(2015, 2025), "fertilizer.c3ann", fill = 0)
  fertilizerTarget["regone.1", , ] <- 90
  fertilizerTarget["regone.2", , ] <- 80
  fertilizerTarget["regone.3", , ] <- 70
  fertilizerTarget["regone.4", , ] <- c(100, 110)
  landTarget <- new.magpie(cells, c(2015, 2025), "c3ann", fill = 10)
  # the harmonized 5 Mha stays below the calibrated 10 Mha, so the area scale is
  # one and only the weight could change the offset
  landHarmonized <- new.magpie(cells, inputYears, "c3ann", fill = 5)

  x <- toolProjectFertilizerKgPerHa(fertilizerTarget, landTarget, fertilizerInput, landInput,
                                    landHarmonized, 2025)
  expect_equal(getYears(x, as.integer = TRUE), c(2030, 2035, 2040, 2045, 2050))
  expect_equal(getItems(x, 3), "fertilizer.c3ann")

  # offset 90 - 100, the gap 2035/2040 is interpolated between 120 and 150,
  # after the last year the input rate is held
  expect_equal(as.vector(x["regone.1", , ]), c(110, 120, 130, 140, 140))
  # offset 80 - 60 from the first input year 2040, before it the 2040 input
  # rate is held, giving the target rate
  expect_equal(as.vector(x["regone.2", , ]), c(80, 80, 80, 110, 110))
  # no input cropland in any year, the target rate is held
  expect_equal(as.vector(x["regone.3", , ]), rep(70, 5))
  # offset 100 - 50 from the most recent earlier year with cropland in both
  expect_equal(as.vector(x["regone.4", , ]), rep(130, 5))
})

test_that("toolProjectFertilizerKgPerHa uses the input rate without target cropland and clamps", {
  cells <- c("regone.1", "regone.2", "regone.3")
  landInput <- new.magpie(cells, inputYears, "c3ann", fill = 10)
  fertilizerInput <- .fertilizerTg(cells, list(regone.1 = c(100, 100, 100, 120, 140, 160, 180, 200),
                                               regone.2 = c(100, 100, 100, 80, 60, 40, 20, 0),
                                               regone.3 = rep(100, 8)))

  fertilizerTarget <- new.magpie(cells, 2025, "fertilizer.c3ann", fill = 50)
  landTarget <- new.magpie(cells, 2025, "c3ann", fill = 10)
  # regone.1 has no target cropland in the harmonization year
  landTarget["regone.1", , ] <- 0
  landHarmonized <- new.magpie(cells, inputYears, "c3ann", fill = 5)
  # regone.3 loses its harmonized cropland in 2040
  landHarmonized["regone.3", inputYears >= 2040, ] <- 0

  x <- toolProjectFertilizerKgPerHa(fertilizerTarget, landTarget, fertilizerInput, landInput,
                                    landHarmonized, 2025)
  expect_equal(as.vector(x["regone.1", , ]), c(120, 140, 160, 180, 200))
  # offset 50 - 100, negative rates are clamped at zero
  expect_equal(as.vector(x["regone.2", , ]), c(30, 10, 0, 0, 0))
  expect_equal(as.vector(x["regone.3", , ]), c(50, 50, 0, 0, 0))
})

test_that("toolProjectFertilizerKgPerHa discounts the offset only near the anchor", {
  cells <- c("regone.1", "regone.2")
  # calibrated areas of 1000 ha, the anchor, and of 10 kha, ten times the anchor,
  # on harmonized cropland of the same size so that only the weight scales them
  areas <- c(0.001, 0.01)
  landInput <- new.magpie(cells, inputYears, "c3ann", fill = 0)
  landHarmonized <- new.magpie(cells, inputYears, "c3ann", fill = 0)
  landTarget <- new.magpie(cells, 2025, "c3ann", fill = 0)
  fertilizerInput <- new.magpie(cells, inputYears, "fertilizer.c3ann", fill = 0)
  for (i in seq_along(cells)) {
    landInput[cells[i], , ] <- areas[i]
    landHarmonized[cells[i], , ] <- areas[i]
    landTarget[cells[i], , ] <- areas[i]
    fertilizerInput[cells[i], , ] <- 100 * areas[i] * 10^-3
  }
  # the target rate is 100 kg ha-1 yr-1 above the input rate of 100
  fertilizerTarget <- new.magpie(cells, 2025, "fertilizer.c3ann", fill = 200)

  x <- toolProjectFertilizerKgPerHa(fertilizerTarget, landTarget, fertilizerInput, landInput,
                                    landHarmonized, 2025)
  # the anchor keeps half of the offset
  expect_equal(as.vector(x["regone.1", , ]), rep(150, 5))
  # ten times the anchor keeps all of it, where the ratio form before it lost a tenth
  expect_equal(as.vector(x["regone.2", , ]), rep(200, 5), tolerance = 0.002)
})

test_that("toolProjectFertilizerKgPerHa fades the offset out with a thin calibration area", {
  cells <- c("regone.1", "regone.2", "regone.3")
  landInput <- new.magpie(cells, inputYears, "c3ann", fill = 10)
  # input cropland appears only from 2040 on, except in regone.2 where there is
  # none at all
  landInput[c("regone.1", "regone.3"), inputYears < 2040, ] <- 0
  landInput["regone.2", , ] <- 0
  fertilizerInput <- .fertilizerTg(cells, list(regone.1 = c(0, 0, 0, 0, 0, 9, 8, 7),
                                               regone.2 = rep(0, 8),
                                               regone.3 = c(0, 0, 0, 0, 0, 9, 8, 7)))

  # target rate 216 on an input rate of 9, so the offset would be 207
  fertilizerTarget <- new.magpie(cells, 2025, "fertilizer.c3ann", fill = 216)
  # 30 ha of target cropland in regone.1 and regone.2, 2000 ha in regone.3
  landTarget <- new.magpie(cells, 2025, "c3ann", fill = 0.00003)
  landTarget["regone.3", , ] <- 0.002
  # harmonized cropland of 500 ha, below the 2000 ha calibrated in regone.3, so
  # that only the weight scales its offset
  landHarmonized <- new.magpie(cells, inputYears, "c3ann", fill = 0.0005)

  x <- toolProjectFertilizerKgPerHa(fertilizerTarget, landTarget, fertilizerInput, landInput,
                                    landHarmonized, 2025)
  # the 30 ha calibration keeps its two percent of the offset, spread over the
  # harmonized 500 ha as the share of it its calibrated area covers
  expect_equal(as.vector(x["regone.1", , ]), c(9, 9, 9, 8, 7) + 207 * .weight(0.00003) * 0.00003 / 0.0005)
  # no input cropland in any year, the target rate is held
  expect_equal(as.vector(x["regone.2", , ]), rep(216, 5))
  # 2000 ha of target cropland keep three quarters of the offset
  expect_equal(as.vector(x["regone.3", , ]), c(9, 9, 9, 8, 7) + 207 * .weight(0.002))
})

test_that("toolProjectFertilizerKgPerHa keeps the offset tonnage while the area grows", {
  cells <- c("regone.1", "regone.2")
  landInput <- new.magpie(cells, inputYears, "c3ann", fill = 10)
  fertilizerInput <- .fertilizerTg(cells, list(regone.1 = rep(100, 8), regone.2 = rep(100, 8)))
  fertilizerTarget <- new.magpie(cells, 2025, "fertilizer.c3ann", fill = 150)
  landTarget <- new.magpie(cells, 2025, "c3ann", fill = 10)
  # regone.1's harmonized cropland grows tenfold, regone.2's stays at the
  # calibrated 10 Mha
  harmonizedMha <- c(10, 20, 40, 70, 100)
  landHarmonized <- new.magpie(cells, c(2030, 2035, 2040, 2045, 2050), "c3ann", fill = 0)
  landHarmonized["regone.1", , ] <- harmonizedMha
  landHarmonized["regone.2", , ] <- 10

  x <- toolProjectFertilizerKgPerHa(fertilizerTarget, landTarget, fertilizerInput, landInput,
                                    landHarmonized, 2025)
  # without the area scale, regone.1 would hold its offset on ten times the area
  expect_equal(as.vector(x["regone.2", , ]), rep(100 + 50 * .weight(10), 5))
  offset <- as.vector(x["regone.1", , ]) - 100
  # the offset rate falls with the area, to a tenth of it in the last year
  expect_equal(offset, 50 * .weight(10) * pmin(1, 10 / harmonizedMha))
  # in tonnage terms it stays the same once the area exceeds the calibrated one
  expect_equal(offset * harmonizedMha, rep(50 * .weight(10) * 10, 5))
})

test_that("toolProjectFertilizerKgPerHa calibrates case B cells on the year it uses", {
  cells <- c("regone.1", "regone.2")
  landInput <- new.magpie(cells, inputYears, "c3ann", fill = 10)
  # regone.1 has no input cropland in the harmonization year, regone.2 has less
  # target cropland there than the input has
  landInput["regone.1", inputYears < 2040, ] <- 0
  fertilizerInput <- .fertilizerTg(cells, list(regone.1 = c(0, 0, 0, 0, 0, 9, 8, 7),
                                               regone.2 = c(10, 10, 9, 9, 8, 7, 7, 7)))
  fertilizerTarget <- new.magpie(cells, 2025, "fertilizer.c3ann", fill = 216)
  landTarget <- new.magpie(cells, 2025, "c3ann", fill = 10)
  landTarget["regone.2", , ] <- 9
  landHarmonized <- new.magpie(cells, c(2030, 2035, 2040, 2045, 2050), "c3ann", fill = 0.002)

  x <- toolProjectFertilizerKgPerHa(fertilizerTarget, landTarget, fertilizerInput, landInput,
                                    landHarmonized, 2025)
  # regone.1 takes its offset of 207 from 2040 and keeps the full weight of the
  # 10 Mha calibrated there, held back to 2030 where it has no input cropland
  expect_equal(as.vector(x["regone.1", , ]), c(9, 9, 9, 8, 7) + 207 * .weight(10))
  # regone.2 calibrates on the 9 Mha of its target, not on the 10 Mha of its
  # input, so its weight is the one of the smaller area
  expect_equal(as.vector(x["regone.2", , ]), c(9, 8, 7, 7, 7) + 207 * .weight(9))
})

test_that("toolProjectFertilizerKgPerHa keeps the cap away from expanded clusters", {
  cells <- c("regone.1", "regone.2")
  landInput <- new.magpie(cells, inputYears, "c3ann", fill = 0.002)
  ratesInput <- c(100, 100, 100, 250, 400, 550, 650, 700)
  fertilizerInput <- .fertilizerTg(cells, list(regone.1 = ratesInput, regone.2 = ratesInput), mha = 0.002)
  # target rate 1100 on an input rate of 100, so the offset would be 1000
  fertilizerTarget <- new.magpie(cells, 2025, "fertilizer.c3ann", fill = 1100)
  landTarget <- new.magpie(cells, 2025, "c3ann", fill = 0.002)
  # regone.1's harmonized cropland grows tenfold, regone.2's stays calibrated
  harmonizedMha <- c(0.002, 0.005, 0.01, 0.015, 0.02)
  landHarmonized <- new.magpie(cells, c(2030, 2035, 2040, 2045, 2050), "c3ann", fill = 0)
  landHarmonized["regone.1", , ] <- harmonizedMha
  landHarmonized["regone.2", , ] <- 0.002

  x <- suppressMessages(toolProjectFertilizerKgPerHa(fertilizerTarget, landTarget, fertilizerInput,
                                                     landInput, landHarmonized, 2025))
  weight <- .weight(0.002)
  # scaled by the area it calibrates, regone.1 stays below the cap of 1200
  expect_equal(as.vector(x["regone.1", , ]),
               ratesInput[4:8] + 1000 * weight * pmin(1, 0.002 / harmonizedMha))
  # on its unchanged area the full offset applies, and the cap removes its top
  expect_equal(as.vector(x["regone.2", , ]), pmin(1200, ratesInput[4:8] + 1000 * weight))
})
