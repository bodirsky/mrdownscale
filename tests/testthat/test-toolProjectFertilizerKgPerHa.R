inputYears <- c(2015, 2020, 2025, 2030, 2035, 2040, 2045, 2050)

# input fertilizer in Tg yr-1 from rates in kg ha-1 yr-1 on 10 Mha
.fertilizerTg <- function(cells, rates) {
  x <- new.magpie(cells, inputYears, "fertilizer.c3ann", fill = 0)
  for (cell in cells) {
    x[cell, , ] <- rates[[cell]] * 10 * 10^-3
  }
  return(x)
}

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

test_that("toolProjectFertilizerKgPerHa ignores target cropland below minTargetMha", {
  cells <- c("regone.1", "regone.2", "regone.3")
  landInput <- new.magpie(cells, inputYears, "c3ann", fill = 10)
  # regone.1: input cropland appears only in 2040, regone.2 never, regone.3
  # like regone.1 but with enough target cropland to calibrate the offset
  landInput[c("regone.1", "regone.3"), inputYears < 2040, ] <- 0
  landInput["regone.2", , ] <- 0
  fertilizerInput <- .fertilizerTg(cells, list(regone.1 = c(0, 0, 0, 0, 0, 9, 8, 7),
                                               regone.2 = rep(0, 8),
                                               regone.3 = c(0, 0, 0, 0, 0, 9, 8, 7)))

  fertilizerTarget <- new.magpie(cells, 2025, "fertilizer.c3ann", fill = 216)
  # 30 ha of target cropland in regone.1 and regone.2, 2000 ha in regone.3
  landTarget <- new.magpie(cells, 2025, "c3ann", fill = 0.00003)
  landTarget["regone.3", , ] <- 0.002
  landHarmonized <- new.magpie(cells, inputYears, "c3ann", fill = 5)

  x <- toolProjectFertilizerKgPerHa(fertilizerTarget, landTarget, fertilizerInput, landInput,
                                    landHarmonized, 2025)
  # too little target cropland: offset 0, the input rate is used, held back to 2030
  expect_equal(as.vector(x["regone.1", , ]), c(9, 9, 9, 8, 7))
  # too little target cropland and never any input cropland: rate 0
  expect_equal(as.vector(x["regone.2", , ]), rep(0, 5))
  # enough target cropland: offset 216 - 9 from the first input year 2040
  expect_equal(as.vector(x["regone.3", , ]), c(216, 216, 216, 215, 214))
})
