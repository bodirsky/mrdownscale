#' toolProjectFertilizerKgPerHa
#'
#' Projects fertilizer rates onto the harmonized land for the years after the
#' harmonization year, keeping the absolute offset between target and input
#' rate (kg ha-1 yr-1) of each cluster and crop group: rate(t) = inputRate(t) +
#' (targetRate(hy) - inputRate(hy)) scaled by the area it is calibrated on.
#'
#' Input rates are only defined where the input has cropland of the crop group.
#' Gaps in between are linearly interpolated, before the first and after the
#' last year with input cropland the closest input rate is held.
#'
#' Where the target has cropland in the harmonization year but the input has
#' not, the offset is taken from the most recent earlier year in which both have
#' cropland, else from the target rate in the harmonization year and the input
#' rate in the first later year with input cropland. If neither exists, the
#' target rate of the harmonization year is held constant. Where the target has
#' no cropland in the harmonization year the offset is zero.
#'
#' An offset calibrates only as much area as the smaller of the target and the
#' input cropland of the year it comes from, the calibrated area. It is scaled
#' by the reliability weight calibratedArea / (calibratedArea + anchorMha) and
#' by min(1, calibratedArea / harmonizedArea(t)), so that thin calibrations fade
#' out smoothly and growing the cropland cannot increase the fertilizer tonnage
#' the offset adds.
#'
#' Rates are clamped at zero, capped at the threshold and set to zero where
#' the harmonized land has no cropland of the crop group.
#'
#' @param fertilizerKgPerHaTarget target fertilizer in kg ha-1 yr-1, including
#'   the harmonization year and optionally earlier years
#' @param landMhaTarget target land in Mha, covering the years of
#'   fertilizerKgPerHaTarget
#' @param fertilizerTgInput input fertilizer in Tg yr-1, including the
#'   harmonization year and the years after it
#' @param landMhaInput input land in Mha in target categories, covering the
#'   years of fertilizerTgInput
#' @param landMhaHarmonized harmonized land in Mha, covering the input years
#'   after the harmonization year
#' @param harmonizationYear integer year the offset is measured in
#' @param threshold maximum plausible rate in kg ha-1 yr-1
#' @param anchorMha calibrated area in Mha that carries half of the offset,
#'   default 1000 ha
#' @return projected fertilizer in kg ha-1 yr-1 for the input years after the
#'   harmonization year, in the item order of fertilizerKgPerHaTarget
#'
#' @author Benjamin Bodirsky
toolProjectFertilizerKgPerHa <- function(fertilizerKgPerHaTarget, landMhaTarget, fertilizerTgInput, landMhaInput,
                                         landMhaHarmonized, harmonizationYear, threshold = 1200,
                                         anchorMha = 0.001) {
  hy <- harmonizationYear
  cells <- getItems(fertilizerKgPerHaTarget, 1)
  cropTypes <- getItems(fertilizerKgPerHaTarget, 3.2)
  inputYears <- getYears(fertilizerTgInput, as.integer = TRUE)
  targetYears <- getYears(fertilizerKgPerHaTarget, as.integer = TRUE)
  targetYears <- targetYears[targetYears <= hy]
  yearsAfter <- inputYears[inputYears > hy]
  stopifnot(hy %in% inputYears, hy %in% targetYears, length(yearsAfter) > 0)

  .toArray <- function(x, years) {
    as.array(x[cells, years, ])[cells, paste0("y", years), cropTypes, drop = FALSE]
  }
  .cropMha <- function(land, years) {
    .toArray(toolAggregateCropland(land[cells, years, ], cropTypes, keepOthers = FALSE), years)
  }
  .year <- function(x, year) x[, paste0("y", year), , drop = FALSE]

  inputMha <- .cropMha(landMhaInput, inputYears)
  hasInput <- inputMha > 0
  rateInput <- .toArray(collapseDim(fertilizerTgInput, dim = 3.1), inputYears) / inputMha * (10^9 / 10^6)
  rateInput[!hasInput] <- NA

  # closest earlier and later observed input rate for every year
  prevRate <- prevYear <- nextRate <- nextYear <- rateInput
  lastRate <- lastYear <- rep(NA_real_, length(cells) * length(cropTypes))
  for (i in seq_along(inputYears)) {
    observed <- as.vector(hasInput[, i, ])
    lastRate[observed] <- as.vector(rateInput[, i, ])[observed]
    lastYear[observed] <- inputYears[i]
    prevRate[, i, ] <- lastRate
    prevYear[, i, ] <- lastYear
  }
  lastRate[] <- lastYear[] <- NA
  for (i in rev(seq_along(inputYears))) {
    observed <- as.vector(hasInput[, i, ])
    lastRate[observed] <- as.vector(rateInput[, i, ])[observed]
    lastYear[observed] <- inputYears[i]
    nextRate[, i, ] <- lastRate
    nextYear[, i, ] <- lastYear
  }
  years <- array(rep(inputYears, each = length(cells)), dim(rateInput))
  interpolated <- prevRate + (nextRate - prevRate) * (years - prevYear) / (nextYear - prevYear)
  rateInput <- ifelse(hasInput, rateInput,
                      ifelse(!is.na(interpolated), interpolated,
                             ifelse(!is.na(prevRate), prevRate, nextRate)))

  targetMha <- .cropMha(landMhaTarget, targetYears)
  hasTarget <- targetMha > 0
  rateTarget <- .toArray(collapseDim(fertilizerKgPerHaTarget, dim = 3.1), targetYears)
  rateTargetHy <- .year(rateTarget, hy)
  targetMhaHy <- .year(targetMha, hy)

  # the offset is calibrated on the smaller of the target and the input cropland
  offset <- calibratedMha <- array(0, dim(rateTargetHy))
  caseA <- .year(hasTarget, hy) & .year(hasInput, hy)
  offset[caseA] <- (rateTargetHy - .year(rateInput, hy))[caseA]
  calibratedMha[caseA] <- pmin(targetMhaHy, .year(inputMha, hy))[caseA]

  # target cropland without input cropland in the harmonization year
  missing <- .year(hasTarget, hy) & !.year(hasInput, hy)
  for (year in sort(intersect(inputYears, targetYears[targetYears < hy]), decreasing = TRUE)) {
    found <- missing & .year(hasTarget, year) & .year(hasInput, year)
    offset[found] <- (.year(rateTarget, year) - .year(rateInput, year))[found]
    calibratedMha[found] <- pmin(.year(targetMha, year), .year(inputMha, year))[found]
    missing <- missing & !found
  }
  for (year in yearsAfter) {
    found <- missing & .year(hasInput, year)
    offset[found] <- (rateTargetHy - .year(rateInput, year))[found]
    # the target has no cropland of its own in these later years
    calibratedMha[found] <- pmin(targetMhaHy, .year(inputMha, year))[found]
    missing <- missing & !found
  }

  .perYear <- function(x) x[, rep(1, length(yearsAfter)), , drop = FALSE]
  weight <- calibratedMha / (calibratedMha + anchorMha)
  harmonizedMha <- .cropMha(landMhaHarmonized, yearsAfter)
  # cropland grown beyond the calibrated area must not add offset tonnage
  areaScale <- pmin(1, .perYear(calibratedMha) / harmonizedMha)
  projected <- rateInput[, paste0("y", yearsAfter), , drop = FALSE] +
    .perYear(offset * weight) * areaScale
  projected[.perYear(missing)] <- .perYear(rateTargetHy)[.perYear(missing)]
  # no input cropland in any year and no target cropland in the harmonization year
  projected[is.na(projected)] <- 0
  projected[projected < 0] <- 0
  projected[harmonizedMha == 0] <- 0

  above <- projected > threshold
  if (any(above)) {
    toolStatusMessage("note", paste0("capping fertilizer at ", threshold, " kg ha-1 yr-1 (max: ",
                                     signif(max(projected), 3), " kg ha-1 yr-1, removed: ",
                                     signif(sum(((projected - threshold) * harmonizedMha)[above]) * 10^-3, 3),
                                     " Tg summed over all years)"))
    projected[above] <- threshold
  }

  out <- new.magpie(cells, yearsAfter, getItems(fertilizerKgPerHaTarget, 3),
                    sets = getSets(fertilizerKgPerHaTarget), fill = 0)
  out[, , ] <- projected
  return(out)
}
