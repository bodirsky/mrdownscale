#' toolProjectFertilizerKgPerHa
#'
#' Projects fertilizer rates onto the harmonized land for the years after the
#' harmonization year, keeping the absolute offset between target and input
#' rate (kg ha-1 yr-1) of each cluster and crop group constant:
#' rate(t) = inputRate(t) + targetRate(hy) - inputRate(hy).
#'
#' Input rates are only defined where the input has cropland of the crop group.
#' Gaps in between are linearly interpolated, before the first and after the
#' last year with input cropland the closest input rate is held.
#'
#' The target counts as having cropland of a crop group only from
#' minTargetMha on, because a rate on a smaller area says too little to
#' calibrate larger areas later. Where the target has cropland in the
#' harmonization year but the input has not, the offset is taken from the most
#' recent earlier year in which both have cropland, else from the target rate
#' in the harmonization year and the input rate in the first later year with
#' input cropland. If neither exists, the target rate of the harmonization year
#' is held constant. Where the target has no cropland in the harmonization year
#' the offset is zero.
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
#' @param minTargetMha smallest target cropland of a crop group in a cluster
#'   in Mha that calibrates the offset, default 1000 ha
#' @return projected fertilizer in kg ha-1 yr-1 for the input years after the
#'   harmonization year, in the item order of fertilizerKgPerHaTarget
#'
#' @author Benjamin Bodirsky
toolProjectFertilizerKgPerHa <- function(fertilizerKgPerHaTarget, landMhaTarget, fertilizerTgInput, landMhaInput,
                                         landMhaHarmonized, harmonizationYear, threshold = 1200,
                                         minTargetMha = 0.001) {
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

  hasInput <- .cropMha(landMhaInput, inputYears) > 0
  rateInput <- .toArray(collapseDim(fertilizerTgInput, dim = 3.1), inputYears) /
    .cropMha(landMhaInput, inputYears) * (10^9 / 10^6)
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

  hasTarget <- .cropMha(landMhaTarget, targetYears) >= minTargetMha
  rateTarget <- .toArray(collapseDim(fertilizerKgPerHaTarget, dim = 3.1), targetYears)
  rateTargetHy <- .year(rateTarget, hy)

  offset <- array(0, dim(rateTargetHy))
  caseA <- .year(hasTarget, hy) & .year(hasInput, hy)
  offset[caseA] <- (rateTargetHy - .year(rateInput, hy))[caseA]

  # target cropland without input cropland in the harmonization year
  missing <- .year(hasTarget, hy) & !.year(hasInput, hy)
  for (year in sort(intersect(inputYears, targetYears[targetYears < hy]), decreasing = TRUE)) {
    found <- missing & .year(hasTarget, year) & .year(hasInput, year)
    offset[found] <- (.year(rateTarget, year) - .year(rateInput, year))[found]
    missing <- missing & !found
  }
  for (year in yearsAfter) {
    found <- missing & .year(hasInput, year)
    offset[found] <- (rateTargetHy - .year(rateInput, year))[found]
    missing <- missing & !found
  }

  .perYear <- function(x) x[, rep(1, length(yearsAfter)), , drop = FALSE]
  projected <- rateInput[, paste0("y", yearsAfter), , drop = FALSE] + .perYear(offset)
  projected[.perYear(missing)] <- .perYear(rateTargetHy)[.perYear(missing)]
  # no input cropland in any year and no target cropland in the harmonization year
  projected[is.na(projected)] <- 0
  projected[projected < 0] <- 0
  harmonizedMha <- .cropMha(landMhaHarmonized, yearsAfter)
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
