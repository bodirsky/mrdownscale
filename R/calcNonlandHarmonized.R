#' calcNonlandHarmonized
#'
#' Harmonize nonland input data to target data using the specified method,
#' checking data for consistency before returning.
#'
#' Wood harvest biomass (bioh) is adapted to the harmonized wood harvest area
#' by calculating the harvest rate (kg C Mha-1) for input and target data and
#' harmonizing it. This is then multiplied by the harmonized wood harvest area,
#' and the recalculated bioh is used as the weight to allocate bioh onto the
#' clusters. For absoluteChanges the regional forest and other land cover totals
#' of bioh stay parallel to the input (constant offset) and are allocated onto
#' the clusters proportional to their recalculated bioh
#' (toolParallelBiohCoverTotals). For the
#' other harmonizations bioh of clusters whose harmonized harvest area is zero
#' is redistributed to clusters with harvest area in the same region, falling
#' back to the global pool (toolRedistributeBioh).
#'
#' Fertilizer is harmonized in Tg yr-1, and converted to fertilizer rate
#' (kg ha-1 yr-1) at the very end. For harmonization = "absoluteChanges"
#' the absolute offset is kept on the rate instead: from the harmonization
#' year on each cluster and crop group keeps the offset between target and
#' input rate of the harmonization year, applied to the harmonized cropland
#' (see toolProjectFertilizerKgPerHa). Fertilizer totals therefore do not
#' stay parallel to the input.
#'
#' @inheritParams calcNonlandInput
#' @param target name of the target dataset
#' @param harmonizationPeriod Two years A and B, integer values. Up until
#' (including) A the target data is returned unchanged.
#' For harmonization != "absoluteChanges" and years between A and B
#' (exclusive, A < x < B) harmonized data is returned. For years >= B return
#' input data.
#' For harmonization = "absoluteChanges", A must equal B. For years > A return
#' harmonized data (constant offset to input data).
#' @param harmonization harmonization method, see \code{\link{toolGetHarmonizer}} for available methods
#' @return harmonized nonland data
#' @author Pascal Sauer
calcNonlandHarmonized <- function(input, target, harmonizationPeriod, harmonization) {
  hp <- harmonizationPeriod
  xInput <- calcOutput("NonlandInputRecategorized", input = input, target = target, aggregate = FALSE)
  geometry <- attr(xInput, "geometry")
  crs <- attr(xInput, "crs")

  kgCPerMhaInput <- xInput[, , "bioh"] / collapseDim(xInput[, , "wood_harvest_area"])
  kgCPerMhaInput[is.nan(kgCPerMhaInput)] <- min(kgCPerMhaInput[!is.nan(kgCPerMhaInput)])
  stopifnot(0 < kgCPerMhaInput, kgCPerMhaInput < Inf)
  getItems(kgCPerMhaInput, 3.1) <- sub("bioh$", "kgC_per_Mha", getItems(kgCPerMhaInput, 3.1))

  xTarget <- calcOutput("NonlandTargetExtrapolated", input = input, target = target,
                        harmonizationPeriod = hp, aggregate = FALSE)

  kgCPerMhaTarget <- xTarget[, , "bioh"] / collapseDim(xTarget[, , "wood_harvest_area"])
  kgCPerMhaTarget[!is.finite(kgCPerMhaTarget)] <- min(kgCPerMhaTarget[is.finite(kgCPerMhaTarget)])
  stopifnot(0 < kgCPerMhaTarget, kgCPerMhaTarget < Inf)
  getItems(kgCPerMhaTarget, 3.1) <- sub("bioh$", "kgC_per_Mha", getItems(kgCPerMhaTarget, 3.1))

  harmonizationInput <- mbind(xInput[, , "wood_harvest_area", invert = TRUE], kgCPerMhaInput)
  landTargetMha <- calcOutput("LandTargetExtrapolated", input = input, target = target,
                              harmonizationPeriod = hp, aggregate = FALSE)
  fertilizerTgTarget <- toolFertilizerTg(xTarget[, , "fertilizer"], landTargetMha)
  harmonizationTarget <- mbind(xTarget[, , c("wood_harvest_area", "fertilizer"), invert = TRUE],
                               kgCPerMhaTarget, fertilizerTgTarget)

  if (harmonization == "absoluteChanges") {
    # bioh is not harmonized per cluster; instead, the regional cover targets
    # are distributed over the clusters below (weight: recalculated bioh)
    harmonizationInput <- harmonizationInput[, , "bioh", invert = TRUE]
    harmonizationTarget <- harmonizationTarget[, , "bioh", invert = TRUE]
  }

  harmonizer <- toolGetHarmonizer(harmonization, constantTotal = FALSE)
  out <- harmonizer(harmonizationInput, harmonizationTarget, harmonizationPeriod = hp)

  landHarmonizedMha <- calcOutput("LandHarmonized", input = input, target = target,
                                  harmonizationPeriod = hp,
                                  harmonization = harmonization, aggregate = FALSE)

  out[, , "fertilizer"] <- toolFertilizerKgPerHa(out[, , "fertilizer"], landHarmonizedMha)

  if (harmonization == "absoluteChanges") {
    landInputMha <- calcOutput("LandInputRecategorized", input = input, target = target, aggregate = FALSE)
    projected <- toolProjectFertilizerKgPerHa(xTarget[, , "fertilizer"], landTargetMha,
                                              xInput[, , "fertilizer"], landInputMha,
                                              landHarmonizedMha, hp[1])
    out[, getYears(projected), "fertilizer"] <- projected
  }

  harvestArea <- calcOutput("WoodHarvestAreaHarmonized", input = input, target = target,
                            harmonizationPeriod = hp, harmonization = harmonization, aggregate = FALSE)

  # adapt bioh to harmonized harvest area
  kgCPerMhaHarmonized <- out[, , getItems(kgCPerMhaTarget, 3)]
  if (harmonization == "absoluteChanges") {
    # set clamped zero rates to the smallest positive rate, as done for input and target
    kgCPerMhaHarmonized[kgCPerMhaHarmonized == 0] <- min(kgCPerMhaHarmonized[kgCPerMhaHarmonized > 0])
  }
  stopifnot(0 < kgCPerMhaHarmonized, kgCPerMhaHarmonized < Inf)
  biohCalculated <- kgCPerMhaHarmonized * collapseDim(harvestArea)
  getItems(biohCalculated, 3.1) <- sub("kgC_per_Mha$", "bioh", getItems(biohCalculated, 3.1))
  stopifnot(0 <= biohCalculated, biohCalculated < Inf)

  if (harmonization == "absoluteChanges") {
    # the regional cover targets stay parallel to the input and are
    # distributed over the clusters directly (weight: recalculated bioh)
    out <- mbind(out, toolParallelBiohCoverTotals(xInput, xTarget, biohCalculated, hp[1]))
  } else {
    # redistribute bioh from clusters without harvest area
    out[, , "bioh"] <- toolRedistributeBioh(out[, , "bioh"], biohCalculated)

    biohNormalization <- dimSums(out[, , "bioh"], 3) / dimSums(biohCalculated, 3)
    biohNormalization[is.nan(biohNormalization)] <- 0
    stopifnot(0 <= biohNormalization, biohNormalization < Inf)

    biohAdapted <- biohNormalization * biohCalculated

    toolExpectLessDiff(dimSums(out[, , "bioh"], 3),
                       dimSums(biohAdapted, 3),
                       10^-4, "Adapting bioh to harmonized wood harvest area does not change total bioh")

    out[, , "bioh"] <- biohAdapted
  }

  out <- mbind(out, harvestArea)
  out <- out[, , getItems(kgCPerMhaTarget, 3), invert = TRUE]

  attr(out, "geometry") <- geometry
  attr(out, "crs")      <- crs

  nonlandInput <- calcOutput("NonlandInputRecategorized", input = input, target = target, aggregate = FALSE)

  # checks
  toolExpectTrue(!is.null(attr(out, "geometry")), "Data contains geometry information")
  toolExpectTrue(!is.null(attr(out, "crs")), "Data contains CRS information")
  toolExpectTrue(identical(unname(getSets(out)), c("region", "id", "year", "category", "data")),
                 "Dimensions are named correctly")
  toolExpectTrue(setequal(getItems(out, dim = 3), getItems(xTarget, dim = 3)),
                 "Nonland categories remain unchanged")
  toolExpectTrue(min(out) >= 0, "All values are >= 0")
  # SpatRaster can hold values up to ~10^40 before replacing with Inf, so check we are well below that
  toolExpectTrue(max(out) < 10^30, "All values are < 10^30")

  toolExpectLessDiff(out[, getYears(out, as.integer = TRUE) <= hp[1], ],
                     xTarget[, getYears(xTarget, as.integer = TRUE) <= hp[1], ],
                     10^-4, "Returning reference data before harmonization period")

  # absoluteChanges keeps a constant rate offset to the input instead of matching it
  if (harmonization != "absoluteChanges") {
    years <- getYears(out, TRUE)[getYears(out, TRUE) >= hp[2]]
    fertilizerInput <- nonlandInput[, years, "fertilizer"]
    fertilizerOutput <- toolFertilizerTg(out[, years, "fertilizer"], landHarmonizedMha[, years, ])
    toolExpectLessDiff(fertilizerInput, fertilizerOutput, 10^-5,
                       "Fertilizer after harmonization period matches input data")
  }
  toolCheckFertilizer(out[, , "fertilizer"])

  return(list(x = out,
              isocountries = FALSE,
              unit = "harvest_weight & bioh: kg C yr-1; harvest_area: Mha yr-1; fertilizer: kg ha-1 yr-1",
              min = 0,
              description = "Harmonized nonland data"))
}
