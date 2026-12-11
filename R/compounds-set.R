# SPDX-FileCopyrightText: 2016-2026 Rick Helmus <r.helmus@uva.nl>
#
# SPDX-License-Identifier: GPL-3.0-only

#' @include main.R
#' @include compounds.R
#' @include workflow-step-set.R
#' @include utils-feat_annotations-set.R
NULL

# NOTE: some methods are set in utils-feat_annotations-set.R

# NOTE: can't break the long line below
#' @templateVar class compoundsSet
#' @templateVar parent compounds
#' @templateVar generator generateCompounds
#' @templateVar classUnset compoundsUnset
#' @templateVar exObj compounds
#' @templateVar consAlgo2 MetFrag
#' @templateVar extraMethods \item \code{addFormulaScoring} Adds the formula scorings to the original data and re-creates the annotation set consensus (see below for implications).
#' @template featAnnSets-class
#' 
#' @rdname compounds-class
#' @export
compoundsSet <- setClass("compoundsSet", slots = c(setThreshold = "numeric", setThresholdAnn = "numeric",
                                                   setAvgSpecificScores = "logical", origFGNames = "character"),
                         contains = c("compounds", "workflowStepSet"))

.compoundsSetSchema <- list(
    class = "compoundsSet",
    version = 1L,
    description = "Compound annotations combined into sets, with per-set compounds objects.",
    include = "compounds",
    fields = list(setThreshold = "numeric", setThresholdAnn = "numeric", setAvgSpecificScores = "logical",
                  origFGNames = "character", setObjects = "workflow-list"),
    optional = character(),
    tables = list()
)

#' @rdname compounds-class
#' @export
compoundsConsensusSet <- setClass("compoundsConsensusSet", slots = c(mergedConsensusNames = "character"),
                                  contains = "compoundsSet")

.compoundsConsensusSetSchema <- list(
    class = "compoundsConsensusSet",
    version = 1L,
    description = "Compound set annotations combined into a consensus.",
    include = "compoundsSet",
    fields = list(mergedConsensusNames = "character"),
    optional = character(),
    tables = list()
)


setMethod("updateSetConsensus", "compoundsSet", function(obj)
{
    obj <- doUpdateSetConsensus(obj)
    
    # update scoreTypes/scoreRanges
    sc <- makeAnnSetScorings(setObjects(obj), obj@setAvgSpecificScores, obj@origFGNames)
    obj@scoreTypes <- sc$scTypes
    obj@scoreRanges <- sc$scRanges
    
    return(obj)
})

setMethod("getFragInfo", "compoundsSet", doFeatAnnGetFragInfoSets)

setMethod("mergedConsensusNames", "compoundsSet", doFeatAnnMCNSets)
setMethod("mergedConsensusNames", "compoundsConsensusSet", doFeatAnnMCNSetsCons)

#' @rdname compounds-class
#' @export
setMethod("show", "compoundsSet", function(object)
{
    callAllNextMethods(object, show, firstClass = "compounds", startFrom = "compoundsSet")
})

#' @rdname compounds-class
#' @export
setMethod("delete", "compoundsSet", doFeatAnnDeleteSets)

#' @param i,j,drop Passed to the \code{\link[=[,featureAnnotations,ANY,missing,missing-method]{featureAnnotations}}
#'   method.
#' @rdname compounds-class
#' @export
setMethod("[", c("compoundsSet", "ANY", "missing", "missing"), doFeatAnnSubsetSets)

#' @rdname compounds-class
#' @param negate Passed to the \code{\link[=filter,featureAnnotations-method]{featureAnnotations}} method.
#' @export
setMethod("filter", "compoundsSet", doFeatAnnFilterSets)

#' @export
setMethod("filterP", "compoundsSet", function(obj, param = NULL, ...)
{
    do.call(filter, c(list(obj), prepAndVerifyParamForCall(param, "FilterCompoundsParam", ...)))
})

#' @rdname compounds-class
#' @export
setMethod("plotSpectrum", "compoundsSet", function(obj, index, groupName, MSPeakLists, formulas = NULL,
                                                   plotStruct = FALSE, title = NULL, normalized = "multiple",
                                                   specSimParams = getDefSpecSimParams(),
                                                   mincex = 0.9, xlim = NULL, ylim = NULL, showLegend = TRUE,
                                                   maxMolSize = c(0.2, 0.4), molRes = c(100, 100), perSet = TRUE,
                                                   mirror = TRUE, ...)
{
    ac <- checkmate::makeAssertCollection()
    checkmate::assertIntegerish(index, lower = 1, min.len = 1, max.len = 2, any.missing = FALSE, add = ac)
    checkmate::assertCharacter(groupName, min.len = 1, max.len = 2, min.chars = 1, add = ac)
    if (length(index) != length(groupName))
        stop("Lengths of index and groupName should be equal.")
    checkmate::assertString(title, null.ok = TRUE, add = ac)
    assertPlotSpecNorm(normalized, add = ac)
    assertSpecSimParams(specSimParams, add = ac)
    checkmate::assertClass(MSPeakLists, "MSPeakListsSet", add = ac)
    checkmate::assertClass(formulas, "formulasSet", null.ok = TRUE, add = ac)
    aapply(checkmate::assertFlag, . ~ plotStruct +  perSet + mirror + showLegend, fixed = list(add = ac))
    checkmate::assertNumber(mincex, lower = 0, finite = TRUE, add = ac)
    assertXYLim(xlim, ylim, add = ac)
    aapply(checkmate::assertNumeric, . ~ maxMolSize + molRes, finite = TRUE, len = 2, fixed = list(add = ac))
    checkmate::reportAssertions(ac)
    
    if (!perSet || length(sets(obj)) == 1)
        return(callNextMethod(obj, index, groupName, MSPeakLists, formulas, plotStruct, title, normalized, specSimParams,
                              mincex, xlim, ylim, showLegend = showLegend, maxMolSize, molRes, ...))

    if (length(groupName) == 1)
    {
        if (is.null(obj[[groupName]]))
            return(NULL)
        
        if (index > nrow(obj[[groupName]]))
            stop(sprintf("Specified candidate index out of range %d/%d", index, nrow(obj[[groupName]])), call. = FALSE)
        
        compr <- obj[[groupName]][index]
        mol <- NULL
        if (plotStruct)
        {
            mol <- getMoleculesFromSMILES(compr$SMILES)
            if (!isValidMol(mol))
                mol <- NULL
        }
        
        if (is.null(title))
            title <- getCompoundsSpecPlotTitle(compr$compoundName, compr$neutral_formula)
        
        spec <- annotatedPeakList(obj, index, groupName, MSPeakLists, formulas)
        if (is.null(spec))
            return(NULL)
        
        specs <- split(spec, by = "set")
        # UNDONE: this will overwrite consensus algo if present, OK?
        specs <- lapply(specs, function(x)
        {
            x[annotated == TRUE, mergedBy := set]
            return(x)
        })
        
        plotData <- getMSPlotDataOverlay(specs, mirror, !isFALSE(normalized), 1, NULL)
        return(makeMSPlotOverlay(plotData, title, mincex, xlim, ylim, !isFALSE(normalized), showLegend = showLegend, ...,  mol = mol,
                                 maxMolSize = maxMolSize, molRes = molRes))
    }
    else
    {
        if (plotStruct)
            stop("Cannot plot structure when comparing spectra") # UNDONE?
        
        for (i in seq_len(2))
        {
            if (is.null(obj[[groupName[i]]]))
                stop(paste("No data for specified feature group:", groupName[i]), call. = FALSE)
            if (index[i] > nrow(obj[[groupName[i]]]))
                stop(sprintf("Specified candidate index out of range %d/%d", index[i], nrow(obj[[groupName[i]]])),
                     call. = FALSE)
        }
        
        if (is.null(title))
        {
            compr1 <- obj[[groupName[1]]][index[1]]; compr2 <- obj[[groupName[2]]][index[2]]
            title <- getCompoundsSpecPlotTitle(compr1$compoundName, compr1$neutral_formula, compr2$compoundName,
                                               compr2$neutral_formula)
        }
        
        theSets <- sets(obj)
        
        usObj <- sapply(theSets, unset, obj = obj, simplify = FALSE)
        
        # check which sets actually contain requested data
        theSets <- theSets[sapply(theSets, function(s) any(groupName %in% groupNames(usObj[[s]])))]
        if (length(theSets) == 0)
            return(NULL)
        usObj <- usObj[theSets]
        
        usMSPL <- checkAndUnSetOther(theSets, MSPeakLists, "MSPeakLists")
        binnedPLs <- Map(usMSPL, theSets, f = getBinnedPLPair,
                         MoreArgs = list(groupNames = groupName, analyses = NULL, MSLevel = 2,
                                         specSimParams = specSimParams, mustExist = FALSE,
                                         normalizedIntensities = !isFALSE(normalized)))
        
        if (!is.null(formulas))
            usForm <- checkAndUnSetOther(theSets, formulas, "formulas")
        else
            usForm <- rep(list(NULL), length(theSets))
        
        mergeBinnedAnn <- function(nr)
        {
            # convert candidate index to non set version by using the ranks
            usInds <- lapply(theSets, function(s) obj[[groupName[nr]]][[paste0("rank-", s)]][index[nr]])
            skip <- sapply(usInds, is.null)
            binPLs <- sapply(binnedPLs[!skip], "[[", nr, simplify = FALSE)
            annPLs <- Map(usObj[!skip], usInds[!skip], usMSPL[!skip], usForm[!skip], f = annotatedPeakList,
                          MoreArgs = list(groupName = groupName[nr]))
            annPLs <- Map(mergeBinnedAndAnnPL, binPLs, annPLs, MoreArgs = list(which = nr))
            annPLs <- rbindlist(annPLs, idcol = "set", fill = TRUE)
            return(annPLs)
        }
        
        topSpec <- mergeBinnedAnn(1); bottomSpec <- mergeBinnedAnn(2)
        allSpectra <- rbind(topSpec, bottomSpec, fill = TRUE)
        
        specs <- split(allSpectra, by = "which")
        plotData <- getMSPlotDataOverlay(specs, mirror, FALSE, 2, "overlap")
        
        makeMSPlotOverlay(plotData, title, mincex, xlim, ylim, !isFALSE(normalized), showLegend = showLegend, ...)
    }
})

setMethod("plotSpectrumHash", "compoundsSet", function(obj, index, groupName, MSPeakLists, formulas = NULL,
                                                       plotStruct = FALSE, title = NULL, normalized = "multiple",
                                                       specSimParams = getDefSpecSimParams(),
                                                       mincex = 0.9, xlim = NULL, ylim = NULL,
                                                       maxMolSize = c(0.2, 0.4), molRes = c(100, 100),
                                                       perSet = TRUE, mirror = TRUE, ...)
{
    return(makeHash(callNextMethod(obj, index, groupName, MSPeakLists, formulas, plotStruct, title, normalized,
                                   specSimParams, mincex, xlim, ylim, maxMolSize, molRes, ...),
                    perSet, mirror))
})

#' @rdname compounds-class
#' @export
setMethod("addFormulaScoring", "compoundsSet", function(obj, formulas = NULL, updateScore = FALSE,
                                                        formulaScoreWeight = 1)
{
    checkmate::assertClass(formulas, "formulasSet")
    
    unsetFormulas <- checkAndUnSetOther(sets(obj), formulas, "formulas")
    obj@setObjects <- Map(setObjects(obj), unsetFormulas, f = addFormulaScoring,
                                MoreArgs = list(updateScore = updateScore, formulaScoreWeight = formulaScoreWeight))
    obj <- updateSetConsensus(obj)
    
    return(obj)
})

#' @rdname compounds-class
#' @export
setMethod("annotatedPeakList", "compoundsSet", function(obj, index, groupName, MSPeakLists, formulas = NULL, ...)
{
    checkmate::assertClass(formulas, "formulasSet", null.ok = TRUE)
    allFGroups <- groupNames(obj)
    if (!is.null(formulas))
        allFGroups <- union(allFGroups, groupNames(formulas))
    
    ac <- checkmate::makeAssertCollection()
    checkmate::assertCount(index, positive = TRUE, add = ac)
    assertChoiceSilent(groupName, allFGroups, add = ac)
    checkmate::assertClass(MSPeakLists, "MSPeakListsSet", add = ac)
    checkmate::reportAssertions(ac)
    
    return(callNextMethod())
})

#' @rdname pred-quant
#' @export
setMethod("predictRespFactors", "compoundsSet", doFeatAnnPredictRFSets)

#' @rdname pred-tox
#' @export
setMethod("predictTox", "compoundsSet", doFeatAnnPredictToxSets)

#' @rdname id-conf
#' @export
setMethod("estimateIDConfidence", "compoundsSet", function(obj, absMzDev = defaultLim("mz", "medium"), MSPeakLists = NULL,
                                                           formulas = NULL,
                                                           specSimParams = getDefSpecSimParams(removePrecursor = TRUE),
                                                           formulasNormalizeScores = "max",
                                                           compoundsNormalizeScores = "max",
                                                           IDFile = system.file("misc", "IDLevelRules.yml", package = "patRoon"),
                                                           logPath = NULL)
{
    checkmate::assertClass(MSPeakLists, "MSPeakListsSet", null.ok = TRUE)
    checkmate::assertClass(formulas, "formulasSet", null.ok = TRUE)

    unsetMSPL <- checkAndUnSetOther(sets(obj), MSPeakLists, "MSPeakLists", TRUE)
    unsetFormulas <- checkAndUnSetOther(sets(obj), formulas, "formulas", TRUE)
    
    logPath <- if (is.null(logPath)) rep(list(NULL), length(sets(obj))) else file.path(logPath, sets(obj))
    
    obj@setObjects <- Map(setObjects(obj), MSPeakLists = unsetMSPL, formulas = unsetFormulas, logPath = logPath,
                          f = estimateIDConfidence, MoreArgs = list(absMzDev = absMzDev, specSimParams = specSimParams,
                                                                    formulasNormalizeScores = formulasNormalizeScores,
                                                                    compoundsNormalizeScores = compoundsNormalizeScores,
                                                                    IDFile = IDFile))
    obj <- updateSetConsensus(obj)
    obj@groupAnnotations <- lapply(annotations(obj), assignSetsIDLs, sets(obj))

    return(obj)
})

#' @param \dots \setsWF Further arguments passed to the non-sets workflow method.
#'
#' @section Sets workflows: In a \link[=sets-workflow]{sets workflow} the calculations are performed and stored
#'   independently for each set, as adducts, charges and \emph{m/z} values typically differ.
#'
#'   The \code{from} argument may be a \code{list} that specifies the \code{from} values for each set. This is primarily
#'   intended when tables are used to set \code{from}.
#'
#' @rdname assignMobilities_comp
#' @aliases assignMobilities,compounds-method
#' @export
setMethod("assignMobilities", "compoundsSet", function(obj, fGroups, IMS = TRUE, from = NULL, ...)
{
    ac <- checkmate::makeAssertCollection()
    checkmate::assertClass(fGroups, "featureGroupsSet", add = ac)
    assertIMSArg(IMS, add = ac)
    checkmate::reportAssertions(ac)
    
    if (!checkmate::testList(from))
        from <- rep(list(from), length(sets(obj)))
    else if (length(from) != sets(obj))
    {
        stop("If 'from' is a list its length should be equal to the number of sets in the compounds object.",
             call. = FALSE)
    }

    unsetFGs <- checkAndUnSetOther(sets(obj), fGroups, "fGroups")
    obj@setObjects <- Map(setObjects(obj), fGroups = unsetFGs, from = from, f = assignMobilities,
                          MoreArgs = list(IMS = IMS, ...))
    obj <- updateSetConsensus(obj)
    return(obj)
})


#' @rdname compounds-class
#' @export
setMethod("consensus", "compoundsSet", function(obj, ..., MSPeakLists,
                                                specSimParams = getDefSpecSimParams(removePrecursor = TRUE),
                                                absMinAbundance = NULL, relMinAbundance = NULL,
                                                uniqueFrom = NULL, uniqueOuter = FALSE, rankWeights = 1, labels = NULL,
                                                filterSets = FALSE, setThreshold = 0, setThresholdAnn = 0,
                                                setAvgSpecificScores = FALSE)
{
    allAnnObjs <- c(list(obj), list(...))
    
    ac <- checkmate::makeAssertCollection()
    # HACK: only check uniqueness if not all are zero length
    checkmate::assertList(allAnnObjs, types = "compoundsSet", min.len = 2, any.missing = FALSE,
                          unique = any(lengths(allAnnObjs) > 0), .var.name = "...", add = ac)
    checkmate::assertClass(MSPeakLists, "MSPeakListsSet", add = ac)
    assertSpecSimParams(specSimParams, add = ac)
    checkmate::assertCharacter(labels, min.chars = 1, len = length(allAnnObjs), null.ok = TRUE, add = ac)
    aapply(checkmate::assertFlag, . ~ filterSets + setAvgSpecificScores, fixed = list(add = ac))
    aapply(checkmate::assertNumber, . ~ setThreshold + setThresholdAnn, lower = 0, upper = 1, finite = TRUE)
    checkmate::reportAssertions(ac)

    labels <- prepareConsensusLabels(obj, ..., labels = labels)
    
    assertConsCommonArgs(absMinAbundance, relMinAbundance, uniqueFrom, uniqueOuter, labels)
    
    cons <- doFeatAnnConsensusSets(allAnnObjs, MSPeakLists, specSimParams, labels, setThreshold, setThresholdAnn,
                                   setAvgSpecificScores, rankWeights)
    sc <- makeAnnSetScorings(cons$setObjects, setAvgSpecificScores, cons$origFGNames)
    

    ret <- compoundsConsensusSet(setObjects = cons$setObjects, setThreshold = setThreshold,
                                 setThresholdAnn = setThresholdAnn, setAvgSpecificScores = setAvgSpecificScores,
                                 origFGNames = cons$origFGNames, groupAnnotations = cons$groupAnnotations,
                                 scoreTypes = sc$scTypes, scoreRanges = sc$scRanges, algorithm = cons$algorithm,
                                 mergedConsensusNames = cons$mergedConsensusNames, specSimParams = NULL)
    
    ret <- filterFeatAnnConsensus(ret, absMinAbundance, relMinAbundance, uniqueFrom, uniqueOuter, filterSets)
    
    return(ret)
})


generateCompoundsSet <- function(fGroupsSet, MSPeakListsSet, specSimParams, adduct, generator, ..., setThreshold,
                                 setThresholdAnn, setAvgSpecificScores, setArgs = list())
{
    aapply(checkmate::assertNumber, . ~ setThreshold + setThresholdAnn, lower = 0, upper = 1.0, finite = TRUE)
    msplArgs <- assertAndGetMSPLSetsArgs(fGroupsSet, MSPeakListsSet)
    checkmate::assertFlag(setAvgSpecificScores)
    verifyNoAdductIonizationArg(adduct)
    
    unsetFGroupsList <- sapply(sets(fGroupsSet), unset, obj = fGroupsSet, simplify = FALSE)
    
    if (length(setArgs) == 0)
        setArgs <- vector("list", length(unsetFGroupsList))
    
    setObjects <- Map(unsetFGroupsList, msplArgs, setArgs,
                      f = function(fg, mspl, sa) do.call(generator, c(list(fGroups = fg, MSPeakLists = mspl[[1]],
                                                                           specSimParams = specSimParams, adduct = NULL,
                                                                           ...), sa)))

    cons <- makeFeatAnnSetConsensus(setObjects, names(fGroupsSet), setThreshold, setThresholdAnn, setAvgSpecificScores,
                                    NULL)
    sc <- makeAnnSetScorings(setObjects, setAvgSpecificScores, names(fGroupsSet))
    
    return(compoundsSet(setObjects = setObjects, setThreshold = setThreshold, setThresholdAnn = setThresholdAnn,
                        setAvgSpecificScores = setAvgSpecificScores, origFGNames = names(fGroupsSet),
                        groupAnnotations = cons, scoreTypes = sc$scTypes, scoreRanges = sc$scRanges,
                        specSimParams = NULL, algorithm = makeSetAlgorithm(setObjects)))
}


#' @rdname compounds-class
#' @export
compoundsUnset <- setClass("compoundsUnset", contains = "compounds")

.compoundsUnsetSchema <- list(
    class = "compoundsUnset",
    version = 1L,
    description = "Compound annotations for a single set (unset from a compoundsSet).",
    include = "compounds",
    fields = list(),
    optional = character(),
    tables = list()
)

#' @rdname compounds-class
#' @export
setMethod("unset", "compoundsSet", function(obj, set)
{
    assertSets(obj, set, FALSE)
    uann <- doFeatAnnUnset(obj, set)
    return(compoundsUnset(groupAnnotations = uann$annotations, scoreTypes = uann$scoreTypes,
                          scoreRanges = uann$scoreRanges, algorithm = paste0(algorithm(obj), "_unset"),
                          specSimParams = NULL))
})

#' @rdname compounds-class
#' @export
setMethod("unset", "compoundsConsensusSet", function(obj, set)
{
    # get rid of overall consensus cols, as they interfere when set specific are renamed in the parent unset method
    obj@groupAnnotations <- lapply(obj@groupAnnotations, function(annTable)
    {
        annTable <- copy(annTable)
        annTable[, c("coverage", "mergedBy") := NULL]
        return(annTable)
    })
    
    return(callNextMethod(obj, set))
})
