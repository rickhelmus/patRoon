# SPDX-FileCopyrightText: 2016-2026 Rick Helmus <r.helmus@uva.nl>
#
# SPDX-License-Identifier: GPL-3.0-only

#' @include main.R
#' @include workflow-step.R
NULL

printFeatStats <- function(fList)
{
    fCounts <- sapply(fList, nrow)
    fTotCount <- sum(fCounts)
    printf("Feature statistics:\n")
    printf("%s: %d (%.1f%%)\n", names(fList), fCounts, if (fTotCount == 0) 0 else fCounts * 100 / fTotCount)
    printf("Total: %d\n", fTotCount)
}

#' Base features class
#'
#' Holds information for all features present within a set of analysis.
#'
#' This class provides a way to store intensity, retention times, \emph{m/z} and other data for all features in a set of
#' analyses. The class is \code{virtual} and derived objects are created by 'feature finders' such as
#' \code{findFeaturesOpenMS}, \code{findFeaturesXCMS} and \code{findFeaturesBruker}.
#'
#' @param obj,x,object \code{features} object to be accessed
#'
#' @seealso \code{\link{findFeatures}}
#'
#' @slot features List of features per analysis file. Use the \code{featureTable} method for access.
#' @slot analysisInfo A \code{data.table} with the \link[=analysis-information]{analysis information}. Use the
#'   \code{analysisInfo} method for access.
#' @slot featureQualityNames Character vector with the names of the chromatographic peak quality metrics that are
#'   present.
#' @slot hasIMS A \code{logical} that is \code{TRUE} if the features object contain mobility/CCS information. Use the
#'   \code{hasIMS} method for access.
#' @slot fromIMS A \code{logical} that is \code{TRUE} if the features object was directly created from IMS data
#'   (\emph{i.e.} direct mobility assignment workflow). Use the \code{fromIMS} method for access.
#'
#' @templateVar seli analyses
#' @templateVar selOrderi analyses()
#' @templateVar del TRUE
#' @templateVar deli analyses
#' @templateVar delj features
#' @templateVar deljtype numeric index (row) of the feature
#' @templateVar delfwhat analysis
#' @templateVar delfa the feature table (a \code{data.table}), the analysis name
#' @templateVar delfr the feature indices (rows) to be removed (specified as an \code{integer} or \code{logical} vector)
#' @templateVar dollarOpName analysis
#' @template sub_sel_del-args
#'
#' @param retMin Plot retention time in minutes (instead of seconds).
#' @param title Character string used for title of the plot. If \code{NULL} a title will be automatically generated.
#' @param showLegend Plot a legend if TRUE.
#' @template plot-lim
#' @param \dots For \code{delete}: passed to the function specified as \code{j}.
#'
#'   For \code{plotTICs} and \code{plotBPCs}: further arguments passed to \code{\link[graphics]{plot}}.
#'
#'   \setsPassedArgs1{features}
#'
#' @author Rick Helmus <\email{r.helmus@@uva.nl}> and Ricardo Cunha <\email{cunha@@iuta.de}> (\code{getTICs},
#'   \code{getBPCs}, \code{plotTICs} and \code{plotBPCs} functions)
#'
#' @templateVar class features
#' @template class-hierarchy
#'
#' @export
features <- setClass("features",
                     slots = c(features = "list", analysisInfo = "data.table", featureQualityNames = "character",
                               hasIMS = "logical", fromIMS = "logical"),
                     contains = c("VIRTUAL", "workflowStep"))

.featuresJSONSchema <- list(
    class = "features",
    version = 1L,
    description = "Feature tables and analysis metadata.",
    include = NULL,
    fields = list(features = "table-list", analysisInfo = "table", featureQualityNames = "character",
                  hasIMS = "logical", fromIMS = "logical", algorithm = "string"),
    optional = c("featureQualityNames", "hasIMS", "fromIMS"),
    tables = list(
        features = list(columns = list(ID = list(type = "character", optional = FALSE),
                                       ret = list(type = "double", optional = FALSE),
                                       retmin = list(type = "double", optional = FALSE),
                                       retmax = list(type = "double", optional = FALSE),
                                       mz = list(type = "double", optional = FALSE),
                                       mzmin = list(type = "double", optional = FALSE),
                                       mzmax = list(type = "double", optional = FALSE),
                                       intensity = list(type = "double", optional = FALSE),
                                       area = list(type = "double", optional = FALSE)),
                        additional = TRUE, validate = function(tab, fields, name)
                        {
                            ai <- fields$analysisInfo
                            if (!is.null(ai) && nrow(ai) > 0 && !is.null(fields$features))
                            {
                                anas <- ai$analysis
                                if (!setequal(names(fields$features), anas))
                                    stop("Names of ", name, " (", paste(names(fields$features), collapse = ", "),
                                         ") do not match the analyses in analysisInfo (", paste(anas, collapse = ", "), ")",
                                         call. = FALSE)
                            }
                            invisible(NULL)
                        }),
        analysisInfo = list(columns = list(analysis = list(type = "character", optional = FALSE),
                                           replicate = list(type = "character", optional = FALSE),
                                           blank = list(type = "character", optional = FALSE)), additional = TRUE)
    )
)
.featuresJSONMapping <- list(
    features = list(get = function(x) x@features, set = function(x, v) { x@features <- v; x }),
    analysisInfo = list(get = function(x) x@analysisInfo, set = function(x, v) { x@analysisInfo <- v; x }),
    featureQualityNames = list(get = function(x) x@featureQualityNames, set = function(x, v) { x@featureQualityNames <- v; x }),
    hasIMS = list(get = function(x) x@hasIMS, set = function(x, v) { x@hasIMS <- v; x }),
    fromIMS = list(get = function(x) x@fromIMS, set = function(x, v) { x@fromIMS <- v; x }),
    algorithm = list(get = function(x) x@algorithm, set = function(x, v) { x@algorithm <- v; x })
)

setMethod("initialize", "features", function(.Object, ...)
{
    .Object <- callNextMethod(.Object, ...)
    .Object@features <- makeEmptyListNamed(.Object@features)
    if (length(.Object@hasIMS) == 0)
        .Object@hasIMS <- FALSE # initialize
    if (length(.Object@fromIMS) == 0)
        .Object@fromIMS <- FALSE # the case for most algorithms, so default to FALSE
    return(.Object)
})

setMethod("clearMobilities", "features", function(obj)
{
    if (!hasIMS(obj))
        return(obj)
    
    featureTable(obj) <- lapply(featureTable(obj), function(ft)
    {
        ft <- copy(ft)
        ft <- removeDTColumnsIfPresent(ft, c("mobility", "CCS", "ims_precursor_ID", "mobmin", "mobmax"))
        mob_cols <- grep("^mob_", names(ft), value = TRUE)
        if (length(mob_cols) > 0)
            ft <- ft[, (mob_cols) := NULL]
        return(ft)
    })
    
    obj@hasIMS <- FALSE
    return(obj)
})

#' @describeIn features Obtain total number of features.
#' @export
setMethod("length", "features", function(x)
{
    if (length(x@features) == 0 || !any(lengths(x@features) != 0))
        return(0)
    return(sum(sapply(x@features[lengths(x@features) > 0], nrow)))
})

#' @describeIn features Shows summary information for this object.
#' @export
setMethod("show", "features", function(object)
{
    callNextMethod(object)
    ftcounts <- if (length(object@features) > 0) sapply(object@features, nrow) else 0
    printf("Total feature count: %d\n", sum(ftcounts))
    printf("Average feature count/analysis: %.0f\n", if (length(object) > 0) sum(ftcounts) / nrow(analysisInfo(object)) else 0)
    printf("Least features: %s\n", names(object)[which.min(ftcounts)])
    printf("Most features: %s\n", names(object)[which.max(ftcounts)])
    printf("Has IMS data: %s\n", if (hasIMS(object)) "yes" else "no")
    showAnaInfo(analysisInfo(object))
})

#' @describeIn features Get table with feature information
#'
#' @return \code{featureTable}: A \code{list} containing a
#'   \code{\link{data.table}} for each analysis with feature data
#'
#' @export
setMethod("featureTable", "features", function(obj) obj@features)

setReplaceMethod("featureTable", "features", function(obj, value)
{
    # UNDONE: verify value
    obj@features <- value
    return(obj)
})

setMethod("reorderAnalyses", "features", function(obj, anas)
{
    anaInfo <- analysisInfo(obj)
    order <- match(anas, anaInfo$analysis)
    stopifnot(length(order) == nrow(anaInfo) && !anyNA(order))
    
    obj@analysisInfo <- anaInfo[order]
    featureTable(obj) <- featureTable(obj)[order]
    
    return(obj)
})

#' @describeIn features Get analysis information
#' @param df If \code{TRUE} then the returned value is a \code{data.frame}, otherwise a \code{data.table}.
#' @return \code{analysisInfo}: The \link[=analysis-information]{analysis information} of this \code{features} object.
#' @export
setMethod("analysisInfo", "features", function(obj, df = FALSE)
{
    checkmate::assertFlag(df)
    return(if (df) as.data.frame(obj@analysisInfo) else obj@analysisInfo)
})

#' @describeIn features Returns the present chromatographic peak quality and score names for features.
#' @param scores If \code{TRUE} the score names are returned, otherwise the quality names.
#' @param totScore If \code{TRUE} (and \code{scores=TRUE}) then the name of the total score is included.
#' @export
setMethod("getFeatureQualityNames", "features", function(obj, scores = FALSE, totScore = TRUE)
{
    aapply(checkmate::assertFlag, . ~ scores + totScore)
    ret <- obj@featureQualityNames
    if (scores)
    {
        ret <- paste0(ret, "Score")
        if (totScore)
            ret <- c(ret, "totalScore")
    }
    return(ret)
})

#' @describeIn features Modifies analysis information
#' @templateVar class features
#' @template analysisInfo-set
#' @param value A \code{data.frame} or \code{data.table} with the new analysis information.
#' @export
setReplaceMethod("analysisInfo", "features", function(obj, value)
{
    checkmate::assertDataFrame(value)
    
    oldAnaInfo <- analysisInfo(obj)
    
    if (nrow(oldAnaInfo) > nrow(value))
    {
        stop("Cannot remove analyses when changing the analysis information. Please subset the object instead.",
             call. = FALSE)
    }
    if (nrow(oldAnaInfo) < nrow(value))
        stop("Cannot add analyses.", call. = FALSE)
    if (!setequal(oldAnaInfo$analysis, value$analysis))
        stop("Cannot modify analysis column.", call. = FALSE)

    if (!checkmate::testNames(value$analysis, identical.to = oldAnaInfo$analysis)) # re-ordered?
        obj <- reorderAnalyses(obj, value$analysis)
    
    obj@analysisInfo <- assertAndPrepareAnaInfo(value)
    
    return(obj)
})

#' @templateVar class features
#' @templateVar what analyses
#' @template strmethod
#' @export
setMethod("analyses", "features", function(obj) analysisInfo(obj)$analysis)

#' @templateVar class features
#' @templateVar what replicates
#' @template strmethod
#' @export
setMethod("replicates", "features", function(obj) unique(analysisInfo(obj)$replicate))

#' @describeIn features Returns \code{TRUE} if the features object has mobility information.
#' @export
setMethod("hasIMS", "features", function(obj) obj@hasIMS)

#' @describeIn features Returns \code{TRUE} if the features object was directly created from IMS data.
#' @export
setMethod("fromIMS", "features", function(obj) obj@fromIMS)

#' @describeIn features Returns all feature data in a table.
#' @export
setMethod("as.data.table", "features", function(x) rbindlist(featureTable(x), idcol = "analysis", fill = TRUE))

#' @describeIn features Performs common rule based filtering of features. Note
#'   that this (and much more) functionality is also provided by the
#'   \code{filter} method defined for \code{\link{featureGroups}}. However,
#'   filtering a \code{features} object may be useful to avoid grouping large
#'   amounts of features.
#' @templateVar feat TRUE
#' @template feat-filter-args
#' @template IMSRangeParams-arg
#' @export
setMethod("filter", "features", function(obj, absMinIntensity = NULL, relMinIntensity = NULL,
                                         retentionRange = NULL, mzRange = NULL, mzDefectRange = NULL,
                                         chromWidthRange = NULL, IMSRangeParams = NULL, qualityRange = NULL,
                                         negate = FALSE)
{
    ac <- checkmate::makeAssertCollection()
    aapply(checkmate::assertNumber, . ~ absMinIntensity + relMinIntensity, lower = 0, finite = TRUE,
           null.ok = TRUE, fixed = list(add = ac))
    aapply(assertRange, . ~ retentionRange + mzRange + mzDefectRange + chromWidthRange, null.ok = TRUE,
           fixed = list(add = ac))
    assertIMSRangeParams(IMSRangeParams, null.ok = TRUE, add = ac)
    assertScoreRange(qualityRange, c(getFeatureQualityNames(obj),
                                     getFeatureQualityNames(obj, scores = TRUE)), add = ac)
    checkmate::assertFlag(negate, add = ac)
    checkmate::reportAssertions(ac)

    if (!is.null(IMSRangeParams) && !hasIMS(obj))
        stop("Cannot apply IMS Range filter: no mobilities assigned", call. = FALSE)
    
    if (length(obj) == 0)
        return(obj)

    oldn <- length(obj)

    hash <- makeHash(obj, absMinIntensity, relMinIntensity, retentionRange, mzRange, mzDefectRange, chromWidthRange,
                     IMSRangeParams, qualityRange, negate)
    cache <- loadCacheData("filterFeatures", hash)
    if (!is.null(cache))
        obj <- cache
    else
    {
        absIntPred <- if (!negate) function(x) x >= absMinIntensity else function(x) x < absMinIntensity
        relIntPred <- if (!negate) function(x, m) (x / m) >= relMinIntensity else function(x, m) (x / m) < relMinIntensity
        rangePred <- function(x, range) numGTE(x, range[1]) & numLTE(x, range[2])
        if (negate)
            rangePred <- Negate(rangePred)
        scorePred <- function(scTab, qr)
        {
            qualsOK <- scTab[, Map(.SD, qr, f = `%inrange%`), by = seq_len(nrow(scTab))]
            qualsOK <- qualsOK[, -1] # remove dummy by column
            if (negate)
                qualsOK[, keep := any(!unlist(.SD)), by = seq_len(nrow(qualsOK))]
            qualsOK[, keep := all(unlist(.SD)), by = seq_len(nrow(qualsOK))]
            return(qualsOK$keep)
        }

        obj <- delete(obj, j = function(ft, ...)
        {
            ft <- copy(ft)
            ft[, keep := TRUE]
            
            if (!is.null(absMinIntensity))
                ft[, keep := absIntPred(intensity)]
            
            if (!is.null(relMinIntensity))
            {
                maxInt <- max(ft$intensity)
                ft[keep == TRUE, keep := relIntPred(intensity, maxInt)]
            }
            
            if (!is.null(retentionRange))
                ft[keep == TRUE, keep := rangePred(ret, retentionRange)]
            
            if (!is.null(mzRange))
                ft[keep == TRUE, keep := rangePred(mz, mzRange)]
            
            if (!is.null(mzDefectRange))
                ft[keep == TRUE, keep := rangePred(mz - floor(mz), mzDefectRange)]
            
            if (!is.null(chromWidthRange))
                ft[keep == TRUE, keep := rangePred(retmax - retmin, chromWidthRange)]

            if (!is.null(IMSRangeParams))
            {
                if (is.null(ft[["CCS"]]) && IMSRangeParams$param == "CCS")
                    stop("Cannot apply IMS Range filter: no CCS values assigned", call. = FALSE)
                
                vals <- ft[[IMSRangeParams$param]]
                if (IMSRangeParams$mzRelative)
                    vals <- vals / ft$mz
                
                ft[keep == TRUE, keep := rangePred(vals, c(IMSRangeParams$lower, IMSRangeParams$upper))]
            }
            
            if (!is.null(qualityRange))
                ft[keep == TRUE, keep := scorePred(.SD, qualityRange), .SDcols = names(qualityRange)]
            
            return(!ft$keep)
        })
        
        saveCacheData("filterFeatures", obj, hash)
    }

    newn <- length(obj)
    printf("Done! Filtered %d (%.2f%%) features. Remaining: %d\n", oldn - newn, if (oldn == 0) 0 else (1-(newn/oldn))*100, newn)

    return(obj)
})

#' @export
setMethod("filterP", "features", function(obj, param = NULL, ...)
{
    param <- prepAndVerifyParamForCall(param, "FilterFeaturesParam", ...)
    param <- param[names(param) != "sets"]
    do.call(filter, c(list(obj), param))
})

#' @describeIn features Subset on analyses.
#' @templateVar ex fList
#' @template feat-subset
#' @export
setMethod("[", c("features", "ANY", "missing", "missing"), function(x, i, j, ..., ni, reorder = FALSE, drop = TRUE)
{
    checkmate::assertFlag(reorder)
    env <- parent.frame()
    x <- doSubsetFeaturesByAna(x, i, ni, reorder = reorder, env = env)
    return(x)
})

#' @describeIn features Extract a feature table for an analysis.
#' @export
setMethod("[[", c("features", "ANY", "missing"), function(x, i)
{
    assertExtractArg(i)
    return(x@features[[i]])
})

#' @describeIn features Extract a feature table for an analysis.
#' @export
setMethod("$", "features", function(x, name)
{
    eval(substitute(x@features$NAME_ARG, list(NAME_ARG = name)))
})

#' @templateVar where features
#' @templateVar what features
#' @template delete
#' @export
setMethod("delete", "features", function(obj, i = NULL, j = NULL, ...)
{
    ac <- checkmate::makeAssertCollection()
    i <- assertDeleteArgAndToChr(i, analyses(obj), add = ac)
    checkmate::assert(
        checkmate::checkIntegerish(j, any.missing = FALSE, null.ok = TRUE),
        checkmate::checkFunction(j, null.ok = TRUE),
        .var.name = "j"
    )
    checkmate::reportAssertions(ac)

    if (length(i) == 0 || (!is.null(j) && length(j) == 0))
      return(obj) # nothing to remove...
    
    # UNDONE: NULL for i and j will remove all?
    
    # i = NULL; j = vector: remove from all analyses
    # i = vector; j = NULL: remove specified analyses
    # j = function: remove specific features from given analyses (or all analyses if i=NULL)
    
    if (!is.function(j))
    {
        if (is.null(j))
            obj@features <- obj@features[setdiff(analyses(obj), i)]
        else
        {
            obj@features[i] <- lapply(obj@features[i], function(ft)
            {
                inds <- j[j <= nrow(ft)]
                return(if (length(inds) > 0) ft[-inds] else ft)
            })
        }
    }
    else
    {
        obj@features[i] <- Map(obj@features[i], i, f = function(ft, ana)
        {
            rm <- j(ft, ana, ...)
            if (is.logical(rm))
                return(ft[!rm])
            return(ft[setdiff(seq_len(nrow(ft)), rm)])
        })
    }
    obj@analysisInfo <- obj@analysisInfo[analysis %in% names(obj@features)]
    
    return(obj)
})

#' @describeIn features Calculates peak qualities for each feature. Please see the
#'   \code{\link[=feature-quality]{featureQualities}} function and \pkg{MetaClean} publication (referenced below) for
#'   more details. For each metric, an additional score is calculated by normalizing all feature values (unless the
#'   quality metric definition has a fixed range) and scale from \samp{0} (worst) to \samp{1} (best). Then, a
#'   \verb{totalScore} for each feature is calculated by the (weighted) sum of all score values.
#'
#' @param weights A named \code{numeric} vector that defines the weight for each score to calculate the
#'   \verb{totalScore}. The names of the vector follow the score names. Unspecified weights are defaulted to \samp{1}.
#'   Example: \code{weights=c(ApexBoundaryRatioScore=0.5, GaussianSimilarityScore=2)}.
#' @param flatnessFactor Passed to \pkg{MetaClean} as the \code{flatness.factor} argument to
#'   \code{\link[MetaClean]{calculateJaggedness}} and \code{\link[MetaClean]{calculateModality}}.
#' @param featureQualities Specifies which feature qualities to calculate. Can be \code{NULL} (default, calculates all
#'   qualities), a \code{character} vector with names of qualities to calculate (e.g., \code{c("FWHM2Base",
#'   "Symmetry")}), or a \code{list} of custom quality definitions. See the
#'   \code{\link[=feature-quality]{featureQualities}} function for more details.
#'
#' @template EICParams-arg
#' @template parallel-arg
#'
#' @templateVar what \code{calculatePeakQualities} and TIC/BPC related functions
#' @template uses-msdata
#'
#' @references \insertRef{Chetnik2020}{patRoon}
#'
#' @return \code{calculatePeakQualities} returns a modified object amended with peak qualities and scores.
#'
#' @note For \code{calculatePeakQualities}: sometimes \pkg{MetaClean} may return \code{NA} for the \emph{Gaussian
#'   Similarity} and \emph{Symmetry} metrics, in which case it will be set to \samp{0}.
#' @export
setMethod("calculatePeakQualities", "features", function(obj, weights, flatnessFactor, featureQualities = NULL,
                                                         EICParams = getDefEICParams(window = 0), parallel = TRUE)
{
    checkPackage("MetaClean")
    
    if (length(obj) == 0)
        return(obj) # nothing to do...
    
    ac <- checkmate::makeAssertCollection()
    assertFeatureQualities(featureQualities, null.ok = TRUE, add = ac)
    checkmate::assertNumeric(weights, finite = TRUE, any.missing = FALSE, min.len = 1, names = "unique",
                             null.ok = TRUE, add = ac)
    checkmate::assertNumber(flatnessFactor, add = ac)
    assertEICParams(EICParams, add = ac)
    checkmate::assertFlag(parallel, add = ac)
    checkmate::reportAssertions(ac)
    
    featQualities <- if (!is.list(featureQualities)) featureQualities(featureQualities) else featureQualities
    featQualityNames <- names(featQualities)
    featScoreNames <- paste0(featQualityNames, "Score")
    
    if (!is.null(weights))
        checkmate::assertNames(names(weights), subset.of = featScoreNames)
    
    hash <- makeHash(obj, weights, flatnessFactor, featQualities)
    cd <- loadCacheData("calculatePeakQualities", hash)
    if (!is.null(cd))
        return(cd)
    
    EICs <- getFeatureEIXs(obj, "EIC", EIXParams = EICParams)
    
    # HACK HACK HACK: MetaClean::calculateGaussianSimilarity needs to have
    # xcms::SSgauss attached
    # based on https://stackoverflow.com/a/36611896
    eg <- new.env()
    eg$SSgauss <- xcms::SSgauss
    withr::local_environment(eg)
    
    doCalcs <- function(ft, eic, fq, fqn, fsn, flatf)
    {
        ft <- copy(ft)
        
        if (nrow(ft) == 0)
            ft[, c(fqn, fsn) := numeric()]
        else
        {
            eicat <- attr(eic, "allXValues")
            ft[, (fqn) := rbindlist(Map(patRoon:::calcFeatQualities, ret, retmin, retmax, intensity, eic,
                                                     MoreArgs = list(featQualities = fq,
                                                                     featQualityNames = fqn, EICAT = eicat,
                                                                     flatnessFactor = flatf)))]
            ft[, (fsn) := Map(patRoon:::scoreFeatQuality, fq, .SD), .SDcols = fqn]
        }
        return(ft)
    }
    
    printf("Calculating feature peak qualities and scores...\n")

    fTable <- doMap(parallel, featureTable(obj)[names(EICs)], EICs, f = doCalcs,
                    MoreArgs = list(featQualities, featQualityNames, featScoreNames, flatnessFactor))
    
    if (!is.null(weights))
    {
        weights[setdiff(featScoreNames, names(weights))] <- 1
        weights <- weights[featScoreNames]
    }
    
    fTable <- lapply(fTable, function(ft)
    {
        wft <- ft[, featScoreNames, with = FALSE]
        if (!is.null(weights))
            wft[, names(wft) := Map("*", .SD, weights)]
      
        if (parallel)
            setDT(ft)
        set(ft, j = "totalScore", value = rowSums(wft, na.rm = TRUE))
    })

    featureTable(obj) <- fTable
    obj@featureQualityNames <- featQualityNames
    
    saveCacheData("calculatePeakQualities", obj, hash)
    
    return(obj)
})

#' @export
setMethod("calculatePeakQualitiesP", "features", function(obj, param = NULL, ...)
{
    # Only pass parameters that the features method accepts
    paramList <- prepAndVerifyParamForCall(param, "CalculatePeakQualitiesParam", ...)
    paramList <- paramList[names(paramList) %in% c("weights", "flatnessFactor", "featureQualities", "EICParams", "parallel")]
    do.call(calculatePeakQualities, c(list(obj), paramList))
})

#' @describeIn features Obtain the total ion chromatogram/s (TICs) of the analyses.
#' @inheritParams getTICs,data.frame-method
#' @export
setMethod("getTICs", "features", function(obj, retentionRange = NULL, MSLevel = 1)
{
    getTICs(analysisInfo(obj), retentionRange, MSLevel)
})


#' @describeIn features Obtain the base peak chromatogram/s (BPCs) of the analyses.
#' @export
setMethod("getBPCs", "features", function(obj, retentionRange = NULL, MSLevel = 1)
{
    getBPCs(analysisInfo(obj), retentionRange, MSLevel)
})


#' @describeIn features Plots the TICs of the analyses.
#' @export
setMethod("plotTICs", "features", function(obj, retentionRange = NULL, MSLevel = 1, retMin = FALSE, title = NULL, 
                                           groupBy = NULL, showLegend = TRUE, xlim = NULL,  ylim = NULL, ...)
{
    plotTICs(analysisInfo(obj), retentionRange, MSLevel, retMin, title, groupBy, showLegend, xlim, ylim, ...)
})


#' @describeIn features Plots the BPCs of the analyses.
#' @export
setMethod("plotBPCs", "features", function(obj, retentionRange = NULL, MSLevel = 1, retMin = FALSE, title = NULL,
                                           groupBy = NULL, showLegend = TRUE, xlim = NULL,  ylim = NULL, ...)
{
    plotBPCs(analysisInfo(obj), retentionRange, MSLevel, retMin, title, groupBy, showLegend, xlim, ylim, ...)
})

#' @describeIn getEICs-methods Generates EICs for all (or selected) features (method for \code{features}).
#' @export
setMethod("getEICs", "features", function(obj, analysis = analyses(obj), EICParams = getDefEICParams(), output = "fill")
{
    ac <- checkmate::makeAssertCollection()
    checkmate::assertSubset(analysis, analyses(obj), add = ac)
    assertEICParams(EICParams, add = ac)
    checkmate::assertChoice(output, c("fill", "pad", "raw"), add = ac)
    checkmate::reportAssertions(ac)
    
    ret <- getFeatureEIXs(obj, "EIC", analysis = analysis, EIXParams = EICParams, MSLevel = 1,
                          mode = if (output == "raw") "full" else "simple", pad = output == "pad")
    if (output == "fill")
        ret <- doFillEICOutput(ret)
    
    return(ret)
})


#' Finding features
#'
#' Automatically find features.
#'
#' Several functions exist to collect features (\emph{i.e.} retention and MS information that represent potential
#' compounds) from a set of analyses. All 'feature finders' return an object derived from the \code{\link{features}}
#' base class. The next step in a general workflow is to group and align these features across analyses with
#' \code{\link{groupFeatures}}. Note that some feature finders have a plethora of options which sometimes may have a
#' large effect on the quality of results. Fine-tuning parameters is therefore important, and the optimum is largely
#' dependent upon applied analysis methodology and instrumentation.
#'
#' @param verbose If set to \code{FALSE} then no text output is shown.
#' @param \dots Further parameters passed to the selected feature finding algorithms.
#'
#' @template analysisInfo-arg
#'
#' @templateVar func findFeatures
#' @templateVar what find features
#' @templateVar ex1 findFeaturesOpenMS
#' @templateVar ex2 findFeaturesXCMS
#' @templateVar algos bruker,openms,xcms,xcms3,envipick,sirius,kpic2,safd,piek
#' @templateVar algosSuffix Bruker,OpenMS,XCMS,XCMS3,EnviPick,SIRIUS,KPIC2,SAFD,Piek
#' @templateVar ret features
#' @template generic-algo
#'
#' @template centroid_note
#'
#' @return An object of a class which is derived from \code{\link{features}}.
#'
#' @export
findFeatures <- function(obj, algorithm, ..., verbose = TRUE)
{
    ac <- checkmate::makeAssertCollection()
    obj <- assertAndPrepareAnaInfo(obj, add = ac)
    checkmate::assertChoice(algorithm, c("bruker", "openms", "xcms", "xcms3", "envipick", "sirius", "kpic2", "safd",
                                         "piek"), add = ac)
    checkmate::assertFlag(verbose, add = ac)
    checkmate::reportAssertions(ac)

    f <- switch(algorithm,
                bruker = findFeaturesBruker,
                openms = findFeaturesOpenMS,
                xcms = findFeaturesXCMS,
                xcms3 = findFeaturesXCMS3,
                envipick = findFeaturesEnviPick,
                sirius = findFeaturesSIRIUS,
                kpic2 = findFeaturesKPIC2,
                safd = findFeaturesSAFD,
                piek = findFeaturesPiek)

    f(obj, ..., verbose = verbose)
}

# NOTE: obj is not dispatched, we only want to pass through here so it works with both anaInfo and workflow input
setMethod("findFeaturesP", c("ANY", "character"), function(obj, param, ...)
{
    checkmate::assertChoice(param, c("openms", "xcms3", "envipick", "sirius", "kpic2", "safd", "piek"))
    
    f <- switch(param,
                bruker = findFeaturesPBruker,
                openms = findFeaturesPOpenMS,
                xcms3 = findFeaturesPXCMS3,
                envipick = findFeaturesPEnviPick,
                sirius = findFeaturesPSIRIUS,
                kpic2 = findFeaturesPKPIC2,
                safd = findFeaturesPSAFD,
                piek = findFeaturesPPiek)
    
    f(obj, ...)
})

#' Import features
#'
#' Generic function to import features produced by other software.
#'
#' @templateVar func importFeatures
#' @templateVar what import features
#' @templateVar ex1 importFeaturesXCMS3
#' @templateVar ex2 importFeaturesTable
#' @templateVar algosSuffix XCMS,XCMS3,KPIC2,SIRIUS,Table,EnviMass
#' @templateVar ret features
#' @templateVar noParam TRUE
#' @template generic-algo
#'
#' @param input The input object or path that should be imported. See the algorithm specific functions for more details.
#' @param type What type of data should be imported: \code{"xcms"}, \code{"xcms3"}, \code{"kpic2"}, \code{"sirius"},
#'   \code{"table"}, or \code{"envimass"}.
#' @param \dots Further arguments passed to the selected import algorithm function.
#'
#' @inherit findFeatures return
#'
#' @seealso \code{\link{findFeatures}} to find new features.
#'
#' @export
importFeatures <- function(input, type, ...)
{
    f <- switch(type,
                xcms = importFeaturesXCMS,
                xcms3 = importFeaturesXCMS3,
                kpic2 = importFeaturesKPIC2,
                table = importFeaturesTable,
                envimass = importFeaturesEnviMass,
                sirius = importFeaturesSIRIUS,
                stop("Invalid algorithm! Should be: xcms, xcms3, kpic2, sirius, table or envimass"))

    f(input, ...)
}
