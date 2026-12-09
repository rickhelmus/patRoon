# SPDX-FileCopyrightText: 2016-2026 Rick Helmus <r.helmus@uva.nl>
#
# SPDX-License-Identifier: GPL-3.0-only

#' @include features.R
NULL

#' @rdname features-class
#' @export
featuresXCMS <- setClass("featuresXCMS", slots = list(xs = "ANY"), contains = "features")

setMethod("initialize", "featuresXCMS",
          function(.Object, ...) callNextMethod(.Object, algorithm = "xcms", ...))

.featuresXCMSSchema <- list(
    class = "featuresXCMS",
    version = 1L,
    description = "Features identified by XCMS (legacy interface).",
    include = "features",
    fields = list(xs = "any"),
    optional = "xs",
    tables = list()
)
.featuresXCMSMapping <- list(
    xs = list(get = function(x) x@xs, set = function(x, v) { x@xs <- v; x })
)

setMethod("reorderAnalyses", "featuresXCMS", function(obj, anas)
{
    obj <- callNextMethod()
    obj@xs <- obj@xs[, anas]
    return(obj)
})

#' @rdname features-class
#' @export
setReplaceMethod("analysisInfo", "featuresXCMS", function(obj, value)
{
    obj <- callNextMethod()
    xcms::sampclass(obj@xs) <- analysisInfo(obj)$replicate # sync
    return(obj)
})

#' @rdname features-class
#' @export
setMethod("delete", "featuresXCMS", function(obj, i = NULL, j = NULL, ...)
{
    old <- obj
    obj <- callNextMethod()
    
    if (!hasIMS(obj))
    {
        # simple ana subset
        if (is.null(j) && !setequal(analyses(old), analyses(obj)))
            obj@xs <- obj@xs[, analyses(old) %in% analyses(obj)]
        else if (!is.null(j)) # sync features
        {
            # NOTE: we can only do this currently when the XCMS feature are sorted by analysis, which is not the case eg
            # when fillPeaks() has been used. If unsorted, then there is no easy way to relate back patRoon features with
            # XCMSSet features. For now we just don't update the object, and create a new object in getXCMSSet() if it's out
            # of sync.
            if (!is.unsorted(xcms::peaks(old@xs)[, "sample"]))
                xcms::peaks(obj@xs) <- xcms::peaks(obj@xs)[getKeptXCMSPeakInds(old, obj, obj@xs), , drop = FALSE]
        }            
    }
    
    return(obj)
})

#' Find features using XCMS (old interface)
#'
#' Uses the legacy \code{\link[xcms]{xcmsSet}} function from the \pkg{xcms} package to find features.
#'
#' @templateVar algo XCMS
#' @templateVar do automatically find features
#' @templateVar generic findFeatures
#' @templateVar algoParam xcms
#' @template algo_generator
#'
#' @details This function uses the legacy interface of \pkg{xcms}. It is recommended to use
#'   \code{\link{findFeaturesXCMS3}} instead.
#'
#'   The file format of analyses must be \code{mzML} or \code{mzXML}.
#'
#' @template centroid_note_mandatory
#'
#' @inheritParams findFeatures
#'
#' @param method The method setting used by XCMS peak finding, see \code{\link[xcms:findPeaks-methods]{xcms::findPeaks}}
#' @param \dots Further parameters passed to \code{\link[xcms]{xcmsSet}}.
#'
#' @references \addCitations{xcms}
#'
#' @inherit findFeatures return
#'
#' @seealso \code{\link{findFeaturesXCMS3}}
#'
#' @export
findFeaturesXCMS <- function(analysisInfo, method = "centWave", ..., verbose = TRUE)
{
    ac <- checkmate::makeAssertCollection()
    analysisInfo <- assertAndPrepareAnaInfo(analysisInfo, fileTypes = "centroid", add = ac)
    checkmate::assertString(method, min.chars = 1, add = ac)
    checkmate::assertFlag(verbose, add = ac)
    checkmate::reportAssertions(ac)

    files <- getCentroidedMSFilesFromAnaInfo(analysisInfo)
    
    hash <- makeHash(analysisInfo[, c("analysis", "path_centroid", "replicate"), with = FALSE], do.call(makeFileHash, as.list(files)),
                     method, list(...))
    cachef <- loadCacheData("featuresXCMS", hash)
    if (!is.null(cachef))
        return(cachef)

    if (verbose)
        printf("Finding features with XCMS for %d analyses ...\n", nrow(analysisInfo))

    if (verbose)
        xs <- xcms::xcmsSet(files, analysisInfo$analysis, analysisInfo$replicate, method = method, ...)
    else
        suppressMessages(xs <- xcms::xcmsSet(files, analysisInfo$analysis, analysisInfo$replicate, method = method, ...))

    ret <- importFeaturesXCMS(xs, analysisInfo)

    saveCacheData("featuresXCMS", ret, hash)

    if (verbose)
    {
        printf("Done!\n")
        printFeatStats(ret@features)
    }

    return(ret)
}

#' Imports features from XCMS (old interface)
#'
#' Imports feature data generated with the legacy \code{\link[xcms]{xcmsSet}} function from the \pkg{xcms} package.
#'
#' @templateVar algo XCMS
#' @templateVar generic importFeatures
#' @templateVar algoParam xcms
#' @template algo_importer
#'
#' @param input An \code{\link{xcmsSet}} object.
#' 
#' @template analysisInfo-arg
#' 
#' @inherit findFeaturesXCMS references
#' @inherit importFeatures return
#'
#' @seealso \code{\link{importFeaturesXCMS3}}
#'
#' @export
importFeaturesXCMS <- function(input, analysisInfo)
{
    ac <- checkmate::makeAssertCollection()
    checkmate::assertClass(input, "xcmsSet", add = ac)
    analysisInfo <- assertAndPrepareAnaInfo(analysisInfo, fileTypes = "centroid", add = ac)
    checkmate::reportAssertions(ac)

    feat <- importXCMSPeaks(xcms::peaks(input), analysisInfo)

    return(featuresXCMS(xs = input, features = feat, analysisInfo = analysisInfo))
}
