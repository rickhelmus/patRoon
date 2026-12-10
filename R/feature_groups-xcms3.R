# SPDX-FileCopyrightText: 2016-2026 Rick Helmus <r.helmus@uva.nl>
#
# SPDX-License-Identifier: GPL-3.0-only

#' @include main.R
#' @include feature_groups.R
#' @include feature_groups-xcms3-param.R
NULL

#' @rdname featureGroups-class
#' @export
featureGroupsXCMS3 <- setClass("featureGroupsXCMS3", slots = c(xdata = "ANY"), contains = "featureGroups")

setMethod("initialize", "featureGroupsXCMS3",
          function(.Object, ...) callNextMethod(.Object, algorithm = "xcms3", ...))

.featureGroupsXCMS3Schema <- list(
    class = "featureGroupsXCMS3",
    version = 1L,
    description = "Feature groups obtained with XCMS (new interface).",
    include = "featureGroups",
    fields = list(xdata = "any"),
    optional = "xdata",
    tables = list()
)
.featureGroupsXCMS3Mapping <- list(
    xdata = list(get = function(x) x@xdata, set = function(x, v) { x@xdata <- v; x })
)


#' Group features using XCMS (new interface)
#'
#' Uses the new \code{xcms3} interface from the \pkg{xcms} package to find features.
#'
#' @templateVar algo XCMS3
#' @templateVar do group features
#' @templateVar generic groupFeatures
#' @templateVar algoParam xcms3
#' @template algo_generator
#' 
#' @details Grouping of features and alignment of their retention times are performed with the
#'   \code{\link[xcms:groupChromPeaks]{xcms::groupChromPeaks}} and \code{\link[xcms:adjustRtime]{xcms::adjustRtime}}
#'   functions, respectively. Both of these functions support an extensive amount of parameters that modify their
#'   behavior and may therefore require optimization.
#'
#' @template feat-arg
#' @template rtalign-arg
#' @template loadrawdata-arg
#'
#' @param groupParam,retAlignParam parameter object that is directly passed to
#'   \code{\link[xcms:groupChromPeaks]{xcms::groupChromPeaks}} and \code{\link[xcms:adjustRtime]{xcms::adjustRtime}},
#'   respectively.
#' @param preGroupParam grouping parameters applied when features are grouped \emph{prior} to alignment (only with peak
#'   groups alignment).
#'
#' @inheritParams groupFeatures
#'
#' @inherit groupFeatures return
#'
#' @template sets-loadrawdata-RTalign-note
#'
#' @references \addCitations{xcms}
#'
#' @templateVar what groupFeaturesXCMS3
#' @templateVar cl features
#' @template main-rd-method
#' @export
setMethod("groupFeaturesXCMS3", "features", function(feat, rtalign = TRUE, loadRawData = TRUE,
                                                     groupParam = xcms::PeakDensityParam(sampleGroups = analysisInfo(feat)$replicate),
                                                     preGroupParam = groupParam,
                                                     retAlignParam = xcms::ObiwarpParam(), verbose = TRUE)
{
    # UNDONE: aligning gives XCMS errors when multithreading

    ac <- checkmate::makeAssertCollection()
    checkmate::assertClass(feat, "features", add = ac)
    aapply(checkmate::assertFlag, . ~ rtalign + loadRawData, fixed = list(add = ac))
    aapply(assertS4, . ~ groupParam + preGroupParam + retAlignParam, fixed = list(add = ac))
    assertGroupFeatVerbose(verbose, add = ac)
    checkmate::reportAssertions(ac)
    
    checkUnsupportedIMS(feat, "XCMS3")
    
    doG <- function(feat, ...)
    {
        xdata <- getXCMSnExp(feat, verbose = verbose, loadRawData = loadRawData, IMS = "both")
        doGroupFeaturesXCMS3(feat, xdata, ...)
    }
    
    return(doGroupFeatures(feat, doG, "xcms3", rtalign = rtalign, loadRawData = loadRawData, groupParam = groupParam,
                           preGroupParam = preGroupParam, retAlignParam = retAlignParam, verbose = verbose))
})

#' @rdname groupFeaturesXCMS3
#' @export
setMethod("groupFeaturesXCMS3", "featuresSet", function(feat,
                                                        groupParam = xcms::PeakDensityParam(sampleGroups = analysisInfo(feat)$replicate),
                                                        verbose = TRUE)
{
    ac <- checkmate::makeAssertCollection()
    assertS4(groupParam, add = ac)
    assertGroupFeatVerbose(verbose, add = ac)
    checkmate::reportAssertions(ac)
    
    checkUnsupportedIMS(feat, "XCMS3")
    
    doG <- function(feat, ...)
    {
        # HACK: force non-set features method to allow grouping of neutralized features
        # UNDONE: or simply export this functionality with a flag?
        xdata <- selectMethod("getXCMSnExp", "features")(feat, verbose = verbose, loadRawData = FALSE, IMS = "both")
        doGroupFeaturesXCMS3(feat, xdata, ...)
    }
    
    return(doGroupFeatures(feat, doG, "xcms3", rtalign = FALSE, loadRawData = FALSE, groupParam = groupParam,
                           preGroupParam = groupParam, retAlignParam = xcms::ObiwarpParam(), verbose = verbose))
})

doGroupFeaturesXCMS3 <- function(feat, xdata, rtalign, loadRawData, groupParam, preGroupParam, retAlignParam, verbose)
{
    anaInfo <- analysisInfo(feat)
    
    if (length(feat) == 0)
        return(featureGroupsXCMS3(features = feat))
    
    verbose <- !isFALSE(verbose)
    
    hash <- makeHash(feat, rtalign, loadRawData, groupParam, preGroupParam, retAlignParam)
    cachefg <- loadCacheData("featureGroupsXCMS3", hash)
    if (!is.null(cachefg))
        return(cachefg)
    
    if (verbose)
        cat("Grouping features with XCMS...\n===========\n")
    
    if (!loadRawData && rtalign)
    {
        if (verbose)
            cat("Skipping RT alignment: no raw data\n")
    }
    else if (rtalign)
    {
        # group prior to alignment when using the peaks group algorithm
        if (isXCMSClass(retAlignParam, "PeakGroupsParam"))
        {
            if (verbose)
                cat("Performing grouping prior to retention time alignment...\n")
            xdata <- verboseCall(xcms::groupChromPeaks, list(xdata, preGroupParam), verbose)
        }
        
        if (verbose)
            cat("Performing retention time alignment...\n")
        xdata <- verboseCall(xcms::adjustRtime, list(xdata, retAlignParam), verbose)
    }
    
    if (verbose)
        cat("Performing grouping...\n")
    xdata <- verboseCall(xcms::groupChromPeaks, list(xdata, groupParam), verbose)
    
    ret <- importFeatureGroupsXCMS3FromFeat(xdata, anaInfo, feat)
    saveCacheData("featureGroupsXCMS3", ret, hash)
    
    if (verbose)
        cat("\n===========\nDone!\n")
    return(ret)
}

getFeatIndicesFromXCMSnExp <- function(xdata, feat)
{
    # HACK: if xdata came from a 'true' XCMS3 object (ie not constructed in getXCMSnExp()), then it may be that the the
    # features in xdata are not sorted by analysis (eg when peak filling has been used). In that case, we match by ID
    # instead: the ID column in feat corresponds to the rowname of the XCMS features.
    isXCMS3Feat <- inherits(feat, "featuresXCMS3")
    
    xp <- xcms::chromPeaks(xdata)
    tab <- as.data.table(feat)
    tab[, srow := seq_len(.N), by = "analysis"]

    xdftidx <- xcms::featureValues(xdata, value = "index")
    ret <- as.data.table(t(xdftidx))
    
    for (grp in seq_along(ret))
    {
        idx <- if (isXCMS3Feat)
        {
            fIDs <- rownames(xp)[ret[[grp]]]
            tab$srow[match(fIDs, tab$ID)]
        }
        else
            tab$srow[ret[[grp]]]
        
        set(ret, j = grp, value = idx)
    }
    
    setnafill(ret, fill = 0)

    return(ret)
}

importFeatureGroupsXCMS3FromFeat <- function(xdata, analysisInfo, feat)
{
    xcginfo <- xcms::featureDefinitions(xdata)

    if (nrow(xcginfo) == 0)
    {
        # no results (e.g. due to minFraction>0)
        groups <- ftindex <- data.table()
        gInfo <- data.table(group = character(), ret = numeric(), mzs = numeric())
    }
    else
    {
        gNames <- makeFGroupName(seq_len(nrow(xcginfo)), xcginfo[, "rtmed"], xcginfo[, "mzmed"])
        gInfo <- data.table(group = gNames, ret = xcginfo[, "rtmed"], mz = xcginfo[, "mzmed"])
        
        groups <- data.table(t(xcms::featureValues(xdata, value = "maxo")))
        setnames(groups, gNames)
        setnafill(groups, fill = 0)
        
        ftindex <- setnames(getFeatIndicesFromXCMSnExp(xdata, feat), gNames)
    }
    
    ret <- featureGroupsXCMS3(xdata = xdata, groups = groups, groupInfo = gInfo, features = feat, ftindex = ftindex)
    
    # synchronize features: any that were without group have been removed
    ret@xdata <- xcms::filterChromPeaks(ret@xdata, getKeptXCMSPeakInds(feat, ret@features, ret@xdata))
    
    return(ret)
}

doGroupFeaturesPXCMS3 <- function(obj, param, ..., lamas = NULL)
{
    pl <- prepAndVerifyParamForCall(param, "FeatureGroupsXCMS3Param", ...)
    
    # fill in some missing params that cannot be defaulted (see getFeatureGroupsXCMS3ParamDefs)
    pl$groupPeakDensityParam$sampleGroups <- pl$preGroupPeakDensityParam$sampleGroups <- analysisInfo(obj)$replicate
    if (!is.null(param@lamas))
        pl$alignLamaParama$lamas <- param@lamas
    if (!is.null(lamas))
        pl$alignLamaParama$lamas <- lamas
    
    getXCMSParam <- function(algo, prefix)
    {
        xParamClass <- paste0(algo, "Param")
        # HACK: inconsistency in xcms
        if (xParamClass == "LamaParam")
            xParamClass <- "LamaParama"
        do.call(new, c(list(xParamClass), pl[[paste0(prefix, algo, "Param")]]))
    }
    
    groupParam <- getXCMSParam(pl$groupAlgo, "group")
    preGroupParam <- getXCMSParam(pl$preGroupAlgo, "preGroup")
    alignParam <- getXCMSParam(pl$alignAlgo, "align")
    
    do.call(groupFeaturesXCMS3, c(list(obj, rtalign = pl$rtalign, loadRawData = pl$loadRawData, groupParam = groupParam,
                                       preGroupParam = preGroupParam, retAlignParam = alignParam, verbose = pl$verbose)))
}

#' @rdname groupFeaturesXCMS3
setMethod("groupFeaturesPXCMS3", "features", doGroupFeaturesPXCMS3)

#' @rdname groupFeaturesXCMS3
setMethod("groupFeaturesP", c("features", "FeatureGroupsXCMS3Param"), doGroupFeaturesPXCMS3)

#' Imports feature groups from XCMS (new interface)
#'
#' @templateVar algo XCMS3
#' @templateVar generic importFeatureGroups
#' @templateVar algoParam xcms3
#' @template algo_importer
#'
#' @template analysisInfo-arg
#' @param input An \code{\link{XCMSnExp}} object.
#' 
#' @inherit groupFeaturesXCMS3 references
#' @inherit importFeatureGroups return
#'
#' @seealso \code{\link{groupFeaturesXCMS3}}
#' 
#' @export
importFeatureGroupsXCMS3 <- function(input, analysisInfo)
{
    ac <- checkmate::makeAssertCollection()
    checkmate::assertClass(input, "XCMSnExp", add = ac)
    analysisInfo <- assertAndPrepareAnaInfo(analysisInfo, fileTypes = "centroid", add = ac)
    checkmate::reportAssertions(ac)

    if (length(xcms::hasFeatures(input)) == 0)
        stop("Provided XCMS data does not contain any grouped features!")

    feat <- importFeaturesXCMS3(input, analysisInfo)
    return(importFeatureGroupsXCMS3FromFeat(input, analysisInfo, feat))
}

#' @rdname featureGroups-class
#' @export
setMethod("delete", "featureGroupsXCMS3", function(obj, ...)
{
    # UNDONE: update individual features somehow too?
    
    old <- obj
    obj <- callNextMethod()

    if (!hasIMS(obj))
    {
        if (length(old) > length(obj))
            obj@xdata <- xcms::filterFeatureDefinitions(obj@xdata, names(old) %chin% names(obj))
        # simple ana subset
        if (!setequal(analyses(old), analyses(obj)))
            obj@xdata <- xcms::filterFile(obj@xdata, which(analyses(old) %in% analyses(obj)), keepFeatures = TRUE)
        if (nrow(xcms::chromPeaks(obj@xdata)) != length(obj@features)) # sync features
            obj@xdata <- xcms::filterChromPeaks(obj@xdata, getKeptXCMSPeakInds(old@features, obj@features, obj@xdata))
    }
    
    return(obj)
})
