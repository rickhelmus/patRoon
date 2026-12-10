# SPDX-FileCopyrightText: 2016-2026 Rick Helmus <r.helmus@uva.nl>
#
# SPDX-License-Identifier: GPL-3.0-only

#' @include main.R
#' @include feature_groups.R
NULL

#' @rdname featureGroups-class
#' @export
featureGroupsXCMS <- setClass("featureGroupsXCMS", slots = c(xs = "ANY"), contains = "featureGroups")

setMethod("initialize", "featureGroupsXCMS",
          function(.Object, ...) callNextMethod(.Object, algorithm = "xcms", ...))

.featureGroupsXCMSSchema <- list(
    class = "featureGroupsXCMS",
    version = 1L,
    description = "Feature groups obtained with XCMS (old interface).",
    include = "featureGroups",
    fields = list(xs = "any"),
    optional = "xs",
    tables = list()
)
.featureGroupsXCMSMapping <- list(
    xs = list(get = function(x) x@xs, set = function(x, v) { x@xs <- v; x })
)

#' Group features using XCMS (old interface)
#'
#' Group and align features with the legacy \code{\link[xcms]{xcmsSet}} function from the \pkg{xcms} package.
#'
#' @templateVar algo XCMS
#' @templateVar do group features
#' @templateVar generic groupFeatures
#' @templateVar algoParam xcms
#' @template algo_generator
#' 
#' @details Grouping of features and
#'   alignment of their retention times are performed with the \code{\link[xcms:group-methods]{xcms::group}} and
#'   \code{\link[xcms:retcor-methods]{xcms::retcor}} functions, respectively. Both functions have an extensive list of
#'   parameters to modify their behavior and may therefore be used to potentially optimize results.
#'
#' @template feat-arg
#' @template rtalign-arg
#' @template loadrawdata-arg
#' 
#' @param retcorArgs named \code{character vector} that may contain extra parameters to be used by
#'   \code{\link[xcms:retcor-methods]{xcms::retcor}}.
#' @param groupArgs named \code{character vector} that may contain extra grouping parameters to be used by
#'   \code{\link[xcms:group-methods]{xcms::group}}
#' 
#' @inheritParams groupFeatures
#'
#' @inherit groupFeatures return
#'
#' @template sets-loadrawdata-RTalign-note
#'
#' @references \addCitations{xcms}
#'
#' @templateVar what groupFeaturesXCMS
#' @templateVar cl features
#' @template main-rd-method
#' @export
setMethod("groupFeaturesXCMS", "features", function(feat, rtalign = TRUE, loadRawData = TRUE,
                                                    groupArgs = list(mzwid = 0.015), 
                                                    retcorArgs = list(method = "obiwarp"), verbose = TRUE)
{
    ac <- checkmate::makeAssertCollection()
    aapply(checkmate::assertFlag, . ~ rtalign + loadRawData, fixed = list(add = ac))
    aapply(checkmate::assertList, . ~ groupArgs + retcorArgs, any.missing = FALSE, names = "unique", fixed = list(add = ac))
    assertGroupFeatVerbose(verbose, add = ac)
    checkmate::reportAssertions(ac)
    
    checkUnsupportedIMS(feat, "XCMS")

    doG <- function(feat, ...)
    {
        xs <- getXCMSSet(feat, verbose = verbose, loadRawData = loadRawData, IMS = "both")
        doGroupFeaturesXCMS(feat, xs, ...)
    }
    
    return(doGroupFeatures(feat, doG, "xcms", rtalign = rtalign, loadRawData = loadRawData, groupArgs = groupArgs,
                           retcorArgs = retcorArgs, verbose = verbose))
})

#' @rdname groupFeaturesXCMS
#' @export
setMethod("groupFeaturesXCMS", "featuresSet", function(feat, groupArgs = list(mzwid = 0.015), verbose = TRUE)
{
    ac <- checkmate::makeAssertCollection()
    checkmate::assertList(groupArgs, any.missing = FALSE, names = "unique", add = ac)
    assertGroupFeatVerbose(verbose, add = ac)
    checkmate::reportAssertions(ac)
    
    checkUnsupportedIMS(feat, "XCMS")
    
    doG <- function(feat, ...)
    {
        # HACK: force non-set features method to allow grouping of neutralized features
        # UNDONE: or simply export this functionality with a flag?
        xs <- selectMethod("getXCMSSet", "features")(feat, verbose = verbose, loadRawData = FALSE, IMS = "both")
        doGroupFeaturesXCMS(feat, xs, ...)
    }
    
    return(doGroupFeatures(feat, doG, "xcms", rtalign = FALSE, loadRawData = FALSE, groupArgs = groupArgs,
                           retcorArgs = list(), verbose = verbose))
})

doGroupFeaturesXCMS <- function(feat, xs, rtalign, loadRawData, groupArgs, retcorArgs, verbose)
{
    if (length(feat) == 0)
        return(featureGroupsXCMS(features = feat))
    
    verbose <- !isFALSE(verbose)
    
    hash <- makeHash(feat, rtalign, loadRawData, groupArgs, retcorArgs)
    cachefg <- loadCacheData("featureGroupsXCMS", hash)
    if (!is.null(cachefg))
        return(cachefg)
    
    if (verbose)
        cat("Grouping features with XCMS...\n===========\n")
    
    if (verbose)
        xs <- do.call(xcms::group, c(list(xs), groupArgs))
    else
        suppressMessages(invisible(utils::capture.output(xs <- do.call(xcms::group, c(list(xs), groupArgs)))))
    
    if (!loadRawData && rtalign)
    {
        if (verbose)
            cat("Skipping RT alignment: no raw data\n")
    }
    else if (rtalign)
    {
        if (verbose)
        {
            xs <- do.call(xcms::retcor, c(list(xs), retcorArgs))
            xs <- do.call(xcms::group, c(list(xs), groupArgs))
        }
        else
        {
            suppressMessages(invisible(utils::capture.output(xs <- do.call(xcms::retcor, c(list(xs), retcorArgs)))))
            suppressMessages(invisible(utils::capture.output(xs <- do.call(xcms::group, c(list(xs), groupArgs)))))
        }
    }
    
    ret <- importFeatureGroupsXCMSFromFeat(xs, analysisInfo(feat), feat)
    saveCacheData("featureGroupsXCMS", ret, hash)
    
    if (verbose)
        cat("\n===========\nDone!\n")
    return(ret)
}

getFeatIndicesFromXS <- function(xs)
{
    plist <- as.data.table(xcms::peaks(xs))
    plist[, subind := seq_len(.N), by = "sample"]

    xsftidx <- xcms::groupval(xs)
    ret <- as.data.table(t(xsftidx))

    for (grp in seq_along(ret))
    {
        idx <- plist[ret[, grp, with = FALSE][[1]], subind]
        set(ret, j = grp, value = idx)
    }

    ret[is.na(ret)] <- 0

    return(ret)
}

importFeatureGroupsXCMSFromFeat <- function(xs, analysisInfo, feat)
{
    xcginfo <- xcms::groups(xs)

    if (nrow(xcginfo) == 0)
    {
        # no results (e.g. due to minfrac>0)
        groups <- ftindex <- data.table()
        gInfo <- data.table(group = character(), ret = numeric(), mz = numeric())
    }
    else
    {
        gNames <- makeFGroupName(seq_len(nrow(xcginfo)), xcginfo[, "rtmed"], xcginfo[, "mzmed"])
        gInfo <- data.table(group = gNames, ret = xcginfo[, "rtmed"], mz = xcginfo[, "mzmed"])
        
        groups <- data.table(t(xcms::groupval(xs, value = "maxo")))
        setnames(groups, gNames)
        groups[is.na(groups)] <- 0
        
        ftindex <- setnames(getFeatIndicesFromXS(xs), gNames)
    }
    
    return(featureGroupsXCMS(xs = xs, groups = groups, groupInfo = gInfo, features = feat, ftindex = ftindex))
}

#' Imports feature groups from XCMS (old interface)
#'
#' @templateVar algo XCMS
#' @templateVar generic importFeatureGroups
#' @templateVar algoParam xcms
#' @template algo_importer
#'
#' @template analysisInfo-arg
#' @param input An \code{\link{xcmsSet}} object.
#' 
#' @inherit groupFeaturesXCMS references
#' @inherit importFeatureGroups return
#'
#' @seealso \code{\link{groupFeaturesXCMS}}
#'
#' @export
importFeatureGroupsXCMS <- function(input, analysisInfo)
{
    ac <- checkmate::makeAssertCollection()
    checkmate::assertClass(input, "xcmsSet", add = ac)
    analysisInfo <- assertAndPrepareAnaInfo(analysisInfo, fileTypes = "centroid", add = ac)
    checkmate::reportAssertions(ac)

    if (length(xcms::groups(input)) == 0)
        stop("Provided xcmsSet does not contain any grouped features!")

    feat <- importFeaturesXCMS(input, analysisInfo)
    return(importFeatureGroupsXCMSFromFeat(input, analysisInfo, feat))
}

#' @rdname featureGroups-class
#' @export
setReplaceMethod("analysisInfo", "featureGroupsXCMS", function(obj, value)
{
    obj <- callNextMethod()
    xcms::sampclass(obj@xs) <- analysisInfo(obj)$replicate # sync
    return(obj)
})

#' @rdname featureGroups-class
#' @export
setMethod("delete", "featureGroupsXCMS", function(obj, ...)
{
    # UNDONE: update individual features somehow too?
    
    old <- obj
    obj <- callNextMethod()
    
    if (!hasIMS(obj) && length(old) > length(obj))
    {
        keep <- names(old) %chin% names(obj)
        xcms::groups(obj@xs) <- xcms::groups(obj@xs)[keep, , drop = FALSE]
        xcms::groupidx(obj@xs) <- xcms::groupidx(obj@xs)[keep]
    }

    return(obj)
})
