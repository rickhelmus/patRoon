# SPDX-FileCopyrightText: 2016-2026 Rick Helmus <r.helmus@uva.nl>
#
# SPDX-License-Identifier: GPL-3.0-only

#' @include features.R
NULL

makeKPIC2PeakInfo <- function(ft)
{
    cols <- intersect(names(ft), c("ret", "retmin", "retmax", "mz", "mzmin", "mzmax", "intensity", "area", "sn"))
    ret <- ft[, cols, with = FALSE]
    setnames(ret,
             c("ret", "retmin", "retmax", "intensity"),
             c("rt", "rtmin", "rtmax", "maxo"))
    if (!is.null(ret[["sn"]]))
        setnames(ret, "sn", "snr")
    else
        ret[, snr := NA_real_]
    ret[, mzrsd := NA_real_]
    setcolorder(ret, c("rt", "rtmin", "rtmax", "mz", "mzmin", "mzmax", "mzrsd", "maxo", "area", "snr"))
    ret <- as.matrix(ret)
    return(ret)
}

updatePICSet <- function(old, new, analyses)
{
    new@picsList[analyses] <- Map(new@picsList[analyses], featureTable(old)[analyses], featureTable(new)[analyses], f = function(pics, oft, nft)
    {
        removed <- match(oft[!ID %in% nft$ID]$ID, oft$ID) # oft$ID is character; pics indices are integer positions
        if (length(removed) > 0)
        {
            pics$pics <- pics$pics[-removed]
            pics$peaks <- pics$peaks[-removed]
            pics$peakinfo <- pics$peakinfo[-removed, ]
        }

        # update peakinfo
        pics$peakinfo <- makeKPIC2PeakInfo(nft)
        
        return(pics)
    })
    
    # ensure IDs are along rows in case features were removed
    new@features[analyses] <- lapply(new@features[analyses], function(ft)
    {
        if (nrow(ft) > 0 && nrow(ft) < as.numeric(last(ft$ID)))
            set(ft, j = "ID", value = as.character(seq_len(nrow(ft))))
        return(ft)
    })
    
    return(new)
}

#' @rdname features-class
#' @export
featuresKPIC2 <- setClass("featuresKPIC2", slots = list(picsList = "list"), contains = "features")

setMethod("initialize", "featuresKPIC2",
          function(.Object, ...) callNextMethod(.Object, algorithm = "kpic2", ...))

.featuresKPIC2Schema <- list(
    class = "featuresKPIC2",
    version = 1L,
    description = "Features identified by KPIC2.",
    include = "features",
    fields = list(picsList = "list"),
    optional = "picsList",
    tables = list()
)
.featuresKPIC2Mapping <- list(
    picsList = list(get = function(x) x@picsList, set = function(x, v) { x@picsList <- v; x })
)

setMethod("reorderAnalyses", "featuresKPIC2", function(obj, anas)
{
    oldAnas <- analyses(obj)
    obj <- callNextMethod()
    order <- match(anas, oldAnas)
    obj@picsList <- obj@picsList[order]
    return(obj)
})


#' @rdname features-class
#' @export
setMethod("delete", "featuresKPIC2", function(obj, i = NULL, j = NULL, ...)
{
    i <- assertDeleteArgAndToChr(i, analyses(obj))
    
    old <- obj
    obj <- callNextMethod()

    if (!hasIMS(obj))
    {
        # simple ana subset
        if (is.null(j) && !setequal(analyses(old), analyses(obj)))
            obj@picsList <- obj@picsList[analyses(obj)]
        else if (!is.null(j)) # sync features
            obj <- updatePICSet(old, obj, i)
    }
    
    return(obj)
})

#' Find features using KPIC2
#'
#' Uses the \href{https://github.com/hcji/KPIC2}{KPIC2} \R package to extract features.
#'
#' @templateVar algo KPIC2
#' @templateVar do automatically find features
#' @templateVar generic findFeatures
#' @templateVar algoParam kpic2
#' @template algo_generator
#'
#' @details The MS files should be in the \code{mzML} or \code{mzXML} format.
#' 
#' @template centroid_note_mandatory
#'
#' @inheritParams findFeatures
#'
#' @template parallel-arg
#'
#' @param kmeans If \code{TRUE} then \code{\link[KPIC]{getPIC.kmeans}} is used to obtain PICs, otherwise it is
#'   \code{\link[KPIC]{getPIC}}.
#' @param level Passed to \code{\link[KPIC]{getPIC}} or \code{\link[KPIC]{getPIC.kmeans}}
#' @param \dots Further parameters passed to \code{\link[KPIC]{getPIC}}/\code{\link[KPIC]{getPIC.kmeans}}
#'
#' @references \insertRef{Ji2017}{patRoon}
#'
#' @inherit findFeatures return
#' 
#' @export
findFeaturesKPIC2 <- function(analysisInfo, kmeans = TRUE, level = 1000, ..., parallel = TRUE, verbose = TRUE)
{
    # UNDONE: docs
    #   - mention that filter() doesn't alter KPIC object, but IDs can be used to retrace
    #       - or make function that gives synchronized object?
    
    checkPackage("KPIC", "rickhelmus/KPIC2")
    
    ac <- checkmate::makeAssertCollection()
    analysisInfo <- assertAndPrepareAnaInfo(analysisInfo, fileTypes = "centroid", add = ac)
    aapply(checkmate::assertFlag, . ~ kmeans + parallel + verbose, fixed = list(add = ac))
    checkmate::reportAssertions(ac)

    anas <- analysisInfo$analysis
    filePaths <- getCentroidedMSFilesFromAnaInfo(analysisInfo)
    baseHash <- makeHash(kmeans, level, list(...))
    hashes <- setNames(sapply(filePaths, function(fp) makeHash(baseHash, makeFileHash(fp))), anas)
    cachedData <- lapply(hashes, loadCacheData, category = "featuresKPIC2")
    cachedData <- pruneList(setNames(cachedData, anas))
    
    if (verbose)
        printf("Finding features with KPIC2 for %d analyses ...\n", nrow(analysisInfo))

    doKP <- function(inFile, kmeans, level, verbose, ...)
    {
        raw <- KPIC::LoadData(inFile)
        pics <- do.call(if (kmeans) KPIC::getPIC.kmeans else KPIC::getPIC,
                        c(list(raw = raw, level = level), ...), verbose)
        pics <- KPIC::PICsplit(pics) # UNDONE: make optional?
        pics <- KPIC::getPeaks(pics)
        return(pics)
    }

    anasTBD <- setdiff(anas, names(cachedData))
    if (length(anasTBD) > 0)
    {
        allPics <- doMap(parallel, filePaths[anasTBD], f = doKP,
                         MoreArgs = list(kmeans = kmeans, level = level, verbose = verbose, ...))

        for (a in anasTBD)
            saveCacheData("featuresKPIC2", allPics[[a]], hashes[[a]])
        
        if (length(cachedData) > 0)
            allPics <- c(allPics, cachedData)[anas] # merge and re-order
    }
    else
        allPics <- cachedData
    
    ret <- importFeaturesKPIC2(allPics, analysisInfo)

    if (verbose)
    {
        printf("Done!\n")
        printFeatStats(ret@features)
    }

    return(ret)
}

setMethod("findFeaturesPKPIC2", "data.frame", function(obj, param, ...)
{
    do.call(findFeaturesKPIC2, c(list(obj), prepAndVerifyParamForCall(param, "FeaturesKPIC2Param", ..., exOptsToDots = TRUE)))
})

setMethod("findFeaturesP", c("data.frame", "FeaturesKPIC2Param"), function(obj, param, ...)
{
    do.call(findFeaturesKPIC2, c(list(obj), prepAndVerifyParamForCall(param, "FeaturesKPIC2Param", ..., exOptsToDots = TRUE)))
})

#' Imports features from KPIC2
#'
#' Imports feature data generated by the \pkg{KPIC2} package.
#'
#' @templateVar algo KPIC2
#' @templateVar generic importFeatures
#' @templateVar algoParam kpic2
#' @template algo_importer
#'
#' @param input A \code{list} with a \code{pics} objects obtained with \code{\link[KPIC]{getPIC}} or
#'   \code{\link[KPIC]{getPIC.kmeans}} for each analysis.
#' 
#' @template analysisInfo-arg
#'
#' @inherit findFeaturesKPIC2 references
#' @inherit importFeatures return
#' 
#' @export
importFeaturesKPIC2 <- function(input, analysisInfo)
{
    ac <- checkmate::makeAssertCollection()
    checkmate::assertList(input, "list", min.len = 1, add = ac)
    analysisInfo <- assertAndPrepareAnaInfo(analysisInfo, fileTypes = "centroid", add = ac)
    checkmate::reportAssertions(ac)
    
    if (length(input) != nrow(analysisInfo))
        stop("Length of picsList should be equal to number analyses")

    feat <- setNames(lapply(input, function(pics)
    {
        ret <- as.data.table(pics$peakinfo)
        setnames(ret, c("rt", "rtmin", "rtmax", "maxo", "snr"),
                 c("ret", "retmin", "retmax", "intensity", "sn"))
        ret[, ID := as.character(seq_len(.N))][]
        return(ret)
    }), analysisInfo$analysis)
    
    return(featuresKPIC2(picsList = input, features = feat, analysisInfo = analysisInfo))
}

#' Conversion to KPIC2 objects
#'
#' Converts a \code{\link{features}} object to an \pkg{KPIC} object.
#'
#' The conversion process will introduce some dummy values for metadata not present in \pkg{patRoon} objects. If the
#' \code{features} object was generated with \pkg{KPIC2} and no post mobility assignment was performed, then no
#' conversion is performed and the original \pkg{KPIC2} object will be returned.
#'
#' @param obj The \code{features} object that should be converted.
#'
#' @template loadrawdata-arg
#' @template EICParams-arg
#'
#' @templateVar consider for export
#' @templateVar append This should be kept \code{FALSE} as \pkg{KPIC2} export currently does not support IMS features.
#' @template IMS-arg
#'
#' @param \dots Ignored
#'
#' @templateVar what \code{getPICSet}
#' @template uses-msdata
#'
#' @rdname kpic2-conv
#' @aliases getPICSet
#' @export
setMethod("getPICSet", "features", function(obj, loadRawData = TRUE, IMS = FALSE,
                                            EICParams = getDefEICParams(window = 0))
{
    checkmate::assertFlag(loadRawData)
    assertIMSArg(IMS)
    assertEICParams(EICParams)
    
    if (IMS != "both" && hasIMS(obj))
        obj <- selectIMSFilterFeatures(obj, IMS)
    
    anaInfo <- analysisInfo(obj)
    fTable <- featureTable(obj)
    EICs <- if (loadRawData) getFeatureEIXs(obj, "EIC", EIXParams = EICParams) else NULL
    MSMeta <- if (loadRawData)
    {
        applyMSData(anaInfo, showProgress = FALSE, func = function(ana, path, backend)
        {
            openMSReadBackend(backend, path)
            ret <- getMSMetadata(backend, 1)
            attr(ret, "path") <- path
            return(ret)
        })
    }
    
    return(lapply(names(fTable), function(ana)
    {
        ret <- list()
        if (loadRawData)
        {
            anai <- match(ana, anaInfo$analysis)
            
            ret$path = attr(MSMeta[[ana]], "path")
            ret$scantime <- MSMeta[[ana]]$time
            
            if (!is.null(EICs[[ana]]) && !is.null(attr(EICs[[ana]], "allXValues")))
            {
                at <- attr(EICs[[ana]], "allXValues")
                ret$pics <- Map(EICs[[ana]], fTable[[ana]]$mz, f = function(eic, mz)
                {
                    # UNDONE? Could add actual m/z for each scan...
                    return(cbind(scan = MSMeta[[ana]]$scan,
                                 int = doFillEIXIntensities(at, eic[, "time"], eic[, "intensity"]), mz = mz))
                })
                ret$peaks <- Map(ret$pics, fTable[[ana]]$intensity, f = function(pic, int)
                {
                    # UNDONE: some dummy values here
                    return(list(peakIndex = which.min(abs(pic[, "int"] - int)),
                                snr = NA_real_,
                                signals = int,
                                peakScale = 10))
                })
            }
            else
                ret$pics <- ret$peaks <- list()
        }
        else
        {
            ret$path <- ana
            ret$scantime <- integer()
            ret$pics <- ret$peaks <- list()
        }
        
        ret$peakinfo <- makeKPIC2PeakInfo(fTable[[ana]])

        return(ret)
    }))
})

#' @rdname kpic2-conv
#' @export
setMethod("getPICSet", "featuresKPIC2", function(obj, ...)
{
    if (hasIMS(obj))
        return(callNextMethod())
    return(unname(obj@picsList))
})
