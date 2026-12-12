# SPDX-FileCopyrightText: 2016-2026 Rick Helmus <r.helmus@uva.nl>
#
# SPDX-License-Identifier: GPL-3.0-only

#' @include main.R
NULL

doInitBrukerLib <- function()
{
    libp <- getExtDepPath("tdf-sdk", verify = FALSE)
    return(initBrukerLibrary(if (is.null(libp)) "" else libp))
}

MSFileExtensions <- function()
{
    list(thermo = "raw",
         bruker = "d",
         bruker_ims = "d",
         agilent = "d",
         agilent_ims = "d",
         ab = "wiff",
         waters = "raw",
         mzML = "mzML",
         mzXML = "mzXML")
}

getMSReadBackends <- function() c("mzr", "mstoolkit", "streamcraft", "opentims")

getMSDataFileHash <- function(path)
{
    # NOTE: for hashing limit length as this function may be called frequently. The path is also included to make it
    # hopefully sufficiently unique.
    return(makeHash(path, makeFileHash(path, length = 8192)))
}

verifyFileForFormat <- function(path, format)
{
    isDir <- file.info(path, extra_cols = FALSE)$isdir
    if (isDir)
    {
        if (format == "agilent" && file.exists(file.path(path, "AcqData")))
            return(TRUE)
        if (format == "agilent_ims" && file.exists(file.path(path, "AcqData")))
            return(TRUE) # UNDONE: more checks?
        if (format == "bruker" && (file.exists(file.path(path, "analysis.baf")) || file.exists(file.path(path, "analysis.tsf"))))
            return(TRUE)
        if (format == "bruker_ims" && file.exists(file.path(path, "analysis.tdf")))
            return(TRUE)
        if (format == "waters")
            return(TRUE) # UNDONE: also more checks?
    }
    return(!isDir && !format %in% c("agilent", "agilent_ims", "bruker", "bruker_ims", "waters"))
}

filterMSFileDirs <- function(files, from)
{
    if (length(files) == 0)
        return(files)
    
    allFromExts <- MSFileExtensions()[from]
    keep <- sapply(files, function(file)
    {
        fExt <- tolower(tools::file_ext(file))
        return(any(mapply(allFromExts, names(allFromExts), FUN = function(e, f)
        {
            tolower(e) == fExt && verifyFileForFormat(file, f)
        })))
    })
    
    return(files[keep])
}

listMSFiles <- function(dirs, from)
{
    dirs <- normalizePath(unique(dirs), mustWork = FALSE, winslash = "/")
    
    allExts <- MSFileExtensions()
    allExts <- unique(unlist(allExts[from]))
    
    files <- list.files(dirs, full.names = TRUE, pattern = paste0(paste0(".+\\.", allExts, collapse = "|"), "$"),
                        ignore.case = TRUE)
    
    # try to get to back to the original directory order
    ord <- match(dirname(files), dirs)
    files <- files[order(ord)]
    
    return(filterMSFileDirs(files, from))
}

getPathsFromAnaInfo <- function(anaInfo, type) return(anaInfo[[paste0("path_", type)]])
getAnaInfoPathCols <- function(anaInfo) intersect(paste0("path_", getMSFileTypes()), names(anaInfo))

getMSFilesFromAnaInfo <- function(anaInfo, types, formats, mustExist = TRUE)
{
    if (!is.list(formats))
    {
        # formats can be a vector if only one type was specified (common scenario)
        stopifnot(length(types) == 1)
        formats <- list(formats)
    }
    
    missing <- list()
    for (i in seq_along(types))
    {
        # go through allowed formats one by one: otherwise the resulting file types could be mixed, which might be unwanted(?)
        for (form in formats[[i]])
        {
            aip <- getPathsFromAnaInfo(anaInfo, types[i])
            if (is.null(aip))
            {
                missing[[types[i]]][[form]] <- seq_along(anaInfo$analysis)
                next
            }
            msFilePaths <- listMSFiles(aip, form)
            msFilesNoExt <- tools::file_path_sans_ext(basename(msFilePaths))
            found <- anaInfo$analysis %in% msFilesNoExt
            if (all(found)) # success!
                return(msFilePaths[match(anaInfo$analysis, msFilesNoExt)])
            missing[[types[i]]][[form]] <- which(!found)
        }
    }

    if (!mustExist)
        return(NULL)

    missingAll <- Reduce(intersect, lapply(missing, Reduce, f = intersect))
    stop(sprintf("The following analyses are not found with any valid type (%s) and/or data format (%s): %s",
                 paste0(types, collapse = ", "), paste0(unique(unlist(formats)), collapse = ", "),
                 paste0(anaInfo$analysis[missingAll], collapse = ", ")),
         call. = FALSE)
}

noAnaPathsError <- function(needTypes)
{
    msg <- "Could not load MS data."
    if (!is.null(needTypes))
        msg <- paste(msg, sprintf("Need at least one of the requested data type(s): %s.", paste0(needTypes, collapse = ", ")))
    stop(msg, " Please ensure all data is present and the \"patRoon.MS.backends\" option is configured properly: see ?patRoon",
         call. = FALSE)
}

getMSFileHashesFromAvailBackend <- function(anaInfo, needTypes = NULL)
{
    backends <- getOption("patRoon.MS.backends", character())
    
    for (bn in backends)
    {
        if (!backendAvailable(bn))
            next
        filePaths <- maybeGetMSFiles(bn, anaInfo, needTypes)
        if (!is.null(filePaths))
        {
            if (bn == "opentims")
                filePaths <- file.path(filePaths, "analysis.tdf_bin")
            return(setNames(sapply(filePaths, getMSDataFileHash), anaInfo$analysis))
        }
    }
    
    noAnaPathsError(needTypes)
}

# shortcut for common case
getCentroidedMSFilesFromAnaInfo <- function(anaInfo, formats = c("mzML", "mzXML"), mustExist = TRUE)
{
    msf <- getMSFilesFromAnaInfo(anaInfo, "centroid", formats, mustExist)
    if (is.null(msf))
        return(NULL)
    return(setNames(msf, anaInfo$analysis))
}

getProfileMSFilesFromAnaInfo <- function(anaInfo, formats = c("mzML", "mzXML"), mustExist = TRUE)
{
    msf <- getMSFilesFromAnaInfo(anaInfo, "profile", formats, mustExist)
    if (is.null(msf))
        return(NULL)
    return(setNames(msf, anaInfo$analysis))
}

doGetEICs <- function(anaInfo, EICInfoList, maxGap, minIntensityIMS = 0, MSLevel = 1, fixedIsolationWidth = FALSE,
                      mode = "simple", sumWindowMZ = defaultLim("retention", "very_narrow"),
                      sumWindowMob = defaultLim("retention", "very_narrow"), smoothWindowMZ = 0, smoothWindowMob = 0,
                      smoothExtMZ = 0, smoothExtMob = 0, saveMZProfiles = FALSE, saveEIMs = FALSE, minEICIntensity = 0,
                      minEICAdjTime = 0, minEICAdjPoints = 0, minEICAdjIntensity = 0, pad = FALSE, topMost = 0,
                      KWM = TRUE, doCache = TRUE, cacheDB = NULL)
{
    doCache <- doCache && getCacheMode() != "none"
    
    if (length(EICInfoList) == 0)
        return(list())
    
    anaInfo <- anaInfo[analysis %in% names(EICInfoList)]
    
    needIMS <- !is.null(EICInfoList[[1]][["mobmin"]])
    
    fixedIsolationWidth <- if (isFALSE(fixedIsolationWidth)) 0 else if (anyNA(fixedIsolationWidth)) -1 else fixedIsolationWidth
    
    anaHashes <- baseHash <- NULL
    if (doCache)
    {
        if (is.null(cacheDB))
            cacheDB <- openCacheDBScope()
        anaHashes <- getMSFileHashesFromAvailBackend(anaInfo, needTypes = if (needIMS) "ims")
        baseHash <- makeHash(maxGap, minIntensityIMS, MSLevel, fixedIsolationWidth, mode, sumWindowMZ, sumWindowMob,
                             smoothWindowMZ, smoothWindowMob, smoothExtMZ, smoothExtMob, saveMZProfiles,
                             saveEIMs, minEICIntensity, minEICAdjTime, minEICAdjPoints, minEICAdjIntensity, pad,
                             topMost)
    }
    
    allEICs <- applyMSData(anaInfo, EICInfoList, showProgress = TRUE, needTypes = if (needIMS) "ims",
                           func = function(ana, path, backend, EICInfo)
    {
        EICInfo <- copy(EICInfo)
        for (col in c("mobmin", "mobmax"))
        {
            if (is.null(EICInfo[[col]]))
                set(EICInfo, j = col, value = 0)
            else
                setnafill(EICInfo, fill = 0, cols = col)
        }
        
        if (is.null(EICInfo[["precursorMZ"]]) && MSLevel == 2)
            EICInfo[, precursorMZ := rep(0, .N)]
        
        EICs <- isCached <- anaHash <- anaEICHash <- NULL
        if (doCache)
        {
            anaEICHash <- makeHash(anaHashes[[ana]], baseHash)
            # NOTE: subset columns here, so any additional columns from e.g. feature tables are not considered
            hashes <- EICInfo[, makeHash(anaEICHash, .SD), by = seq_len(nrow(EICInfo)),
                              .SDcols = c("retmin", "retmax", "mzmin", "mzmax", "mobmin", "mobmax",
                                          if (MSLevel == 2) "precursorMZ")][[2]]
            
            EICs <- unname(loadCacheData(category = "EICs", hashes, dbArg = cacheDB, simplify = FALSE, fixDTs = FALSE))
            ax <- loadCacheData(category = "EICAllTimes", anaEICHash, dbArg = cacheDB)
            isCached <- !is.null(ax) & !sapply(EICs, is.null)
            if (!is.null(ax))
                attr(EICs, "allXValues") <- ax
        }
        else
        {
            EICs <- vector("list", nrow(EICInfo))
            isCached <- rep(FALSE, nrow(EICInfo))
        }

        if (any(!isCached))
        {

            ToDo <- EICInfo[isCached == FALSE]
            openMSReadBackend(backend, path, genMobilities = needIMS && mode == "full")
            
            precursorMZs <- if (MSLevel == 2) ToDo$precursorMZ else numeric(0)
            newEICs <- getEICList(backend, ToDo$mzmin, ToDo$mzmax, ToDo$retmin, ToDo$retmax, ToDo$mobmin,
                                  ToDo$mobmax, maxGap, minIntensityIMS, MSLevel, precursorMZs, fixedIsolationWidth,
                                  mode, sumWindowMZ, sumWindowMob, smoothWindowMZ, smoothWindowMob, smoothExtMZ,
                                  smoothExtMob, saveMZProfiles, saveEIMs, pad, minEICIntensity,
                                  minEICAdjTime, minEICAdjPoints, minEICAdjIntensity, topMost, KWM)
            EICs[!isCached] <- newEICs
            attr(EICs, "allXValues") <- attr(newEICs, "allXValues")
            
            if (doCache)
            {
                saveCacheDataList("EICs", EICs[!isCached], hashes[!isCached], cacheDB)
                saveCacheData("EICAllTimes", attr(EICs, "allXValues"), anaEICHash, cacheDB)
            }
        }
        
        return(EICs)
    })
    
    return(allEICs)
}

doGetEIMs <- function(anaInfo, EIMInfoList, minIntensity, smooth, smLength, sgOrder, MSLevel = 1, fixedIsolationWidth = FALSE,
                      compress = TRUE, cacheDB = NULL)
{
    if (length(EIMInfoList) == 0)
        return(list())
    
    anaInfo <- anaInfo[analysis %in% names(EIMInfoList)]
    doSmooth <- smooth != "none" && smLength > 0 && (sgOrder > 0 || smooth != "sg")
    
    fixedIsolationWidth <- if (isFALSE(fixedIsolationWidth)) 0 else if (anyNA(fixedIsolationWidth)) -1 else fixedIsolationWidth
    
    anaHashes <- NULL
    if (is.null(cacheDB))
        cacheDB <- openCacheDBScope()
    anaHashes <- getMSFileHashesFromAvailBackend(anaInfo, needTypes = "ims")
    
    allEIMs <- applyMSData(anaInfo, EIMInfoList, needTypes = "ims", func = function(ana, path, backend, EIMInfo)
    {
        EIMInfo <- copy(EIMInfo)
        for (col in c("mobmin", "mobmax"))
        {
            if (is.null(EIMInfo[[col]]))
                set(EIMInfo, j = col, value = 0)
            else
                setnafill(EIMInfo, fill = 0, cols = col)
        }
        
        if (is.null(EIMInfo[["precursorMZ"]]) && MSLevel == 2)
            EIMInfo[, precursorMZ := rep(0, .N)]
        
        # NOTE: subset columns here, so any additional columns from e.g. feature tables are not considered
        hashes <- EIMInfo[, makeHash(anaHashes[[ana]], minIntensity, smooth, smLength, sgOrder, MSLevel,
                                     fixedIsolationWidth, compress, .SD),
                          by = seq_len(nrow(EIMInfo)), .SDcols = c("retmin", "retmax", "mzmin", "mzmax", "mobmin",
                                                                   "mobmax")][[2]]
        
        EIMs <- loadCacheData(category = "EIMs", hashes, dbArg = cacheDB, simplify = FALSE)
        isCached <- !sapply(EIMs, is.null)
        if (all(isCached))
        {
            # everything is in the cache
            return(unname(EIMs))
        }

        ToDo <- EIMInfo[isCached == FALSE]
        
        openMSReadBackend(backend, path, genMobilities = TRUE)
        
        # NOTE: getEIMList() return lists, which are converted to data.frames and is a lot faster than returning
        # data.frames directly.
        # NOTE: compression is only done here if we're not smoothing below, otherwise data is compressed after smoothing
        precursorMZs <- if (MSLevel == 2) ToDo$precursorMZ else numeric(0)
        newEIMs <- getEIMList(backend, ToDo$mzmin, ToDo$mzmax, ToDo$retmin, ToDo$retmax, ToDo$mobmin, ToDo$mobmax,
                              minIntensity, MSLevel, precursorMZs, fixedIsolationWidth, compress && !doSmooth)
        
        if (doSmooth)
        {
            # apply Savitzky-Golay smoothing
            newEIMs <- lapply(newEIMs, function(eim)
            {
                if (nrow(eim) > 0)
                {
                    if (nrow(eim) < smLength)
                        warning(sprintf("Cannot smooth EIM because the number of points (%d) is less than the filter length (%d)",
                                        nrow(eim), smLength), call. = FALSE)
                    else
                    {
                        if (smooth == "ma")
                            eim[, "intensity"] <- doMovingAverage(eim[, "intensity"], smLength)
                        else # sg
                            eim[, "intensity"] <- signal::sgolayfilt(eim[, "intensity"], p = sgOrder, n = smLength)
                    }
                    if (compress)
                        eim <- compressEIM(eim[, "mobility"], eim[, "intensity"])
                }
                return(eim)
            })
        }
        
        EIMs[!isCached] <- newEIMs
        
        saveCacheDataList("EIMs", EIMs[!isCached], hashes[!isCached], cacheDB)
        
        return(EIMs)
    })
    
    return(allEIMs)
}

doGetChromPoints <- function(anaInfo, pointsInfoList)
{
    if (length(pointsInfoList) == 0)
        return(list())

    anaInfo <- anaInfo[analysis %in% names(pointsInfoList)]

    needIMS <- !is.null(pointsInfoList[[1]][["mobmin"]])

    anaHashes <- NULL
    cacheDB <- openCacheDBScope()
    anaHashes <- getMSFileHashesFromAvailBackend(anaInfo, needTypes = if (needIMS) "ims")

    allChromPoints <- applyMSData(anaInfo, pointsInfoList, needTypes = if (needIMS) "ims", func = function(ana, path, backend, pointsInfo)
    {
        pointsInfo <- copy(pointsInfo)
        for (col in c("mobmin", "mobmax"))
        {
            if (is.null(pointsInfo[[col]]))
                set(pointsInfo, j = col, value = 0)
            else
                setnafill(pointsInfo, fill = 0, cols = col)
        }

        # NOTE: subset columns here, so any additional columns from e.g. feature tables are not considered
        hashes <- pointsInfo[, makeHash(anaHashes[[ana]], .SD), by = seq_len(nrow(pointsInfo)),
                             .SDcols = c("retmin", "retmax", "mzmin", "mzmax", "mobmin", "mobmax")][[2]]

        chromPoints <- loadCacheData(category = "chromPoints", hashes, dbArg = cacheDB, simplify = FALSE)
        isCached <- !sapply(chromPoints, is.null)
        if (all(isCached))
        {
            # everything is in the cache
            doProgress()
            return(unname(chromPoints))
        }

        ToDo <- pointsInfo[isCached == FALSE]

        openMSReadBackend(backend, path)

        # NOTE: getChromPoints() return lists
        newChromPoints <- getChromPoints(backend, ToDo$retmin, ToDo$retmax, ToDo$mzmin, ToDo$mzmax, ToDo$mobmin,
                                         ToDo$mobmax, needIMS)

        chromPoints[!isCached] <- newChromPoints

        saveCacheDataList("chromPoints", chromPoints[!isCached], hashes[!isCached], cacheDB)

        doProgress()
        return(unname(chromPoints))
    })

    return(allChromPoints)
}

doFillEICOutput <- function(ret)
{
    return(lapply(ret, function(anaEICs)
    {
        at <- attr(anaEICs, "allXValues")
        if (is.null(at))
            return(anaEICs) # no EICs
        
        return(lapply(anaEICs, \(eic) cbind(time = at, intensity = doFillEIXIntensities(at, eic[, "time"], eic[, "intensity"]))))
    }))
}

prepareAgilentIMSCalib <- function(calibrant, massGas)
{
    if (is.list(calibrant))
    {
        if (is.null(calibrant[["massGas"]]))
            calibrant$massGas <- massGas # UNDONE
    }
    else
    {
        if (checkmate::testDirectory(calibrant))
        {
            calibrant <- file.path(calibrant, "AcqData", "OverrideImsCal.xml")
            if (!file.exists(calibrant))
                stop(sprintf("Cannot load '%s': file does not exists", calibrant), call. = FALSE)
        }
        calibrant <- loadAgilentIMSCalibration(calibrant)
    }
    return(calibrant)
}
