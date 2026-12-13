# SPDX-FileCopyrightText: 2016-2026 Rick Helmus <r.helmus@uva.nl>
#
# SPDX-License-Identifier: GPL-3.0-only

#' @include mslibrary.R
NULL

# Create the spectra table in a freshly opened SQLite connection. Schema: one row per record, storing the serialized
# spectrum data.table as a BLOB.
mslibCreateSQLiteSchema <- function(db)
{
    DBI::dbExecute(db, "CREATE TABLE IF NOT EXISTS spectra (DB_ID TEXT PRIMARY KEY, data BLOB NOT NULL)")
    invisible(NULL)
}

# Write a single chunk (as returned by the C++ readers) of spectra into the SQLite DB. Records with empty spectra are
# skipped. Returns the character vector of DB_IDs that were written (i.e. have non-empty spectra). `db` must already
# have the schema created.
mslibWriteSpectraChunk <- function(db, chunk)
{
    mzs <- chunk$spectraMZs
    ints <- chunk$spectraInts
    anns <- chunk$annotations
    if (nrow(chunk$records) == 0)
        return(character())
    
    specs <- spectraListFromRaw(chunk$spectraMZs, chunk$spectraInts, chunk$annotations)
    validIds <- names(specs)
    if (length(validIds) == 0)
        return(character())
    
    rows <- data.table(DB_ID = validIds,
                       data = lapply(specs[validIds], function(sp) serialize(sp, connection = NULL)))
    DBI::dbWriteTable(db, "spectra", as.data.frame(rows), append = TRUE)
    return(validIds)
}

# Read spectra for the given DB_IDs from the SQLite file, returning a named list of data.tables (in the order of `ids`;
# missing ids are omitted).
mslibReadSpectraFromDB <- function(dbFile, ids)
{
    if (length(ids) == 0)
        return(list())
    db <- withr::local_db_connection(DBI::dbConnect(RSQLite::SQLite(), dbFile))
    
    # fetch in chunks to avoid overly long IN clauses
    groups <- split(seq_along(ids), ceiling(seq_along(ids) / 500))
    res <- list()
    for (inds in groups)
    {
        sub <- ids[inds]
        placeholders <- paste0(rep("?", length(sub)), collapse = ",")
        df <- DBI::dbGetQuery(db, sprintf("SELECT DB_ID, data FROM spectra WHERE DB_ID IN (%s)", placeholders),
                              params = as.list(sub))
        if (nrow(df) == 0)
            next
        specs <- lapply(seq_len(nrow(df)), function(i) unserialize(df$data[[i]]))
        names(specs) <- df$DB_ID
        res <- c(res, specs)
    }
    if (length(res) == 0)
        return(list())
    return(res[intersect(ids, names(res))])
}

# Read a single spectrum from the SQLite file (or NULL if absent).
mslibReadSingleSpectrum <- function(dbFile, id)
{
    sps <- mslibReadSpectraFromDB(dbFile, id)
    return(if (length(sps) == 0) NULL else sps[[1]])
}

# Apply the queued spectrum treatments (see MSLibrarySQLite) to a named list of spectra. Each queue entry is a
# function(id, sp) -> filtered sp (or NULL/0-row to drop).
mslibApplySpecQueue <- function(spectra, queue)
{
    if (length(queue) == 0 || length(spectra) == 0)
        return(spectra)
    for (op in queue)
    {
        spectra <- Map(names(spectra), spectra, f = function(id, sp)
        {
            res <- op(id, sp)
            if (is.null(res) || nrow(res) == 0)
                return(NULL)
            return(res)
        })
        spectra <- pruneList(spectra, checkZeroRows = TRUE)
        if (length(spectra) == 0)
            break
    }
    return(spectra)
}

# Shared loader body for the SQLite-backed algorithms: reads the library in chunks via the C++ reader, writing each
# chunk's spectra into a fresh SQLite file, then curates the records metadata (spectra are read back on demand for
# SPLASH).
loadMSLibrarySqlCommon <- function(readFun, dbFile, prefCalcChemProps, neutralChemProps, potAdducts, potAdductsLib,
                                   absMzDev, calcSPLASH, algorithm, ...)
{
    if (file.exists(dbFile))
        file.remove(dbFile)
    db <- withr::local_db_connection(DBI::dbConnect(RSQLite::SQLite(), dbFile))
    mslibCreateSQLiteSchema(db)
    
    recChunks <- list()
    validIds <- character()
    numRead <- 0L
    callback <- function(chunk)
    {
        # ensure DB_IDs are unique before writing (DB has a PRIMARY KEY on DB_ID)
        chunk$records <- as.data.table(chunk$records)
        if (anyDuplicated(chunk$records$DB_ID) || any(chunk$records$DB_ID %chin% validIds))
            chunk$records <- makeDBIDsUnique(chunk$records)
        recChunks[[length(recChunks) + 1L]] <<- chunk$records
        validIds <<- c(validIds, mslibWriteSpectraChunk(db, chunk))
        numRead <<- numRead + nrow(chunk$records)
        printf("Read %d records\n", numRead)
    }
    
    do.call(readFun, c(list(callback = callback), list(...)))
    
    records <- if (length(recChunks) == 0) data.table(DB_ID = character()) else rbindlist(recChunks, fill = TRUE)
    getSpectra <- \(ids) mslibReadSpectraFromDB(dbFile, ids)
    records <- curateMSLibRecords(records, getSpectra, validIds, prefCalcChemProps, neutralChemProps, potAdducts,
                                  potAdductsLib, absMzDev, calcSPLASH)
    
    return(MSLibrarySQLite(records = records[], dbFile = normalizePath(dbFile), specQueue = list(),
                           algorithm = algorithm))
}

#' Class to store MS library data with spectra on disk (SQLite)
#'
#' \code{\link{MSLibrary}} subclass that keeps the records metadata in memory but stores the spectra on disk in
#' a SQLite file. Spectra are read on demand via the \code{spectra} method. Modifications to spectra are recorded in a
#' treatment queue and applied lazily when the spectra are read; the underlying SQLite file is never modified.
#'
#' This class is returned by \code{\link{loadMSLibraryMSPSql}} and \code{\link{loadMSLibraryMoNAJSONSql}} (via
#' \code{\link{loadMSLibrary}} with the \code{*-sqlite} algorithms).
#'
#' @param x,obj,object \code{MSLibrarySQLite} object to be accessed.
#'
#' @seealso \code{\link{MSLibrary}}, \code{\link{MSLibraryMem}}
#'
#' @slot dbFile The path to the SQLite file holding the spectra data.
#' @slot specQueue A \code{list} of queued spectrum treatments (functions) that are applied on the fly when spectra are
#'   read.
#'
#' @templateVar class MSLibrarySQLite
#' @template class-hierarchy
#'
#' @export
MSLibrarySQLite <- setClass("MSLibrarySQLite", slots = c(dbFile = "character", specQueue = "list"),
                            contains = "MSLibrary")

setMethod("initialize", "MSLibrarySQLite", function(.Object, ...)
{
    .Object <- callNextMethod(.Object, ...)
    if (is.null(.Object@specQueue))
        .Object@specQueue <- list()
    return(.Object)
})

setMethod("spectra", "MSLibrarySQLite", function(obj)
{
    ids <- obj@records$DB_ID
    specs <- mslibReadSpectraFromDB(obj@dbFile, ids)
    specs <- mslibApplySpecQueue(specs, obj@specQueue)
    # keep only records that still have (non-empty) spectra after the queue was applied
    return(specs)
})

setMethod("[[", c("MSLibrarySQLite", "ANY", "missing"), function(x, i, j)
{
    assertExtractArg(i)
    if (is.numeric(i))
        i <- names(x)[i]
    sp <- mslibReadSingleSpectrum(x@dbFile, i)
    if (is.null(sp))
        return(NULL)
    sps <- mslibApplySpecQueue(setNames(list(sp), i), x@specQueue)
    return(if (length(sps) == 0) NULL else sps[[1]])
})

setMethod("$", "MSLibrarySQLite", function(x, name)
{
    eval(substitute(x[[NAME_ARG]], list(NAME_ARG = name)))
})

setMethod("delete", "MSLibrarySQLite", function(obj, i = NULL, j = NULL, ...)
{
    if (!is.function(i))
        i <- assertDeleteArgAndToChr(i, names(obj))
    checkmate::assert(
        checkmate::checkFunction(j, null.ok = TRUE),
        checkmate::checkIntegerish(j, any.missing = FALSE, null.ok = TRUE),
        .var.name = "j"
    )
    if (is.function(i) && is.function(j))
        stop("i and j cannot both be functions")

    if (length(i) == 0 || (!is.null(j) && length(j) == 0))
        return(obj) # nothing to remove...
    
    if (is.null(j))
    {
        # record-level removal: only the in-memory records table changes; spectra() already
        # restricts to the records that are still present.
        if (!is.function(i))
            obj@records <- obj@records[!DB_ID %chin% i]
        else
        {
            rm <- i(obj@records, ...)
            if (is.logical(rm))
                obj@records <- obj@records[!rm]
            else if (is.character(rm))
                obj@records <- obj@records[!rm %chin% DB_ID]
            else
                obj@records <- obj@records[setdiff(seq_len(nrow(obj@records)), rm)]
        }
    }
    else
    {
        # peak-level removal: queue a treatment applied lazily in spectra(). The treatment
        # only affects the records targeted by i (all records if i is a function/NULL).
        targetIds <- if (is.function(i)) NULL else i
        obj@specQueue <- c(obj@specQueue, list(function(id, sp)
        {
            if (!is.null(targetIds) && !id %chin% targetIds)
                return(sp)
            if (is.function(j))
            {
                rm <- j(id, sp)
                if (is.logical(rm))
                    return(sp[!rm])
                return(sp[setdiff(seq_len(nrow(sp)), rm)])
            }
            inds <- j[j <= nrow(sp)]
            return(if (length(inds) > 0) sp[-inds] else sp)
        }))
    }
    
    return(obj)
})

#' @describeIn MSLibrary Merges two \code{MSLibrarySQLite} objects. The merged spectra are written
#'   to the SQLite file given by \code{dbFile}, which is required. See the \code{\link{MSLibrary}}
#'   \code{merge} method for details.
setMethod("merge", c("MSLibrarySQLite", "MSLibrarySQLite"), function(x, y, dbFile, overwrite = FALSE, ...)
{
    checkmate::assertFlag(overwrite)
    
    if (!overwrite && file.exists(dbFile))
        stop("SQLite file already exists; set overwrite=TRUE to replace it", call. = FALSE)
    
    checkmate::assertPathForOutput(dbFile, overwrite = TRUE)
    
    if (length(x) == 0)
        return(y)
    else if (length(y) == 0)
        return(x)
    
    y <- mslibMergeSubsetY(x, y)
    
    # build a new combined SQLite file holding the (treated) spectra of both libraries
    if (file.exists(dbFile))
        file.remove(dbFile)
    db <- withr::local_db_connection(DBI::dbConnect(RSQLite::SQLite(), dbFile))
    mslibCreateSQLiteSchema(db)
    
    recordsAll <- rbind(records(x), records(y), fill = TRUE)
    recordsAll <- makeDBIDsUnique(recordsAll)
    
    # write treated spectra of each source, renaming DB_IDs to the merged (unique) ones
    writeSide <- function(lib, recs)
    {
        specs <- spectra(lib)
        specs <- specs[intersect(names(specs), recs$DB_ID)]
        if (length(specs) == 0)
            return(invisible(NULL))
        rows <- data.table(DB_ID = names(specs),
                           data = lapply(specs, serialize, connection = NULL))
        DBI::dbWriteTable(db, "spectra", as.data.frame(rows), append = TRUE)
    }
    writeSide(x, records(x))
    writeSide(y, records(y))
    
    # keep only records that have spectra in the new DB
    haveIds <- DBI::dbGetQuery(db, "SELECT DB_ID FROM spectra")$DB_ID
    recordsAll <- recordsAll[DB_ID %chin% haveIds]
    
    return(MSLibrarySQLite(records = recordsAll[], dbFile = normalizePath(dbFile), specQueue = list(),
                           algorithm = "merged"))
})


#' Load MS library data from MSP files into a SQLite-backed library
#'
#' Like \code{\link{loadMSLibraryMSP}} but stores the spectra on disk in a SQLite file,
#' returning a \code{\link{MSLibrarySQLite}} object.
#'
#' @templateVar algo an efficient \code{C++} MSP loader with SQLite storage
#' @templateVar do load MS library data into a SQLite file
#' @templateVar generic loadMSLibrary
#' @templateVar algoParam msp-sqlite
#' @template algo_generator
#'
#' @templateVar format MSP
#' @template loadMSLibrary
#'
#' @templateVar whatCP MS library
#' @template chemPropCalc
#'
#' @param dbFile The path to the SQLite file to store the spectra in.
#' @param overwrite If \code{TRUE}, the SQLite file will be overwritten if it already exists.
#'
#' @export
loadMSLibraryMSPSql <- function(file, dbFile, overwrite = TRUE, parseComments = TRUE, prefCalcChemProps = TRUE,
                                neutralChemProps = FALSE, potAdducts = TRUE, potAdductsLib = TRUE,
                                absMzDev = defaultLim("mz", "narrow"), calcSPLASH = TRUE, chunkSize = 25000L)
{
    checkmate::assertFlag(overwrite)
    if (!overwrite && file.exists(dbFile))
        stop("SQLite file already exists; set overwrite=TRUE to replace it", call. = FALSE)
    
    ac <- checkmate::makeAssertCollection()
    checkmate::assertFileExists(file, "r", add = ac)
    checkmate::assertPathForOutput(dbFile, overwrite = TRUE, add = ac)
    aapply(checkmate::assertFlag, . ~ parseComments + prefCalcChemProps + neutralChemProps + potAdductsLib + calcSPLASH,
           fixed = list(add = ac))
    checkmate::assert(checkmate::checkFlag(potAdducts),
                      checkmate::checkCharacter(potAdducts, any.missing = FALSE, min.chars = 1),
                      checkmate::checkList(potAdducts, types = c("adduct", "character"), any.missing = FALSE),
                      .var.name = "potAdducts")
    checkmate::assertNumber(absMzDev, lower = 0, finite = TRUE, add = ac)
    checkmate::assertCount(chunkSize, positive = TRUE, add = ac)
    checkmate::reportAssertions(ac)
    
    loadMSLibrarySqlCommon(readMSP, dbFile, prefCalcChemProps, neutralChemProps, potAdducts, potAdductsLib, absMzDev,
                           calcSPLASH, "msp", normalizePath(file), parseComments, chunkSize)
}

#' Load MS library data from MoNA JSON files into a SQLite-backed library
#'
#' Like \code{\link{loadMSLibraryMoNAJSON}} but stores the spectra on disk in a SQLite file,
#' returning a \code{\link{MSLibrarySQLite}} object.
#'
#' @templateVar algo an efficient \code{C++} JSON loader with SQLite storage
#' @templateVar do load MS library data into a SQLite file
#' @templateVar generic loadMSLibrary
#' @templateVar algoParam json-sqlite
#' @template algo_generator
#'
#' @templateVar format JSON
#' @template loadMSLibrary
#'
#' @templateVar whatCP MS library
#' @template chemPropCalc
#'
#' @inheritParams loadMSLibraryMSPSql
#'
#' @export
loadMSLibraryMoNAJSONSql <- function(file, dbFile, overwrite = FALSE, prefCalcChemProps = TRUE, neutralChemProps = FALSE,
                                     potAdducts = TRUE, potAdductsLib = TRUE, absMzDev = defaultLim("mz", "narrow"),
                                     calcSPLASH = TRUE, chunkSize = 25000L)
{
    checkmate::assertFlag(overwrite)
    if (!overwrite && file.exists(dbFile))
        stop("SQLite file already exists; set overwrite=TRUE to replace it", call. = FALSE)
    
    ac <- checkmate::makeAssertCollection()
    checkmate::assertFileExists(file, "r", add = ac)
    checkmate::assertPathForOutput(dbFile, overwrite = TRUE, add = ac)
    aapply(checkmate::assertFlag, . ~ prefCalcChemProps + neutralChemProps + potAdductsLib + calcSPLASH,
           fixed = list(add = ac))
    checkmate::assert(checkmate::checkFlag(potAdducts),
                      checkmate::checkCharacter(potAdducts, any.missing = FALSE, min.chars = 1),
                      checkmate::checkList(potAdducts, types = c("adduct", "character"), any.missing = FALSE),
                      .var.name = "potAdducts")
    checkmate::assertNumber(absMzDev, lower = 0, finite = TRUE, add = ac)
    checkmate::assertCount(chunkSize, positive = TRUE, add = ac)
    checkmate::reportAssertions(ac)
    
    loadMSLibrarySqlCommon(readMoNAJSON, dbFile, prefCalcChemProps, neutralChemProps, potAdducts, potAdductsLib,
                           absMzDev, calcSPLASH, "json", normalizePath(file), chunkSize)
}
